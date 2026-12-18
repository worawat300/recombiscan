"""Phylogenetic confirmation of one candidate event.

A sliding-window method sees a change in similarity. That change has two
very different causes: the sequence really switched ancestry at a point
(recombination), or that stretch of the genome simply evolves faster
(rate heterogeneity) or is misaligned. Only the first changes the tree.

So the region is tested by building a tree from inside it and a tree from
outside it and asking whether the query sits in a different place, with
support, by more than a region of that length produces by chance.
"""
from __future__ import annotations

import logging
from dataclasses import dataclass, field

import numpy as np

from ..seqio.fasta import GAP, Alignment
from . import backends, newick, nulltest, quartet
from .newick import Node

log = logging.getLogger("recombiscan.phylo")

CONFIRMED = "confirmed"
NOT_CONFIRMED = "not_confirmed"
INCONCLUSIVE = "inconclusive"


@dataclass
class Check:
    name: str
    status: str  # pass | fail | skipped
    detail: str
    values: dict = field(default_factory=dict)


@dataclass
class Confirmation:
    query: str
    major: str
    minor: str
    region: tuple[int, int]
    verdict: str
    reason: str
    checks: list[Check]
    taxa: list[str] = field(default_factory=list)
    outgroup: str | None = None
    tree_in: str | None = None
    tree_out: str | None = None
    backend: str = "nj"
    backend_version: str = ""
    model: str = ""
    support_in: float | None = None
    support_out: float | None = None
    au_p_in: float | None = None
    au_p_out: float | None = None
    nrf: float | None = None
    nrf_p: float | None = None
    null_draws: list[float] = field(default_factory=list)
    null_mean: float | None = None
    quartet_in: float | None = None
    quartet_out: float | None = None
    patristic_in: float | None = None
    patristic_out: float | None = None
    region_sites: dict = field(default_factory=dict)

    @property
    def passed(self) -> int:
        return sum(1 for c in self.checks if c.status == "pass")

    @property
    def failed(self) -> int:
        return sum(1 for c in self.checks if c.status == "fail")

    @property
    def available(self) -> int:
        return sum(1 for c in self.checks if c.status != "skipped")

    def as_row(self) -> dict:
        return {
            "verdict": self.verdict,
            "verdict_reason": self.reason,
            "checks_passed": f"{self.passed}/{self.available}",
            "support_in": _r(self.support_in),
            "support_out": _r(self.support_out),
            "au_p_in": _r(self.au_p_in, 4),
            "au_p_out": _r(self.au_p_out, 4),
            "nrf": _r(self.nrf, 4),
            "nrf_p": _r(self.nrf_p, 4),
            "quartet_in": _r(self.quartet_in, 3),
            "quartet_out": _r(self.quartet_out, 3),
            "patristic_in": _r(self.patristic_in, 5),
            "patristic_out": _r(self.patristic_out, 5),
            "outgroup": self.outgroup or "",
            "tree_backend": (
                f"{self.backend} {self.backend_version}".strip()
                if self.backend_version
                else self.backend
            ),
            "tree_model": self.model,
        }


def _r(v, nd: int = 1):
    return "" if v is None else round(float(v), nd)


# ------------------------------------------------------------ taxon choice


def choose_taxa(
    alignment: Alignment,
    identity: np.ndarray,
    query: str,
    major: str,
    minor: str,
    per_parent: int = 4,
    max_taxa: int = 25,
) -> tuple[list[str], str | None, set[str], set[str]]:
    """The trio, a few relatives of each parent, and the most distant sequence.

    Relatives are included for two reasons: the tanglegram then shows whether
    the parents' clades stay intact — one taxon moving is an event, everything
    moving is a tree nobody should trust — and the support test can ask which
    *lineage* the query joins rather than which individual sequence, which is
    the claim the data can actually support.
    """
    names = alignment.names
    idx = {n: i for i, n in enumerate(names)}
    trio = [query, major, minor]
    chosen = list(trio)
    groups = {major: {major}, minor: {minor}}

    for parent in (major, minor):
        order = np.argsort(-identity[idx[parent]])
        added = 0
        for j in order:
            name = names[int(j)]
            if name in chosen or name == query:
                continue
            chosen.append(name)
            groups[parent].add(name)
            added += 1
            if added >= per_parent:
                break

    # outgroup: the sequence least similar to all three of the trio
    trio_rows = [idx[n] for n in trio]
    best_out, best_score = None, 2.0
    for j, name in enumerate(names):
        if name in chosen:
            continue
        score = float(max(identity[j, r] for r in trio_rows))
        if score < best_score:
            best_out, best_score = name, score
    if best_out is not None:
        chosen.append(best_out)

    kept = set(chosen[:max_taxa])
    return (
        chosen[:max_taxa],
        best_out if best_out in kept else None,
        groups[major] & kept,
        groups[minor] & kept,
    )


# ---------------------------------------------------------------- columns


def region_columns(
    length: int,
    region: tuple[int, int],
    usable: np.ndarray | None,
    other_regions: list[tuple[int, int]] | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Columns inside the region, and columns outside it with other events masked."""
    cols = np.arange(length) if usable is None else np.flatnonzero(usable)
    start, end = region
    inside = cols[(cols >= start - 1) & (cols <= end - 1)]
    blocked = np.zeros(length, dtype=bool)
    blocked[max(start - 1, 0) : min(end, length)] = True
    for lo, hi in other_regions or []:
        blocked[max(lo - 1, 0) : min(hi, length)] = True
    outside = cols[~blocked[cols]]
    return inside, outside


def _variable_sites(matrix: np.ndarray, columns: np.ndarray) -> int:
    if columns.size == 0:
        return 0
    sub = matrix[:, columns]
    out = 0
    for j in range(sub.shape[1]):
        col = sub[:, j]
        col = col[col < GAP]
        if col.size > 1 and np.unique(col).size > 1:
            out += 1
    return out


# ------------------------------------------------------------------- main


def confirm_event(
    alignment: Alignment,
    identity: np.ndarray,
    query: str,
    major: str,
    minor: str,
    region: tuple[int, int],
    usable: np.ndarray | None = None,
    other_regions: list[tuple[int, int]] | None = None,
    backend: str = "auto",
    bootstrap: int = 1000,
    model: str = "GTR+F+G4",
    threads: int = 1,
    seed: int = 0,
    min_support: float = 70.0,
    alpha: float = 0.05,
    min_region_nt: int = 100,
    min_variable_sites: int = 10,
    null_replicates: int = 100,
    per_parent: int = 4,
    max_taxa: int = 25,
) -> Confirmation:
    taxa, outgroup, major_group, minor_group = choose_taxa(
        alignment, identity, query, major, minor, per_parent, max_taxa
    )
    sub = alignment.subset([alignment.index(n) for n in taxa])
    sub_usable = None if usable is None else usable.copy()

    inside, outside = region_columns(
        alignment.length, region, sub_usable, other_regions
    )
    n_var_in = _variable_sites(sub.matrix, inside)
    n_var_out = _variable_sites(sub.matrix, outside)

    conf = Confirmation(
        query=query,
        major=major,
        minor=minor,
        region=region,
        verdict=INCONCLUSIVE,
        reason="",
        checks=[],
        taxa=taxa,
        outgroup=outgroup,
        region_sites={
            "inside_columns": int(inside.size),
            "inside_variable": n_var_in,
            "outside_columns": int(outside.size),
            "outside_variable": n_var_out,
        },
    )

    total_cols = inside.size + outside.size
    if total_cols and inside.size > 0.9 * total_cols:
        conf.reason = (
            f"the region covers {inside.size} of {total_cols} usable columns — "
            "there is almost no outside left to compare it against, so this is "
            "not a localised event"
        )
        conf.checks = [Check("information", "skipped", conf.reason)]
        return conf

    if inside.size < min_region_nt or n_var_in < min_variable_sites:
        conf.reason = (
            f"region is {inside.size} nt with {n_var_in} variable sites "
            f"(needs {min_region_nt} nt and {min_variable_sites} sites) — "
            "too little information to place a tree"
        )
        conf.checks = [
            Check("information", "skipped", conf.reason),
        ]
        return conf

    chosen = backends.resolve(backend)
    aln_in = Alignment(list(sub.names), sub.matrix[:, inside])
    aln_out = Alignment(list(sub.names), sub.matrix[:, outside])

    tree_in = backends.build_tree(
        aln_in, backend=chosen, bootstrap=bootstrap, model=model,
        threads=threads, seed=seed,
    )
    tree_out = backends.build_tree(
        aln_out, backend=chosen, bootstrap=bootstrap, model=model,
        threads=threads, seed=seed,
    )
    conf.tree_in, conf.tree_out = tree_in.newick, tree_out.newick
    conf.backend, conf.model = tree_in.backend, tree_in.model
    conf.backend_version = tree_in.version

    checks: list[Check] = []

    # 1 — clade support on both sides
    # The question is not "is the query a sister of this exact sequence" — the
    # reported parent is a representative of a lineage, and the true donor may
    # be another member of it. What must hold is that the query sits inside the
    # minor parent's lineage and away from the major parent inside the region,
    # and the other way round outside it.
    # Ask which lineage the query joins: the clade must exclude every member of
    # the other parent's lineage, not just that parent's representative. Within
    # a clade of near-identical sequences no individual pairing is supported,
    # but the split between the two lineages is.
    n_taxa = len(sub.names)
    in_group = newick.clade_support(tree_in.tree, {query, minor}, major_group)
    out_group = newick.clade_support(tree_out.tree, {query, major}, minor_group)
    conf.support_in = in_group["support"]
    conf.support_out = out_group["support"]
    limit = max(n_taxa - 2, 3)
    proper_in = in_group["found"] and (in_group["size"] or 99) <= limit
    proper_out = out_group["found"] and (out_group["size"] or 99) <= limit
    ok_in = proper_in and (in_group["support"] or 0) >= min_support
    ok_out = proper_out and (out_group["support"] or 0) >= min_support
    checks.append(
        Check(
            "clade_support",
            "pass" if (ok_in and ok_out) else "fail",
            (
                f"inside the region the query sits in the minor parent's clade "
                f"({in_group['size']} taxa, support {_fmt(in_group['support'])}"
                + (", direct sister" if in_group["sister"] else "")
                + f"); outside it sits with the major parent "
                f"({out_group['size']} taxa, support "
                f"{_fmt(out_group['support'])}"
                + (", direct sister" if out_group["sister"] else "")
                + ")"
                if ok_in and ok_out
                else _clade_failure(query, in_group, out_group, min_support, limit)
            ),
            {"inside": in_group, "outside": out_group},
        )
    )

    # 2 — AU topology test, both directions. IQ-TREE only.
    if chosen == "iqtree":
        try:
            rows_in = backends.iqtree_topology_test(
                aln_in.to_records(), [tree_in.newick, tree_out.newick],
                model=model, threads=threads, seed=seed,
            )
            rows_out = backends.iqtree_topology_test(
                aln_out.to_records(), [tree_out.newick, tree_in.newick],
                model=model, threads=threads, seed=seed,
            )
            # p-AU of the *other* region's tree, judged by this region's data
            conf.au_p_in = rows_in[1]["p_au"]
            conf.au_p_out = rows_out[1]["p_au"]
            rejected = conf.au_p_in < alpha and conf.au_p_out < alpha
            checks.append(
                Check(
                    "au_test",
                    "pass" if rejected else "fail",
                    (
                        f"each region rejects the other's topology "
                        f"(p-AU {conf.au_p_in:.4g} and {conf.au_p_out:.4g})"
                        if rejected
                        else f"a single topology is not rejected by both regions "
                        f"(p-AU {conf.au_p_in:.4g} and {conf.au_p_out:.4g})"
                    ),
                    {"inside": rows_in, "outside": rows_out},
                )
            )
        except RuntimeError as exc:
            checks.append(Check("au_test", "skipped", f"AU test failed: {exc}"))
    else:
        checks.append(
            Check(
                "au_test",
                "skipped",
                f"the AU test needs IQ-TREE; this run used {chosen}",
            )
        )

    # 3 — nRF against random regions of the same length
    null = nulltest.random_region_null(
        sub,
        region,
        usable=sub_usable,
        replicates=null_replicates,
        seed=seed,
        exclude=other_regions,
    )
    if null.get("ok"):
        conf.nrf = null["observed_nrf"]
        conf.nrf_p = null["p_value"]
        conf.null_draws = null["null_draws"]
        conf.null_mean = null["null_mean"]
        passed = null["p_value"] < alpha
        noisy = (
            " — trees from regions this short are poorly resolved, so the "
            "clade-support and quartet checks carry more weight here"
            if null["null_mean"] > 0.4
            else ""
        )
        checks.append(
            Check(
                "nrf_null",
                "pass" if passed else "fail",
                (
                    f"topology difference nRF {conf.nrf} beats random regions of "
                    f"the same length (mean {null['null_mean']}, p = {conf.nrf_p})"
                    + noisy
                    if passed
                    else f"nRF {conf.nrf} is within what random {inside.size} nt "
                    f"regions give (mean {null['null_mean']}, p = {conf.nrf_p})"
                ),
                null,
            )
        )
    else:
        checks.append(
            Check("nrf_null", "skipped", f"null test unavailable: {null.get('note')}")
        )

    # 4 — quartet site patterns
    if outgroup:
        q_in = quartet.support(sub, query, major, minor, outgroup, inside)
        q_out = quartet.support(sub, query, major, minor, outgroup, outside)
        enough = (
            q_in.get("n_informative", 0) >= min_variable_sites
            and q_out.get("n_informative", 0) >= min_variable_sites
        )
        if enough:
            conf.quartet_in = q_in["query_with_minor"]
            conf.quartet_out = q_out["query_with_major"]
            passed = (
                q_in["best"] == "query_with_minor"
                and q_out["best"] == "query_with_major"
            )
            checks.append(
                Check(
                    "quartet",
                    "pass" if passed else "fail",
                    (
                        f"informative sites favour the minor parent inside "
                        f"({conf.quartet_in:.0%} of {q_in['n_informative']}) and the "
                        f"major parent outside ({conf.quartet_out:.0%} of "
                        f"{q_out['n_informative']})"
                        if passed
                        else f"site patterns do not switch parent: inside favours "
                        f"{q_in['best'].replace('query_with_', '')}, outside favours "
                        f"{q_out['best'].replace('query_with_', '')}"
                    ),
                    {"inside": q_in, "outside": q_out},
                )
            )
        else:
            checks.append(
                Check(
                    "quartet",
                    "skipped",
                    "too few quartet-informative sites — no sequence in the set "
                    "sits outside both parent lineages",
                    {"inside": q_in, "outside": q_out},
                )
            )
    else:
        checks.append(Check("quartet", "skipped", "no outgroup available"))

    conf.patristic_in = newick.patristic(tree_in.tree, query, minor)
    conf.patristic_out = newick.patristic(tree_out.tree, query, minor)
    conf.checks = checks
    conf.verdict, conf.reason = _verdict(conf)
    return conf


def _fmt(v) -> str:
    return "n/a" if v is None else f"{v:.0f}"


def _clade_failure(query, in_group, out_group, min_support, limit=3) -> str:
    bits = []
    if not in_group["found"] or (in_group["size"] or 99) > limit:
        bits.append(
            "inside the region the query does not join the minor parent's clade"
        )
    elif (in_group["support"] or 0) < min_support:
        bits.append(
            f"the inside grouping has only {_fmt(in_group['support'])} support"
        )
    if not out_group["found"] or (out_group["size"] or 99) > limit:
        bits.append("outside the region it does not group with the major parent")
    elif (out_group["support"] or 0) < min_support:
        bits.append(
            f"the outside grouping has only {_fmt(out_group['support'])} support"
        )
    return "; ".join(bits) or "the groupings are not as a recombinant would give"


def _verdict(conf: Confirmation) -> tuple[str, str]:
    failed = [c for c in conf.checks if c.status == "fail"]
    passed = [c for c in conf.checks if c.status == "pass"]
    if conf.available == 0:
        return INCONCLUSIVE, "no check could be run"
    if not failed and len(passed) >= 2:
        skipped = [c.name for c in conf.checks if c.status == "skipped"]
        note = (
            f"all {len(passed)} available checks agree"
            if not skipped
            else f"all {len(passed)} available checks agree "
            f"({', '.join(skipped)} not run)"
        )
        return CONFIRMED, note
    if not passed:
        return NOT_CONFIRMED, "; ".join(c.detail for c in failed)
    return (
        INCONCLUSIVE,
        f"{len(passed)} check(s) agree but "
        + "; ".join(f"{c.name}: {c.detail}" for c in failed),
    )
