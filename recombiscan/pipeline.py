"""The Phase 1 pipeline: FASTA in, reported events out."""
from __future__ import annotations

import json
import logging
import time
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .align.mafft import MafftNotAvailable, load_or_align
from .phylo import backends as tree_backends
from .phylo import confirm as phylo_confirm
from .methods import bootscan, maxchi, phi, rdp, siscan
from .methods.base import (
    MethodResult,
    pairwise_identity,
    windowed_candidate_parents,
)
from .methods.similarity import profile
from .seqio.fasta import Alignment, write_fasta
from .seqio.qc import column_mask, run_qc
from .stats import breakpoints, consensus, correction

log = logging.getLogger("recombiscan")

SCANNERS = {
    "rdp": ("RDP", rdp.scan),
    "maxchi": ("MaxChi", maxchi.scan_maxchi),
    "chimaera": ("Chimaera", maxchi.scan_chimaera),
    "siscan": ("SiScan", siscan.scan),
}
DEFAULT_METHODS = ["rdp", "maxchi", "chimaera", "bootscan", "siscan"]


@dataclass
class Params:
    window: int = 200
    step: int = 20
    alpha: float = 0.05
    min_methods: int = 3
    max_parents: int = 20
    methods: list[str] = field(default_factory=lambda: list(DEFAULT_METHODS))
    correction: str = "bonferroni"
    chimaera_sites: int = 10
    bootscan_replicates: int = 200
    bootscan_threshold: float = 0.70
    phi_permutations: int = 1000
    max_ambiguous: float = 0.05
    max_gap: float = 0.50
    max_site_gap: float = 0.20
    align: bool = False
    threads: int = 1
    seed: int = 0
    refine_replicates: int = 300
    confirm: bool = True
    tree_backend: str = "auto"
    tree_model: str = "GTR+F+G4"
    bootstrap: int = 1000
    min_support: float = 70.0
    min_region_nt: int = 100
    min_variable_sites: int = 10
    null_replicates: int = 100
    confirm_neighbours: int = 4
    confirm_max_taxa: int = 25
    full_tip_labels: bool = False

    def as_dict(self) -> dict:
        return dict(self.__dict__)


@dataclass
class RunResult:
    params: Params
    alignment: Alignment
    qc: object
    phi: dict
    per_method: dict[str, MethodResult]
    reported: list
    candidates: list
    profiles: dict
    timings: dict
    n_tests: int
    confirmations: dict = field(default_factory=dict)
    tree_backend: str = ""



def _fmt_secs(seconds: float) -> str:
    s = int(round(max(seconds, 0)))
    if s < 60:
        return f"{s}s"
    m, s = divmod(s, 60)
    if m < 60:
        return f"{m}m {s:02d}s"
    h, m = divmod(m, 60)
    return f"{h}h {m:02d}m"


def _ticker(step, key: str, label: str, quiet: float = 10.0, every: float = 15.0):
    """A progress callback for a method, reporting at most every `every` s.

    Long methods used to run in complete silence — Bootscan took ten minutes
    on a real dataset without printing a line — so there was no way to tell a
    slow run from a stuck one. Nothing is said in the first `quiet` seconds,
    which keeps the fast methods as quiet as they were.
    """
    start = time.time()
    last = [0.0]

    def tick(done: int, total: int) -> None:
        now = time.time()
        waited = now - start
        if waited < quiet or now - last[0] < every:
            return
        last[0] = now
        pct = 100.0 * done / total if total else 0.0
        left = (waited / done) * (total - done) if done else 0.0
        detail = (
            f"{label} {pct:.0f}% ({done:,}/{total:,}), "
            f"{_fmt_secs(waited)} so far, about {_fmt_secs(left)} left"
        )
        step(key, "running", detail)
        log.info("%s", detail)

    return tick


def _flag_candidates(results: dict[str, MethodResult], alpha: float):
    """Triplets any fast method flagged — Bootscan's work list."""
    seen: list[tuple[str, str, str]] = []
    keys: set[tuple[str, str, str]] = set()
    for res in results.values():
        for e in res.events:
            if e.p_value <= alpha and e.key() not in keys:
                keys.add(e.key())
                seen.append(e.key())
    return seen


STEPS = [
    ("load", "Load and align"),
    ("qc", "Input QC"),
    ("identity", "Candidate parents"),
    ("phi", "PHI test"),
    ("scan", "Detection methods"),
    ("bootscan", "Bootscan"),
    ("consensus", "Consensus"),
    ("refine", "Breakpoint refinement"),
    ("confirm", "Phylogenetic confirmation"),
]


def run(
    input_path,
    outdir,
    params: Params | None = None,
    progress=None,
) -> RunResult:
    """Run the pipeline. `progress(step, state, detail)` is called as each
    stage starts and finishes, so a caller can show where the run is."""
    params = params or Params()

    def step(name: str, state: str, detail: str = "") -> None:
        if progress is not None:
            try:
                progress(name, state, detail)
            except Exception:  # a broken display must not stop the analysis
                log.debug("progress callback failed", exc_info=True)

    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    timings: dict[str, float] = {}

    t0 = time.time()
    step("load", "running")
    try:
        alignment = load_or_align(
            input_path, threads=params.threads, force_align=params.align, log=log
        )
    except MafftNotAvailable as exc:
        raise SystemExit(f"error: {exc}")
    timings["load_align"] = time.time() - t0
    log.info("loaded %d sequences, %d columns", alignment.n, alignment.length)
    step("load", "done", f"{alignment.n} sequences, {alignment.length} columns")

    t0 = time.time()
    step("qc", "running")
    qc = run_qc(
        alignment,
        max_ambiguous=params.max_ambiguous,
        max_gap=params.max_gap,
    )
    for flag in qc.excluded:
        log.warning("%s excluded — %s (%s)", flag.name, flag.detail, flag.reason)
    for note in qc.warnings:
        log.warning("%s", note)
    alignment = qc.alignment
    mask = column_mask(alignment, params.max_site_gap)
    log.info(
        "%d sequences after QC; %d/%d columns usable",
        alignment.n,
        int(mask.sum()),
        alignment.length,
    )
    write_fasta(outdir / "alignment.qc.fasta", alignment.to_records())
    timings["qc"] = time.time() - t0
    step(
        "qc",
        "done",
        f"{alignment.n} kept, {len(qc.excluded)} excluded, "
        f"{int(mask.sum())}/{alignment.length} columns usable",
    )

    t0 = time.time()
    step("identity", "running")
    identity = pairwise_identity(alignment, mask)
    pool = windowed_candidate_parents(
        alignment,
        window=max(params.window, 100),
        step=max(params.window // 2, 50),
        max_parents=params.max_parents,
        col_mask=mask,
        identity=identity,
    )
    timings["identity"] = time.time() - t0
    log.info(
        "candidate parents per query: %d (from per-window best matches)",
        len(pool[0]) if pool else 0,
    )
    step("identity", "done", f"{len(pool[0]) if pool else 0} per query")

    t0 = time.time()
    step("phi", "running")
    phi_result = phi.run(
        alignment,
        col_mask=mask,
        permutations=params.phi_permutations,
        seed=params.seed,
    )
    timings["phi"] = time.time() - t0
    if phi_result.get("p_value") is None:
        log.warning("PHI test: %s", phi_result.get("note"))
    else:
        log.info(
            "PHI test: p = %.3g on %d sites — %s",
            phi_result["p_value"],
            phi_result["n_sites"],
            phi_result["note"],
        )
    step(
        "phi",
        "done",
        "p = %.3g" % phi_result["p_value"]
        if phi_result.get("p_value") is not None
        else "not available",
    )

    per_method: dict[str, MethodResult] = {}
    total_tests = 0
    scan_keys = [k for k in params.methods if k != "bootscan"]
    step("scan", "running", ", ".join(SCANNERS[k][0] for k in scan_keys if k in SCANNERS))
    for key in params.methods:
        if key == "bootscan":
            continue
        if key not in SCANNERS:
            raise SystemExit(f"error: unknown method '{key}'")
        label, fn = SCANNERS[key]
        t0 = time.time()
        res = fn(
            alignment,
            col_mask=mask,
            window=params.window,
            step=params.step,
            max_parents=params.max_parents,
            identity=identity,
            pool=pool,
            site_window=params.chimaera_sites,
            progress=_ticker(step, "scan", label),
        )
        res = _correct(res, params)
        timings[label] = time.time() - t0
        total_tests += res.n_tests
        per_method[label] = res
        log.info(
            "%s: %d tests, %d hits at p <= %g (%.1fs)",
            label,
            res.n_tests,
            sum(1 for e in res.events if e.p_value <= params.alpha),
            params.alpha,
            timings[label],
        )

    step(
        "scan",
        "done",
        ", ".join(
            f"{m} {sum(1 for e in r.events if e.p_value <= params.alpha)}"
            for m, r in per_method.items()
        ),
    )

    if "bootscan" in params.methods:
        work = _flag_candidates(per_method, params.alpha)
        step("bootscan", "running", f"{len(work)} candidate triplets")
        t0 = time.time()
        res = bootscan.scan(
            alignment,
            col_mask=mask,
            window=params.window,
            step=params.step,
            replicates=params.bootscan_replicates,
            threshold=params.bootscan_threshold,
            restrict_to=work,
            seed=params.seed,
            progress=_ticker(step, "bootscan", "Bootscan"),
        )
        res = _correct(res, params)
        timings["Bootscan"] = time.time() - t0
        total_tests += res.n_tests
        per_method["Bootscan"] = res
        hits = sum(1 for e in res.events if e.p_value <= params.alpha)
        log.info(
            "Bootscan: %d candidate triplets, %d hits (%.1fs)",
            res.n_tests,
            hits,
            timings["Bootscan"],
        )
        step("bootscan", "done", f"{hits} hits")

    step("consensus", "running")
    all_events = [e for res in per_method.values() for e in res.events]
    reported, leftovers = consensus.cluster(
        all_events, min_methods=params.min_methods, alpha=params.alpha
    )
    reported = consensus.collapse_by_region(reported)
    reported = consensus.drop_complementary(reported)
    reported = consensus.drop_redundant(reported)
    reported = consensus.drop_recombinant_as_parent(reported)
    log.info(
        "consensus (>= %d methods): %d events reported, %d single-method candidates",
        params.min_methods,
        len(reported),
        len(leftovers),
    )

    step(
        "consensus",
        "done",
        f"{len(reported)} events, {len(leftovers)} single-method candidates",
    )

    t0 = time.time()
    step("refine", "running")
    profiles: dict[str, dict] = {}
    for ev in reported:
        ref = breakpoints.refine(
            alignment,
            ev.query,
            ev.parent_major,
            ev.parent_minor,
            col_mask=mask,
            replicates=params.refine_replicates,
            seed=params.seed,
        )
        if ref:
            ev.start, ev.end = ref["start"], ref["end"]
            ev.start_ci, ev.end_ci = ref["start_ci"], ref["end_ci"]
        q = alignment.index(ev.query)
        others = [alignment.index(ev.parent_major), alignment.index(ev.parent_minor)]
        prof = profile(
            alignment, q, others, window=params.window, step=params.step, col_mask=mask
        )
        prof["quality"] = breakpoints.region_quality(
            alignment, ev.query, ev.start, ev.end, mask
        )
        prof["event"] = {"start": ev.start, "end": ev.end}
        profiles[f"{ev.query}|{ev.parent_major}|{ev.parent_minor}"] = prof
    timings["refine"] = time.time() - t0
    step("refine", "done", f"{len(reported)} events refined")

    confirmations: dict = {}
    backend_used = ""
    if params.confirm and reported:
        t0 = time.time()
        step("confirm", "running")
        backend_used = tree_backends.resolve(params.tree_backend)
        log.info("phylogenetic confirmation using %s", backend_used)
        if backend_used != "iqtree":
            log.warning(
                "the AU topology test needs IQ-TREE; it will be skipped "
                "(install IQ-TREE 2 and rerun for the full set of checks)"
            )
        by_query: dict[str, list[tuple[int, int]]] = {}
        for ev in reported:
            by_query.setdefault(ev.query, []).append((ev.start, ev.end))
        for ev in reported:
            others = [r for r in by_query[ev.query] if r != (ev.start, ev.end)]
            try:
                conf = phylo_confirm.confirm_event(
                    alignment,
                    identity,
                    ev.query,
                    ev.parent_major,
                    ev.parent_minor,
                    (ev.start, ev.end),
                    usable=mask,
                    other_regions=others,
                    backend=backend_used,
                    bootstrap=params.bootstrap,
                    model=params.tree_model,
                    threads=params.threads,
                    seed=params.seed,
                    min_support=params.min_support,
                    alpha=params.alpha,
                    min_region_nt=params.min_region_nt,
                    min_variable_sites=params.min_variable_sites,
                    null_replicates=params.null_replicates,
                    per_parent=params.confirm_neighbours,
                    max_taxa=params.confirm_max_taxa,
                )
            except Exception as exc:  # a tree program failing must not lose the run
                log.error("confirmation failed for %s: %s", ev.query, exc)
                continue
            confirmations[f"{ev.query}|{ev.parent_major}|{ev.parent_minor}"] = conf
            log.info(
                "%s %s-%s: %s (%s)",
                ev.query,
                ev.start,
                ev.end,
                conf.verdict,
                conf.reason[:90],
            )
        timings["confirm"] = time.time() - t0
        counts: dict[str, int] = {}
        for c in confirmations.values():
            counts[c.verdict] = counts.get(c.verdict, 0) + 1
        step(
            "confirm",
            "done",
            ", ".join(f"{n} {v.replace('_', ' ')}" for v, n in sorted(counts.items()))
            or "nothing to confirm",
        )
    elif params.confirm:
        step("confirm", "skipped", "no event to confirm")
    else:
        step("confirm", "skipped", "turned off")

    return RunResult(
        params=params,
        alignment=alignment,
        qc=qc,
        phi=phi_result,
        per_method=per_method,
        reported=reported,
        candidates=leftovers,
        profiles=profiles,
        timings=timings,
        n_tests=total_tests,
        confirmations=confirmations,
        tree_backend=backend_used,
    )


def _correct(res: MethodResult, params: Params) -> MethodResult:
    if not res.events:
        return res
    raw = [e.p_value for e in res.events]
    adj = correction.apply(params.correction, raw, max(res.n_tests, len(raw)))
    for e, p_raw, p_adj in zip(res.events, raw, adj):
        e.extra["p_raw"] = p_raw
        e.p_value = float(p_adj)
    res.events = [e for e in res.events if e.p_value <= 1.0]
    return res
