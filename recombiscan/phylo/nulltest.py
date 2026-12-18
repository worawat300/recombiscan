"""Is the topology difference bigger than a short region produces by chance?

A 300 nt window carries few informative sites, so the tree built from it
differs from the whole-alignment tree even with no recombination anywhere.
Comparing the candidate region's tree against the backbone therefore means
nothing on its own. Here the same comparison is repeated for random regions
of the same length, giving the distribution the observed value has to beat.

Null trees are always built with the fast built-in backend: hundreds are
needed, only their topology is used, and the backbone they are compared
against is built the same way, so like is compared with like.
"""
from __future__ import annotations

import numpy as np

from ..seqio.fasta import Alignment
from . import newick, nj


def _tree_for_columns(alignment: Alignment, columns: np.ndarray, model: str):
    sub = alignment.matrix[:, columns]
    return nj.build(alignment.names, sub, model=model)


def random_region_null(
    alignment: Alignment,
    region: tuple[int, int],
    usable: np.ndarray | None = None,
    replicates: int = 100,
    model: str = "k2p",
    seed: int = 0,
    exclude: list[tuple[int, int]] | None = None,
) -> dict:
    """Empirical null for the normalised RF distance of a region's tree.

    `region` is 1-based inclusive. Regions overlapping `region` or any span in
    `exclude` are not sampled, so the null describes the rest of the
    alignment.
    """
    L = alignment.length
    start, end = region
    width = end - start + 1
    if width < 1 or width >= L:
        return {"ok": False, "note": "region covers the whole alignment"}

    cols = np.arange(L) if usable is None else np.flatnonzero(usable)
    blocked = np.zeros(L, dtype=bool)
    blocked[max(start - 1, 0) : min(end, L)] = True
    for lo, hi in exclude or []:
        blocked[max(lo - 1, 0) : min(hi, L)] = True

    backbone_cols = cols[~blocked[cols]]
    if backbone_cols.size < 50:
        return {"ok": False, "note": "too few columns outside the region"}
    backbone = _tree_for_columns(alignment, backbone_cols, model)

    observed_cols = cols[(cols >= start - 1) & (cols <= end - 1)]
    if observed_cols.size < 10:
        return {"ok": False, "note": "too few usable columns inside the region"}
    observed_tree = _tree_for_columns(alignment, observed_cols, model)
    observed = newick.robinson_foulds(observed_tree, backbone)["nrf"]

    rng = np.random.default_rng(seed)
    candidates = [
        s for s in range(0, L - width + 1)
        if not blocked[s : s + width].any()
    ]
    if len(candidates) < 5:
        return {
            "ok": False,
            "observed_nrf": observed,
            "note": "not enough unblocked regions of this length to build a null",
        }

    draws: list[float] = []
    picks = rng.choice(len(candidates), size=min(replicates, len(candidates) * 4),
                       replace=len(candidates) < replicates)
    for p in picks:
        s = candidates[int(p)]
        sel = cols[(cols >= s) & (cols < s + width)]
        if sel.size < 10:
            continue
        tree = _tree_for_columns(alignment, sel, model)
        draws.append(newick.robinson_foulds(tree, backbone)["nrf"])
    if len(draws) < 10:
        return {"ok": False, "observed_nrf": observed, "note": "null sampling failed"}

    arr = np.asarray(draws)
    exceed = int((arr >= observed).sum())
    return {
        "ok": True,
        "observed_nrf": round(float(observed), 4),
        "null_mean": round(float(arr.mean()), 4),
        "null_sd": round(float(arr.std()), 4),
        "null_n": int(arr.size),
        "exceeding": exceed,
        "p_value": round((exceed + 1) / (arr.size + 1), 4),
        "null_draws": [round(float(x), 4) for x in arr],
        "backbone_newick": newick.write(backbone),
    }
