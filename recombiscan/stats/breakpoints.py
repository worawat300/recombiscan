"""Breakpoint refinement and confidence intervals.

The reported span from each method is coarse: window methods can only place
a boundary to the nearest step, and the triplet scan places it at the last
informative site. Here the boundaries are re-estimated on the triplet's
informative sites alone, and a confidence interval is obtained by
bootstrapping those sites.
"""
from __future__ import annotations

import numpy as np

from ..methods.base import informative_pattern, max_segment
from ..seqio.fasta import Alignment


def _best_span(positions: np.ndarray, signs: np.ndarray) -> tuple[int, int, int] | None:
    i, j, score = max_segment(signs)
    if score <= 0:
        return None
    return int(positions[i]), int(positions[j]), score


def refine(
    alignment: Alignment,
    query: str,
    parent_major: str,
    parent_minor: str,
    col_mask=None,
    replicates: int = 300,
    seed: int = 0,
) -> dict | None:
    """Re-estimate the donated block for one triplet, with bootstrap CIs."""
    names = alignment.names
    try:
        q = names.index(query)
        a = names.index(parent_major)
        b = names.index(parent_minor)
    except ValueError:
        return None

    positions, signs = informative_pattern(alignment.matrix, q, a, b, col_mask)
    if positions.size < 4:
        return None

    point = _best_span(positions, signs)
    if point is None:
        return None
    start, end, score = point

    rng = np.random.default_rng(seed)
    m = positions.size
    starts = np.empty(replicates, dtype=float)
    ends = np.empty(replicates, dtype=float)
    valid = 0
    for r in range(replicates):
        # resample informative sites, keeping their order along the sequence
        idx = np.sort(rng.integers(0, m, size=m))
        res = _best_span(positions[idx], signs[idx])
        if res is None:
            continue
        starts[valid], ends[valid] = res[0], res[1]
        valid += 1
    if valid < replicates * 0.5:
        return {
            "start": start + 1,
            "end": end + 1,
            "start_ci": (start + 1, start + 1),
            "end_ci": (end + 1, end + 1),
            "score": int(score),
            "n_informative": int(m),
            "note": "bootstrap unstable — CI not estimated",
        }

    s_lo, s_hi = np.percentile(starts[:valid], [2.5, 97.5])
    e_lo, e_hi = np.percentile(ends[:valid], [2.5, 97.5])
    return {
        "start": start + 1,
        "end": end + 1,
        "start_ci": (int(round(s_lo)) + 1, int(round(s_hi)) + 1),
        "end_ci": (int(round(e_lo)) + 1, int(round(e_hi)) + 1),
        "score": int(score),
        "n_informative": int(m),
    }


def region_quality(
    alignment: Alignment, query: str, start: int, end: int, col_mask=None
) -> dict:
    """Checks that separate a real donated block from an alignment artefact."""
    from ..seqio.fasta import AMBIG, GAP

    i = alignment.names.index(query)
    lo, hi = max(start - 1, 0), min(end, alignment.length)
    region = alignment.matrix[:, lo:hi]
    q_region = region[i]
    flank = 20
    near = alignment.matrix[
        :, max(lo - flank, 0) : min(hi + flank, alignment.length)
    ]
    return {
        "region_length": int(hi - lo),
        "ambiguous_pct_query": round(float((q_region == AMBIG).mean() * 100), 2),
        "gap_pct_query": round(float((q_region == GAP).mean() * 100), 2),
        "gap_pct_alignment_near": round(float((near == GAP).mean() * 100), 2),
    }
