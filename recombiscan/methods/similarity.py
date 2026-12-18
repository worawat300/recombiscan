"""Sliding-window similarity profiles — the plot the analyst reads, and the
raw material for Bootscan."""
from __future__ import annotations

import numpy as np

from ..seqio.fasta import GAP, Alignment


def window_centres(length: int, window: int, step: int) -> np.ndarray:
    starts = np.arange(0, max(length - window + 1, 1), step)
    return starts


def profile(
    alignment: Alignment,
    query: int,
    others: list[int],
    window: int = 200,
    step: int = 20,
    col_mask: np.ndarray | None = None,
) -> dict:
    """Per-window identity of `query` against each sequence in `others`."""
    mat = alignment.matrix
    resolved = mat < GAP
    if col_mask is not None:
        resolved = resolved & col_mask
    L = alignment.length
    starts = window_centres(L, window, step)
    centres = np.minimum(starts + window // 2, L - 1) + 1

    out = np.full((len(others), starts.size), np.nan)
    for row, o in enumerate(others):
        shared = resolved[query] & resolved[o]
        same = (mat[query] == mat[o]) & shared
        cs_shared = np.concatenate([[0], np.cumsum(shared)])
        cs_same = np.concatenate([[0], np.cumsum(same)])
        ends = np.minimum(starts + window, L)
        denom = cs_shared[ends] - cs_shared[starts]
        num = cs_same[ends] - cs_same[starts]
        with np.errstate(invalid="ignore", divide="ignore"):
            out[row] = np.where(denom >= window * 0.5, num / np.maximum(denom, 1), np.nan)

    return {
        "position": centres.astype(int).tolist(),
        "window": window,
        "step": step,
        "query": alignment.names[query],
        "series": {
            alignment.names[o]: [None if np.isnan(v) else round(float(v), 5) for v in out[row]]
            for row, o in enumerate(others)
        },
    }
