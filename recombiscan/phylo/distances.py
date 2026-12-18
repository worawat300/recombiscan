"""Pairwise evolutionary distances for the built-in tree backend."""
from __future__ import annotations

import numpy as np

from ..seqio.fasta import GAP


def _counts(matrix: np.ndarray, i: int, j: int, mask: np.ndarray | None):
    a, b = matrix[i], matrix[j]
    ok = (a < GAP) & (b < GAP)
    if mask is not None:
        ok = ok & mask
    a, b = a[ok], b[ok]
    n = a.size
    if n == 0:
        return 0, 0, 0
    diff = a != b
    # purines A(0)/G(2); pyrimidines C(1)/T(3)
    purine = (a == 0) | (a == 2)
    purine_b = (b == 0) | (b == 2)
    transition = diff & (purine == purine_b)
    return n, int(transition.sum()), int(diff.sum() - transition.sum())


def jc69(p: float) -> float:
    if p <= 0:
        return 0.0
    inner = 1.0 - (4.0 / 3.0) * p
    if inner <= 0:
        return 2.0  # saturated; a large but finite distance keeps NJ usable
    return -0.75 * np.log(inner)


def k2p(s: float, v: float) -> float:
    a = 1.0 - 2.0 * s - v
    b = 1.0 - 2.0 * v
    if a <= 0 or b <= 0:
        return 2.0
    return -0.5 * np.log(a) - 0.25 * np.log(b)


def distance_matrix(
    matrix: np.ndarray,
    model: str = "k2p",
    mask: np.ndarray | None = None,
) -> np.ndarray:
    n = matrix.shape[0]
    out = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            total, s_count, v_count = _counts(matrix, i, j, mask)
            if total == 0:
                d = 2.0
            elif model == "jc69":
                d = jc69((s_count + v_count) / total)
            elif model == "k2p":
                d = k2p(s_count / total, v_count / total)
            elif model == "p":
                d = (s_count + v_count) / total
            else:
                raise ValueError(f"unknown distance model {model!r}")
            out[i, j] = out[j, i] = float(d)
    return out
