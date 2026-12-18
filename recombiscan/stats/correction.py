"""Multiple-testing correction. A scan runs millions of tests; without this
every dataset 'has' recombination."""
from __future__ import annotations

import numpy as np


def bonferroni(p: np.ndarray | list[float], n_tests: int) -> np.ndarray:
    p = np.asarray(p, dtype=float)
    return np.minimum(1.0, p * max(n_tests, 1))


def holm(p: np.ndarray | list[float], n_tests: int | None = None) -> np.ndarray:
    p = np.asarray(p, dtype=float)
    m = len(p) if n_tests is None else max(n_tests, len(p))
    order = np.argsort(p)
    adjusted = np.empty_like(p)
    running = 0.0
    for rank, idx in enumerate(order):
        val = min(1.0, (m - rank) * p[idx])
        running = max(running, val)
        adjusted[idx] = running
    return adjusted


def benjamini_hochberg(p: np.ndarray | list[float]) -> np.ndarray:
    p = np.asarray(p, dtype=float)
    m = p.size
    if m == 0:
        return p
    order = np.argsort(p)
    ranked = p[order] * m / np.arange(1, m + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty_like(p)
    out[order] = np.minimum(ranked, 1.0)
    return out


METHODS = {"bonferroni": bonferroni, "holm": holm, "bh": benjamini_hochberg}


def apply(name: str, p, n_tests: int):
    name = name.lower()
    if name not in METHODS:
        raise ValueError(f"unknown correction '{name}' (choose from {sorted(METHODS)})")
    if name == "bh":
        return METHODS[name](p)
    if name == "holm":
        return METHODS[name](p, n_tests)
    return METHODS[name](p, n_tests)
