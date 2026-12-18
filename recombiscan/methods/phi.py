"""PHI test (pairwise homoplasy index), Bruen, Philippe & Bryant 2006.

A dataset-level screen: does the alignment contain recombination at all?
Two biallelic sites are *incompatible* when all four combinations of their
alleles occur, which cannot happen on a single tree without repeat mutation.
If recombination is present, nearby sites are more compatible with each
other than distant ones, so the mean incompatibility among neighbouring
sites is lower than in a dataset whose site order has been shuffled.
"""
from __future__ import annotations

import numpy as np

from ..seqio.fasta import GAP, Alignment

NAME = "PHI"


def biallelic_sites(alignment: Alignment, col_mask=None, min_minor: int = 2) -> np.ndarray:
    """Binary matrix (n_seq, n_sites) of informative biallelic columns."""
    mat = alignment.matrix
    resolved = mat < GAP
    keep_cols = []
    binary = []
    n = alignment.n
    for j in range(alignment.length):
        if col_mask is not None and not col_mask[j]:
            continue
        col = mat[:, j]
        ok = resolved[:, j]
        if ok.sum() < n:  # require a fully resolved column for the 4-gamete test
            continue
        vals, counts = np.unique(col, return_counts=True)
        if vals.size != 2 or counts.min() < min_minor:
            continue
        binary.append((col == vals[1]).astype(np.int8))
        keep_cols.append(j)
    if not binary:
        return np.zeros((n, 0), dtype=np.int8)
    return np.vstack(binary).T


def _incompatibility(bits: np.ndarray, k: int) -> tuple[float, np.ndarray]:
    """Mean incompatibility among site pairs within k positions of each other."""
    m = bits.shape[1]
    scores = []
    for d in range(1, min(k, m - 1) + 1):
        x = bits[:, :-d]
        y = bits[:, d:]
        both = (x & y).any(axis=0)
        nx = (x & (1 - y)).any(axis=0)
        ny = ((1 - x) & y).any(axis=0)
        neither = ((1 - x) & (1 - y)).any(axis=0)
        inc = (both & nx & ny & neither).astype(float)
        scores.append(inc)
    flat = np.concatenate(scores) if scores else np.zeros(0)
    return (float(flat.mean()) if flat.size else np.nan), flat


def run(
    alignment: Alignment,
    col_mask=None,
    neighbours: int = 50,
    permutations: int = 1000,
    seed: int = 0,
) -> dict:
    bits = biallelic_sites(alignment, col_mask)
    m = bits.shape[1]
    if m < 10:
        return {
            "method": NAME,
            "n_sites": m,
            "phi": None,
            "p_value": None,
            "note": "too few fully resolved biallelic sites for the PHI test",
        }
    observed, _ = _incompatibility(bits, neighbours)
    rng = np.random.default_rng(seed)
    null = np.empty(permutations)
    for i in range(permutations):
        perm = rng.permutation(m)
        null[i], _ = _incompatibility(bits[:, perm], neighbours)
    # recombination lowers neighbour incompatibility relative to shuffled order
    p = float((np.sum(null <= observed) + 1) / (permutations + 1))
    return {
        "method": NAME,
        "n_sites": m,
        "phi": round(observed, 6),
        "null_mean": round(float(null.mean()), 6),
        "p_value": p,
        "note": (
            "recombination signal present in the dataset"
            if p < 0.05
            else "no dataset-wide recombination signal"
        ),
    }
