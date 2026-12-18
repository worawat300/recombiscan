"""Bootscan.

Within each window the columns are resampled with replacement; the support
for "query is closer to parent B than to parent A" is the fraction of
replicates in which that holds. A genuine donated block gives a contiguous
run of windows with high support. The run's significance is a binomial tail
on the replicates, corrected for the number of windows scanned.

Bootscan is the slowest method here, so by default it is run only on
triplets that a faster method already flagged.
"""
from __future__ import annotations

import numpy as np
from scipy.stats import binom

from ..seqio.fasta import GAP, Alignment
from .base import Event, MethodResult

NAME = "Bootscan"


def _window_support(
    mat: np.ndarray,
    resolved: np.ndarray,
    q: int,
    a: int,
    b: int,
    starts: np.ndarray,
    window: int,
    replicates: int,
    rng: np.random.Generator,
) -> np.ndarray:
    L = mat.shape[1]
    support = np.zeros(starts.size)
    ma_all = ((mat[q] == mat[a]) & resolved[q] & resolved[a]).astype(np.int8)
    mb_all = ((mat[q] == mat[b]) & resolved[q] & resolved[b]).astype(np.int8)
    usable = resolved[q] & resolved[a] & resolved[b]
    for w, s in enumerate(starts):
        e = min(s + window, L)
        cols = np.flatnonzero(usable[s:e]) + s
        if cols.size < window * 0.5:
            support[w] = np.nan
            continue
        idx = rng.integers(0, cols.size, size=(replicates, cols.size))
        picked = cols[idx]
        da = ma_all[picked].sum(axis=1)
        db = mb_all[picked].sum(axis=1)
        support[w] = float((db > da).mean())
    return support


def scan(
    alignment: Alignment,
    col_mask: np.ndarray | None = None,
    window: int = 200,
    step: int = 20,
    replicates: int = 200,
    threshold: float = 0.70,
    restrict_to: list[tuple[str, str, str]] | None = None,
    seed: int = 0,
    progress=None,
    **_,
) -> MethodResult:
    mat = alignment.matrix
    resolved = mat < GAP
    if col_mask is not None:
        resolved = resolved & col_mask
    L = alignment.length
    starts = np.arange(0, max(L - window + 1, 1), step)
    rng = np.random.default_rng(seed)

    if restrict_to is None:
        return MethodResult(
            NAME, [], 0, ["Bootscan needs candidate triplets; none were supplied"]
        )

    name_to_idx = {n: i for i, n in enumerate(alignment.names)}
    events: list[Event] = []
    n_tests = 0
    seen: set[tuple[str, str, str]] = set()

    total = len(restrict_to)
    for done, (query, major, minor) in enumerate(restrict_to, 1):
        if progress is not None:
            progress(done, total)
        key = (query, major, minor)
        if key in seen:
            continue
        seen.add(key)
        try:
            q, a, b = name_to_idx[query], name_to_idx[major], name_to_idx[minor]
        except KeyError:
            continue
        n_tests += 1
        support = _window_support(
            mat, resolved, q, a, b, starts, window, replicates, rng
        )
        hits = np.nan_to_num(support, nan=0.0) >= threshold
        if not hits.any():
            continue
        # longest contiguous run of supported windows
        best_len = best_start = cur_len = 0
        cur_start = 0
        for i, h in enumerate(hits):
            if h:
                if cur_len == 0:
                    cur_start = i
                cur_len += 1
                if cur_len > best_len:
                    best_len, best_start = cur_len, cur_start
            else:
                cur_len = 0
        run = support[best_start : best_start + best_len]
        mean_support = float(np.nanmean(run))
        successes = int(round(mean_support * replicates))
        p = float(min(1.0, binom.sf(successes - 1, replicates, 0.5) * starts.size))
        if p >= 1.0:
            continue
        start = int(starts[best_start]) + 1
        end = int(min(starts[best_start + best_len - 1] + window, L))
        events.append(
            Event(
                method=NAME,
                query=query,
                parent_major=major,
                parent_minor=minor,
                start=start,
                end=end,
                p_value=p,
                statistic=mean_support * 100.0,
                extra={
                    "mean_support_pct": round(mean_support * 100, 1),
                    "windows_supported": int(best_len),
                    "replicates": replicates,
                },
            )
        )
    return MethodResult(NAME, events, n_tests)
