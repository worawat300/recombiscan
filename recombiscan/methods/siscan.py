"""SiScan-style window scan.

Within a sliding window of alignment columns, the informative sites of the
triplet are counted. Under no recombination the two parents should be
favoured in roughly the window-independent global proportion; a donated
block shows up as a window whose imbalance is many standard deviations from
that proportion.
"""
from __future__ import annotations

import numpy as np
from scipy.stats import norm

from ..seqio.fasta import Alignment
from .base import (
    Event,
    MethodResult,
    count_triplets,
    informative_pattern,
    pairwise_identity,
    triplets,
    windowed_candidate_parents,
)

NAME = "SiScan"


def _scan_triplet(positions, signs, L, window, step, min_sites):
    starts = np.arange(0, max(L - window + 1, 1), step)
    if positions.size < min_sites:
        return None
    p_b = float((signs < 0).mean())
    if p_b <= 0 or p_b >= 1:
        return None

    # counts per window via searchsorted on informative-site positions
    left = np.searchsorted(positions, starts, side="left")
    right = np.searchsorted(positions, np.minimum(starts + window, L), side="left")
    is_b = (signs < 0).astype(np.int64)
    cum_b = np.concatenate([[0], np.cumsum(is_b)])

    n_w = right - left
    k_b = cum_b[right] - cum_b[left]
    ok = n_w >= min_sites
    if not ok.any():
        return None

    mu = n_w * p_b
    sd = np.sqrt(np.maximum(n_w * p_b * (1 - p_b), 1e-9))
    z = np.where(ok, (k_b - mu) / sd, -np.inf)
    best = int(np.argmax(z))
    if not np.isfinite(z[best]) or z[best] <= 0:
        return None
    p = float(min(1.0, norm.sf(z[best]) * int(ok.sum())))
    if p >= 1.0:
        return None
    s = int(starts[best])
    e = int(min(s + window, L))
    return s + 1, e, float(z[best]), p, int(n_w[best])


def scan(
    alignment: Alignment,
    col_mask=None,
    window: int = 200,
    step: int = 20,
    max_parents: int = 20,
    min_informative: int = 6,
    identity=None,
    pool=None,
    progress=None,
    **_,
) -> MethodResult:
    mat = alignment.matrix
    L = alignment.length
    if pool is None:
        if identity is None:
            identity = pairwise_identity(alignment, col_mask)
        pool = windowed_candidate_parents(
            alignment, col_mask=col_mask, max_parents=max_parents, identity=identity
        )
    events: list[Event] = []
    n_tests = 0
    total = count_triplets(alignment.n, pool)
    for done, (q, a, b) in enumerate(triplets(alignment.n, pool), 1):
        if progress is not None:
            progress(done, total)
        positions, signs = informative_pattern(mat, q, a, b, col_mask)
        if positions.size < min_informative:
            continue
        n_tests += 1
        for sgn, major, minor in ((1, a, b), (-1, b, a)):
            res = _scan_triplet(positions, signs * sgn, L, window, step, min_informative)
            if res is None:
                continue
            start, end, z, p, n_sites = res
            events.append(
                Event(
                    method=NAME,
                    query=alignment.names[q],
                    parent_major=alignment.names[major],
                    parent_minor=alignment.names[minor],
                    start=start,
                    end=end,
                    p_value=p,
                    statistic=z,
                    n_informative=n_sites,
                    extra={"z": round(z, 3)},
                )
            )
    return MethodResult(NAME, events, n_tests)
