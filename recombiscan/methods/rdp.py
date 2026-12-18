"""RDP-style triplet scan.

For every triplet (query | parent A, parent B) the informative sites are
reduced to a +1/-1 walk. A recombinant region shows up as a run of sites
that consistently favour one parent. The maximal-scoring run is found with
Kadane's algorithm, and its significance is the binomial probability of
seeing that many sites favour one parent inside a run of that length, given
the triplet's overall proportion -- corrected for the number of runs that
could have been chosen.
"""
from __future__ import annotations

import numpy as np
from scipy.stats import binom

from ..seqio.fasta import Alignment
from .base import (
    Event,
    MethodResult,
    count_triplets,
    informative_pattern,
    max_segment,
    pairwise_identity,
    triplets,
    windowed_candidate_parents,
)

NAME = "RDP"


def _segment_pvalue(k: int, m: int, p0: float, n_sites: int) -> float:
    """Binomial tail for k/m sites favouring the minor parent, run-corrected."""
    if m == 0 or k <= 0:
        return 1.0
    p0 = min(max(p0, 1e-9), 1 - 1e-9)
    raw = float(binom.sf(k - 1, m, p0))
    # number of contiguous runs that could have produced this score
    n_runs = max(n_sites * (n_sites + 1) / 2, 1.0)
    return float(min(1.0, raw * n_runs))


def scan(
    alignment: Alignment,
    col_mask: np.ndarray | None = None,
    max_parents: int = 20,
    min_informative: int = 6,
    identity: np.ndarray | None = None,
    pool: list | None = None,
    progress=None,
    **_,
) -> MethodResult:
    mat = alignment.matrix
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
        n_sites = positions.size
        if n_sites < min_informative:
            continue
        n_tests += 1

        # both orientations: the "minor parent" may be either of the two
        for sgn, major, minor in ((1, a, b), (-1, b, a)):
            s = signs * sgn
            i, j, score = max_segment(s)
            if score <= 0:
                continue
            seg = s[i : j + 1]
            m = seg.size
            k = int((seg < 0).sum())  # sites favouring the minor parent
            p0 = float((s < 0).mean())
            if k <= m * p0:
                continue
            p = _segment_pvalue(k, m, p0, n_sites)
            if p >= 1.0:
                continue
            events.append(
                Event(
                    method=NAME,
                    query=alignment.names[q],
                    parent_major=alignment.names[major],
                    parent_minor=alignment.names[minor],
                    start=int(positions[i]) + 1,
                    end=int(positions[j]) + 1,
                    p_value=p,
                    statistic=float(score),
                    n_informative=int(m),
                    extra={"sites_minor": k, "sites_in_segment": m},
                )
            )
    return MethodResult(NAME, events, n_tests)
