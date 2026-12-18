"""MaxChi and Chimaera.

Both reduce a triplet to the same +1/-1 informative-site series and ask
whether the proportion favouring each parent changes along the sequence.

MaxChi slides a single split point and takes the largest 2x2 chi-square
between the two halves -- it finds one breakpoint.
Chimaera slides a fixed-width window of informative sites and compares it
against everything outside -- it finds an internal donated block with two
breakpoints.
"""
from __future__ import annotations

import numpy as np
from scipy.stats import chi2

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


def _chi2_2x2(a: np.ndarray, b: np.ndarray, c: np.ndarray, d: np.ndarray) -> np.ndarray:
    """Vectorised 2x2 chi-square with Yates-free formula; zero when degenerate."""
    n = a + b + c + d
    num = (a * d - b * c).astype(float) ** 2 * n
    den = ((a + b) * (c + d) * (a + c) * (b + d)).astype(float)
    with np.errstate(divide="ignore", invalid="ignore"):
        out = np.where(den > 0, num / den, 0.0)
    return out


def _events_from_split(
    alignment, q, a, b, positions, signs, min_half: int
) -> list[Event]:
    m = positions.size
    favour_a = (signs > 0).astype(np.int64)
    cum_a = np.cumsum(favour_a)
    cum_n = np.arange(1, m + 1)
    total_a = cum_a[-1]

    lo, hi = min_half, m - min_half
    if hi <= lo:
        return []
    idx = np.arange(lo, hi)
    left_a = cum_a[idx - 1]
    left_n = cum_n[idx - 1]
    right_a = total_a - left_a
    right_n = m - left_n

    stat = _chi2_2x2(left_a, left_n - left_a, right_a, right_n - right_a)
    best = int(np.argmax(stat))
    best_stat = float(stat[best])
    if best_stat <= 0:
        return []
    split = int(idx[best])
    p = float(min(1.0, chi2.sf(best_stat, 1) * len(idx)))
    if p >= 1.0:
        return []

    # the half enriched for parent B is the donated block
    left_frac = left_a[best] / max(left_n[best], 1)
    right_frac = right_a[best] / max(right_n[best], 1)
    if left_frac < right_frac:
        start, end, major, minor = positions[0], positions[split - 1], b, a
    else:
        start, end, major, minor = positions[split], positions[-1], a, b

    return [
        Event(
            method="MaxChi",
            query=alignment.names[q],
            parent_major=alignment.names[major],
            parent_minor=alignment.names[minor],
            start=int(start) + 1,
            end=int(end) + 1,
            p_value=p,
            statistic=best_stat,
            n_informative=m,
            extra={"breakpoint": int(positions[split]) + 1},
        )
    ]


def _events_from_window(
    alignment, q, a, b, positions, signs, site_window: int
) -> list[Event]:
    """Chimaera's window is counted in INFORMATIVE SITES, not nucleotides."""
    window = site_window
    m = positions.size
    if m < 2 * window:
        return []
    favour_a = (signs > 0).astype(np.int64)
    cum = np.concatenate([[0], np.cumsum(favour_a)])
    total_a = int(cum[-1])

    starts = np.arange(0, m - window + 1)
    in_a = cum[starts + window] - cum[starts]
    in_n = window
    out_a = total_a - in_a
    out_n = m - window

    stat = _chi2_2x2(
        in_a, np.full_like(in_a, in_n) - in_a, out_a, np.full_like(out_a, out_n) - out_a
    )
    best = int(np.argmax(stat))
    best_stat = float(stat[best])
    if best_stat <= 0:
        return []
    p = float(min(1.0, chi2.sf(best_stat, 1) * len(starts)))
    if p >= 1.0:
        return []

    s = int(starts[best])
    in_frac = in_a[best] / in_n
    out_frac = out_a[best] / max(out_n, 1)
    major, minor = (b, a) if in_frac < out_frac else (a, b)
    return [
        Event(
            method="Chimaera",
            query=alignment.names[q],
            parent_major=alignment.names[major],
            parent_minor=alignment.names[minor],
            start=int(positions[s]) + 1,
            end=int(positions[s + window - 1]) + 1,
            p_value=p,
            statistic=best_stat,
            n_informative=m,
        )
    ]


def _run(
    alignment: Alignment,
    kind: str,
    col_mask,
    max_parents: int,
    min_informative: int,
    site_window: int,
    identity,
    pool=None,
    progress=None,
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
        if positions.size < min_informative:
            continue
        n_tests += 1
        if kind == "maxchi":
            events += _events_from_split(
                alignment, q, a, b, positions, signs, min_half=max(3, min_informative // 2)
            )
        else:
            events += _events_from_window(
                alignment, q, a, b, positions, signs, site_window
            )
    return MethodResult("MaxChi" if kind == "maxchi" else "Chimaera", events, n_tests)


def scan_maxchi(
    alignment: Alignment,
    col_mask=None,
    max_parents: int = 20,
    min_informative: int = 8,
    identity=None,
    pool=None,
    progress=None,
    **_,
) -> MethodResult:
    return _run(
        alignment,
        "maxchi",
        col_mask,
        max_parents,
        min_informative,
        0,
        identity,
        pool,
        progress,
    )


def scan_chimaera(
    alignment: Alignment,
    col_mask=None,
    max_parents: int = 20,
    min_informative: int = 8,
    site_window: int = 10,
    identity=None,
    pool=None,
    progress=None,
    **_,
) -> MethodResult:
    """Chimaera scan.

    `site_window` is a count of informative sites, which is why it is not
    called `window`: the pipeline passes a nucleotide `window` to every
    method, and when this parameter shared that name it silently received 200
    informative sites instead of 10, so no triplet ever had enough and the
    method returned nothing at all on every run.
    """
    return _run(
        alignment,
        "chimaera",
        col_mask,
        max_parents,
        min_informative,
        site_window,
        identity,
        pool,
        progress,
    )
