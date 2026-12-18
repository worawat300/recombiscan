"""Shared types and site-pattern helpers used by every detection method."""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from ..seqio.fasta import GAP, Alignment


@dataclass
class Event:
    """One candidate recombination event, in 1-based inclusive alignment coordinates."""

    method: str
    query: str
    parent_major: str
    parent_minor: str
    start: int
    end: int
    p_value: float
    statistic: float
    n_informative: int = 0
    extra: dict = field(default_factory=dict)

    @property
    def length(self) -> int:
        return self.end - self.start + 1

    def key(self) -> tuple[str, str, str]:
        """Identity of the event, ignoring the method that found it."""
        return (self.query, self.parent_major, self.parent_minor)

    def as_row(self) -> dict:
        return {
            "method": self.method,
            "query": self.query,
            "parent_major": self.parent_major,
            "parent_minor": self.parent_minor,
            "start": self.start,
            "end": self.end,
            "length": self.length,
            "p_value": self.p_value,
            "statistic": round(float(self.statistic), 4),
            "n_informative": self.n_informative,
        }


@dataclass
class MethodResult:
    method: str
    events: list[Event]
    n_tests: int
    notes: list[str] = field(default_factory=list)


def informative_pattern(
    matrix: np.ndarray, q: int, a: int, b: int, col_mask: np.ndarray | None = None
) -> tuple[np.ndarray, np.ndarray]:
    """Phylogenetically informative sites for the triplet (q | a, b).

    Returns (positions, signs) where sign +1 means the query matches parent *a*
    exclusively and -1 means it matches parent *b* exclusively. Sites where the
    query matches both or neither carry no information about which parent
    donated that stretch, so they are dropped.
    """
    rows = matrix[[q, a, b], :]
    resolved = np.all(rows < GAP, axis=0)
    if col_mask is not None:
        resolved &= col_mask
    qa = rows[0] == rows[1]
    qb = rows[0] == rows[2]
    favour_a = resolved & qa & ~qb
    favour_b = resolved & qb & ~qa
    positions = np.flatnonzero(favour_a | favour_b)
    signs = np.where(favour_a[positions], 1, -1).astype(np.int8)
    return positions, signs


def max_segment(signs: np.ndarray) -> tuple[int, int, int]:
    """Maximal-sum contiguous run of -1/+1 steps (Kadane), on the -1 side.

    The returned (i, j, score) is the index span, inclusive, where the query
    most strongly favours parent *b*, with score = number of sites favouring
    b minus number favouring a inside the span.
    """
    x = -signs.astype(np.int32)  # +1 now means "favours b"
    best = cur = 0
    best_i = best_j = cur_i = 0
    for k, v in enumerate(x):
        if cur <= 0:
            cur = int(v)
            cur_i = k
        else:
            cur += int(v)
        if cur > best:
            best, best_i, best_j = cur, cur_i, k
    return best_i, best_j, best


def pairwise_identity(alignment: Alignment, col_mask: np.ndarray | None = None) -> np.ndarray:
    """Matrix of pairwise identity over resolved, shared columns."""
    mat = alignment.matrix
    resolved = mat < GAP
    if col_mask is not None:
        resolved = resolved & col_mask
    n = alignment.n
    out = np.ones((n, n), dtype=float)
    for i in range(n):
        shared = resolved[i] & resolved
        same = (mat[i] == mat) & shared
        denom = np.maximum(shared.sum(axis=1), 1)
        out[i] = same.sum(axis=1) / denom
    np.fill_diagonal(out, 1.0)
    return out


def candidate_parents(identity: np.ndarray, k: int) -> list[np.ndarray]:
    """For each sequence, the k most similar others.

    Kept for whole-sequence work. It is the WRONG pool for a recombination
    scan on its own: a donor that contributed one short region is distant
    overall, so it never enters the nearest-neighbour list. Use
    windowed_candidate_parents for scanning.
    """
    n = identity.shape[0]
    k = min(k, n - 1)
    out = []
    for i in range(n):
        order = np.argsort(-identity[i])
        order = order[order != i][:k]
        out.append(order)
    return out


def windowed_candidate_parents(
    alignment: Alignment,
    window: int = 300,
    step: int = 100,
    per_window: int = 3,
    max_parents: int = 20,
    col_mask: np.ndarray | None = None,
    identity: np.ndarray | None = None,
) -> list[np.ndarray]:
    """Plausible parents per query, chosen from the best match in each window.

    A minor parent is by definition the closest relative over part of the
    sequence only, so it is found by asking which sequence matches best in
    each window and keeping whatever shows up — not by overall similarity.
    """
    mat = alignment.matrix
    n, L = mat.shape
    resolved = mat < GAP
    if col_mask is not None:
        resolved = resolved & col_mask
    starts = np.arange(0, max(L - window + 1, 1), max(step, 1))
    ends = np.minimum(starts + window, L)

    out: list[np.ndarray] = []
    for i in range(n):
        shared = resolved[i] & resolved
        same = (mat[i] == mat) & shared
        cs_shared = np.concatenate(
            [np.zeros((n, 1), dtype=np.int64), np.cumsum(shared, axis=1)], axis=1
        )
        cs_same = np.concatenate(
            [np.zeros((n, 1), dtype=np.int64), np.cumsum(same, axis=1)], axis=1
        )
        denom = cs_shared[:, ends] - cs_shared[:, starts]
        num = cs_same[:, ends] - cs_same[:, starts]
        with np.errstate(invalid="ignore", divide="ignore"):
            win_id = np.where(denom > 0, num / np.maximum(denom, 1), np.nan)
        win_id[i, :] = -np.inf
        win_id = np.nan_to_num(win_id, nan=-np.inf)

        votes = np.zeros(n)
        top = np.argsort(-win_id, axis=0)[:per_window, :]
        for rank in range(top.shape[0]):
            weight = per_window - rank
            np.add.at(votes, top[rank], weight)
        if identity is not None:
            # a small tie-break toward overall similarity, never a filter
            votes = votes + identity[i] * 0.5
        votes[i] = -np.inf
        order = np.argsort(-votes)
        order = order[order != i][: min(max_parents, n - 1)]
        out.append(order)
    return out


def count_triplets(n: int, pool: list[np.ndarray]) -> int:
    """How many triplets `triplets` is going to yield.

    Known up front, so a long scan can report how far along it is instead of
    running in silence.
    """
    return sum(len(pool[q]) * (len(pool[q]) - 1) // 2 for q in range(n))


def triplets(n: int, pool: list[np.ndarray]):
    """Yield (query, parent_a, parent_b) index triplets to test."""
    for q in range(n):
        cand = pool[q]
        m = len(cand)
        for ia in range(m):
            for ib in range(ia + 1, m):
                yield q, int(cand[ia]), int(cand[ib])
