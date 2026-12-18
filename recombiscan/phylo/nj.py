"""Neighbour joining with bootstrap support — the backend that always works.

This is the fallback when no external tree program is installed, and the
method used for the null distribution, where hundreds of trees are built and
only their topology matters.
"""
from __future__ import annotations

import numpy as np

from . import newick
from .distances import distance_matrix
from .newick import Node


def neighbour_join(names: list[str], dist: np.ndarray) -> Node:
    n = len(names)
    if n < 3:
        kids = [Node(name=x, length=float(dist[0, 1]) / 2 if n == 2 else 0.0) for x in names]
        root = Node(children=kids)
        for k in kids:
            k.parent = root
        return root

    nodes: list[Node | None] = [Node(name=x) for x in names]
    d = dist.astype(float).copy()
    active = list(range(n))

    while len(active) > 3:
        m = len(active)
        sub = d[np.ix_(active, active)]
        r = sub.sum(axis=1)
        q = (m - 2) * sub - r[:, None] - r[None, :]
        np.fill_diagonal(q, np.inf)
        flat = int(np.argmin(q))
        ai, bi = divmod(flat, m)
        i, j = active[ai], active[bi]

        delta = (r[ai] - r[bi]) / (m - 2)
        li = max(0.5 * (sub[ai, bi] + delta), 0.0)
        lj = max(0.5 * (sub[ai, bi] - delta), 0.0)

        left, right = nodes[i], nodes[j]
        left.length, right.length = li, lj
        parent = Node(children=[left, right])
        left.parent = right.parent = parent

        # new row/column for the joined pair
        new_d = 0.5 * (d[i, active] + d[j, active] - d[i, j])
        d = np.pad(d, ((0, 1), (0, 1)), constant_values=0.0)
        k = d.shape[0] - 1
        for idx, a in enumerate(active):
            d[k, a] = d[a, k] = new_d[idx]
        d[k, k] = 0.0
        nodes.append(parent)
        active = [a for a in active if a not in (i, j)] + [k]

    # last three nodes join at a trifurcating root
    i, j, k = active
    dij, dik, djk = d[i, j], d[i, k], d[j, k]
    li = max(0.5 * (dij + dik - djk), 0.0)
    lj = max(0.5 * (dij + djk - dik), 0.0)
    lk = max(0.5 * (dik + djk - dij), 0.0)
    kids = [nodes[i], nodes[j], nodes[k]]
    for node, length in zip(kids, (li, lj, lk)):
        node.length = length
    root = Node(children=kids)
    for c in kids:
        c.parent = root
    return root


def build(
    names: list[str],
    matrix: np.ndarray,
    model: str = "k2p",
    mask: np.ndarray | None = None,
) -> Node:
    return neighbour_join(names, distance_matrix(matrix, model=model, mask=mask))


def bootstrap_support(
    names: list[str],
    matrix: np.ndarray,
    replicates: int = 200,
    model: str = "k2p",
    mask: np.ndarray | None = None,
    seed: int = 0,
) -> Node:
    """NJ tree whose internal labels are bootstrap percentages."""
    base = build(names, matrix, model=model, mask=mask)
    cols = np.flatnonzero(mask) if mask is not None else np.arange(matrix.shape[1])
    if cols.size == 0:
        return base

    rng = np.random.default_rng(seed)
    counts: dict[frozenset, int] = {}
    for _ in range(replicates):
        pick = rng.integers(0, cols.size, size=cols.size)
        resampled = matrix[:, cols[pick]]
        tree = build(names, resampled, model=model)
        for sp in newick.splits(tree):
            counts[sp] = counts.get(sp, 0) + 1

    # label each internal node with the frequency of its own split
    all_tips = frozenset(newick.tips(base))
    reference = min(all_tips)
    sets: dict[int, frozenset] = {}

    def rec(n: Node) -> frozenset:
        s = frozenset([n.name]) if n.is_tip else frozenset().union(
            *(rec(c) for c in n.children)
        )
        sets[id(n)] = s
        return s

    rec(base)
    for node in base.walk():
        if node.is_tip or node is base:
            continue
        side = sets[id(node)]
        if len(side) < 2 or len(all_tips - side) < 2:
            continue
        canon = all_tips - side if reference in side else side
        pct = 100.0 * counts.get(canon, 0) / replicates
        node.label = f"{pct:.0f}"
    return base
