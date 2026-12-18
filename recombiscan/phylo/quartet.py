"""Quartet site-pattern support.

For the four sequences (query, major parent, minor parent, outgroup) each
site that carries two matching pairs votes for one of the three possible
unrooted quartet topologies. Counting those votes inside and outside the
candidate region is the cheapest honest check there is: it needs no tree, so
it still says something when the region is too short for one to be stable.

This is parsimony-style pattern counting, not likelihood mapping — it
reports the proportion of informative sites supporting each topology, and
nothing is modelled about rate or state frequencies.
"""
from __future__ import annotations

import numpy as np

from ..seqio.fasta import GAP, Alignment


def support(
    alignment: Alignment,
    query: str,
    major: str,
    minor: str,
    outgroup: str,
    columns: np.ndarray | None = None,
) -> dict:
    idx = {n: i for i, n in enumerate(alignment.names)}
    missing = [n for n in (query, major, minor, outgroup) if n not in idx]
    if missing:
        return {"n_informative": 0, "note": f"missing taxa: {missing}"}

    rows = alignment.matrix[[idx[query], idx[major], idx[minor], idx[outgroup]], :]
    if columns is not None:
        rows = rows[:, columns]
    q, a, b, o = rows
    ok = np.all(rows < GAP, axis=0)

    # xxyy patterns: two pairs match each other and differ between pairs
    qa_bo = ok & (q == a) & (b == o) & (q != b)
    qb_ao = ok & (q == b) & (a == o) & (q != a)
    qo_ab = ok & (q == o) & (a == b) & (q != a)

    n_qa, n_qb, n_qo = int(qa_bo.sum()), int(qb_ao.sum()), int(qo_ab.sum())
    total = n_qa + n_qb + n_qo
    if total == 0:
        return {
            "n_informative": 0,
            "note": "no quartet-informative site in this region",
        }
    fractions = {
        "query_with_major": round(n_qa / total, 4),
        "query_with_minor": round(n_qb / total, 4),
        "query_with_outgroup": round(n_qo / total, 4),
    }
    best = max(fractions, key=fractions.get)
    return {
        "n_informative": total,
        "counts": {"query_with_major": n_qa, "query_with_minor": n_qb,
                   "query_with_outgroup": n_qo},
        **fractions,
        "best": best,
        "best_fraction": fractions[best],
    }
