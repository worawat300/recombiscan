"""Turning per-method hits into reported events.

No single method is trustworthy on its own: each is sensitive to a
different artefact. An event is reported only when enough independent
methods place the same donated block in the same sequence, and its
boundaries are taken as the consensus across those methods.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from ..methods.base import Event


@dataclass
class ConsensusEvent:
    query: str
    parent_major: str
    parent_minor: str
    start: int
    end: int
    start_ci: tuple[int, int]
    end_ci: tuple[int, int]
    best_p: float
    methods: dict[str, float] = field(default_factory=dict)
    supporting: list[Event] = field(default_factory=list)
    alt_major: list[str] = field(default_factory=list)
    alt_minor: list[str] = field(default_factory=list)
    # Other sequences that were reported as the recombinant of this same
    # partition before a filter settled on this one. Which member of a clade
    # is "the" recombinant is not something a scan can decide, so the ones
    # not chosen are kept here rather than deleted: a user looking for their
    # own isolate has to be able to find it.
    alt_queries: list[str] = field(default_factory=list)

    @property
    def best_statistic(self) -> float:
        return max((e.statistic for e in self.supporting), default=0.0)

    @property
    def n_methods(self) -> int:
        return len(self.methods)

    @property
    def length(self) -> int:
        return self.end - self.start + 1

    def as_row(self) -> dict:
        return {
            "query": self.query,
            "parent_major": self.parent_major,
            "parent_minor": self.parent_minor,
            "start": self.start,
            "end": self.end,
            "length": self.length,
            "start_ci": f"{self.start_ci[0]}-{self.start_ci[1]}",
            "end_ci": f"{self.end_ci[0]}-{self.end_ci[1]}",
            "best_p": self.best_p,
            "n_methods": self.n_methods,
            "methods": ";".join(f"{m}={p:.3g}" for m, p in sorted(self.methods.items())),
            "alt_major_parents": len(self.alt_major),
            "alt_minor_parents": len(self.alt_minor),
            "alt_major_examples": ";".join(self.alt_major[:3]),
            "alt_minor_examples": ";".join(self.alt_minor[:3]),
            "alt_recombinants": len(self.alt_queries),
            "alt_recombinant_examples": ";".join(self.alt_queries[:3]),
        }


def absorb(winner: "ConsensusEvent", loser: "ConsensusEvent") -> None:
    """Fold a set-aside event into the one being kept.

    Everything the loser contributed is carried over: its methods, its
    supporting hits, and -- when it named a different sequence as the
    recombinant -- that name. Its parents are deliberately not merged: the
    loser may have held the same sequences in different roles, and
    `collapse_by_region` is where interchangeable parents of one orientation
    are gathered. Before this, a filter that chose between two
    descriptions of one partition deleted the other outright, and a sequence
    could disappear from the results entirely while the event it takes part
    in was still reported under a different name.
    """
    for method, p_value in loser.methods.items():
        winner.methods[method] = min(winner.methods.get(method, 1.0), p_value)
    winner.supporting.extend(loser.supporting)
    for name in (loser.query, *loser.alt_queries):
        if name != winner.query and name not in winner.alt_queries:
            winner.alt_queries.append(name)


def _overlap(a: Event, b: Event) -> float:
    inter = max(0, min(a.end, b.end) - max(a.start, b.start) + 1)
    union = max(a.end, b.end) - min(a.start, b.start) + 1
    return inter / union if union else 0.0


def cluster(
    events: list[Event],
    min_methods: int = 3,
    min_overlap: float = 0.3,
    alpha: float = 0.05,
) -> tuple[list[ConsensusEvent], list[Event]]:
    """Group hits by (query, parents) and overlapping span.

    Returns (reported events, leftover single-method candidates).
    """
    events = [e for e in events if e.p_value <= alpha]
    groups: dict[tuple[str, str, str], list[Event]] = {}
    for e in events:
        groups.setdefault(e.key(), []).append(e)

    reported: list[ConsensusEvent] = []
    leftovers: list[Event] = []

    for key, hits in groups.items():
        hits.sort(key=lambda e: (e.start, e.end))
        clusters: list[list[Event]] = []
        for e in hits:
            placed = False
            for cl in clusters:
                if any(_overlap(e, other) >= min_overlap for other in cl):
                    cl.append(e)
                    placed = True
                    break
            if not placed:
                clusters.append([e])

        for cl in clusters:
            by_method: dict[str, Event] = {}
            for e in cl:
                cur = by_method.get(e.method)
                if cur is None or e.p_value < cur.p_value:
                    by_method[e.method] = e
            if len(by_method) < min_methods:
                leftovers.extend(cl)
                continue
            starts = np.array([e.start for e in by_method.values()])
            ends = np.array([e.end for e in by_method.values()])
            best = min(by_method.values(), key=lambda e: e.p_value)
            reported.append(
                ConsensusEvent(
                    query=key[0],
                    parent_major=key[1],
                    parent_minor=key[2],
                    start=int(round(float(np.median(starts)))),
                    end=int(round(float(np.median(ends)))),
                    start_ci=(int(starts.min()), int(starts.max())),
                    end_ci=(int(ends.min()), int(ends.max())),
                    best_p=float(best.p_value),
                    methods={m: float(e.p_value) for m, e in by_method.items()},
                    supporting=list(by_method.values()),
                )
            )

    reported.sort(key=lambda c: (c.best_p, -c.n_methods))
    return reported, leftovers


def collapse_by_region(
    reported: list[ConsensusEvent], min_overlap: float = 0.5
) -> list[ConsensusEvent]:
    """One reported event per recombinant region, not per parent pair.

    Within a clade any member can stand in as the donor, so the same event
    comes back once for every pair of near-identical candidates. The pair with
    the strongest support is kept as the representative and the interchangeable
    alternatives are counted beside it: which individual sequence donated the
    region is not something a scan can decide.
    """
    by_query: dict[str, list[ConsensusEvent]] = {}
    for ev in reported:
        by_query.setdefault(ev.query, []).append(ev)

    out: list[ConsensusEvent] = []
    for query, evs in by_query.items():
        evs.sort(key=lambda e: (-e.n_methods, e.best_p, -e.best_statistic))
        groups: list[list[ConsensusEvent]] = []
        for ev in evs:
            placed = False
            for g in groups:
                rep = g[0]
                inter = max(0, min(ev.end, rep.end) - max(ev.start, rep.start) + 1)
                union = max(ev.end, rep.end) - min(ev.start, rep.start) + 1
                if union and inter / union >= min_overlap:
                    g.append(ev)
                    placed = True
                    break
            if not placed:
                groups.append([ev])
        for g in groups:
            rep = g[0]
            for other in g[1:]:
                if other.parent_major not in (rep.parent_major, *rep.alt_major):
                    rep.alt_major.append(other.parent_major)
                if other.parent_minor not in (rep.parent_minor, *rep.alt_minor):
                    rep.alt_minor.append(other.parent_minor)
                for m, pv in other.methods.items():
                    rep.methods[m] = min(rep.methods.get(m, 1.0), pv)
                rep.supporting.extend(other.supporting)
            out.append(rep)
    out.sort(key=lambda c: (c.best_p, -c.n_methods))
    return out


def _major_set(ev: ConsensusEvent) -> set[str]:
    return {ev.parent_major, *ev.alt_major}


def _minor_set(ev: ConsensusEvent) -> set[str]:
    return {ev.parent_minor, *ev.alt_minor}


def drop_complementary(
    reported: list[ConsensusEvent], max_overlap: float = 0.3
) -> list[ConsensusEvent]:
    """Remove the mirror image of an event seen from the other side.

    One crossover can be described either as "this block came from B" or as
    "the rest came from A". Both appear in the results, with the parents
    swapped and the regions complementary. By convention the minor parent is
    the one that donated the smaller part, so the shorter region is kept.
    """
    by_query: dict[str, list[ConsensusEvent]] = {}
    for ev in reported:
        by_query.setdefault(ev.query, []).append(ev)

    drop: set[int] = set()
    for evs in by_query.values():
        for i, a in enumerate(evs):
            for b in evs[i + 1 :]:
                if id(a) in drop or id(b) in drop:
                    continue
                inter = max(0, min(a.end, b.end) - max(a.start, b.start) + 1)
                union = max(a.end, b.end) - min(a.start, b.start) + 1
                if not union or inter / union > max_overlap:
                    continue
                swapped = bool(
                    _major_set(a) & _minor_set(b) and _minor_set(a) & _major_set(b)
                )
                if not swapped:
                    continue
                loser, winner = (a, b) if a.length > b.length else (b, a)
                absorb(winner, loser)
                drop.add(id(loser))
    return [ev for ev in reported if id(ev) not in drop]


def drop_recombinant_as_parent(
    reported: list[ConsensusEvent], min_overlap: float = 0.5
) -> list[ConsensusEvent]:
    """Drop events that are echoes of another reported event.

    Once a sequence has acquired a block from another lineage, it looks like a
    donor of that same block to every member of the lineage it borrowed from.
    Those echoes name the recombinant itself as a parent and cover the same
    region.

    Four things this must get right, all learned from getting them wrong:

    - Only the *primary* parents count. The alternative-parent lists hold
      interchangeable members of the same clade, and letting them count made a
      one-way relationship look mutual, which then dropped the real event and
      kept its echo.

    - When only one of the pair names the other, that settles it: the one
      doing the naming is the echo. No tie-break is consulted, because none
      is needed and every tie-break here has been wrong at least once.

    - p-values never decide. On a clear event every method saturates at the
      floating-point floor, so the echo can carry the lower number -- the
      ordering of 5.9e-54 against 5.9e-52 says nothing about which is real.

    - When the pair names each other, which happens whenever the echo's query
      is one of the real event's parents, the weight of evidence decides and
      the structural count comes last. Counting how many of an event's
      parents are themselves reported recombinants used to come first, but
      the event's *other* echoes are still in the list at that moment and
      they name those parents: on the simulated data the true event scored 2
      against the echo's 1 and was deleted, outvoted by the artefacts it had
      produced. How many methods found an event is something no other event
      can inflate.
    """
    queries = {ev.query for ev in reported}

    def primary_parents(ev: ConsensusEvent) -> set[str]:
        return {ev.parent_major, ev.parent_minor}

    def recombinant_parents(ev: ConsensusEvent) -> int:
        return len(primary_parents(ev) & queries)

    def overlaps(a: ConsensusEvent, b: ConsensusEvent) -> bool:
        inter = max(0, min(a.end, b.end) - max(a.start, b.start) + 1)
        union = max(a.end, b.end) - min(a.start, b.start) + 1
        return bool(union) and inter / union >= min_overlap

    def weaker(a: ConsensusEvent, b: ConsensusEvent) -> ConsensusEvent:
        """Of a mutually naming pair, the one that reads as derived."""
        key_a = (-a.n_methods, -len(a.supporting), recombinant_parents(a))
        key_b = (-b.n_methods, -len(b.supporting), recombinant_parents(b))
        return a if key_a > key_b else b

    drop: set[int] = set()
    for i, a in enumerate(reported):
        for b in reported[i + 1 :]:
            if id(a) in drop or id(b) in drop:
                continue
            if not overlaps(a, b):
                continue
            b_from_a = a.query in primary_parents(b)
            a_from_b = b.query in primary_parents(a)
            if not (b_from_a or a_from_b):
                continue
            if b_from_a and not a_from_b:
                loser = b
            elif a_from_b and not b_from_a:
                loser = a
            else:
                loser = weaker(a, b)
            winner = a if loser is b else b
            absorb(winner, loser)
            drop.add(id(loser))

    return [ev for ev in reported if id(ev) not in drop]


def drop_redundant(
    reported: list[ConsensusEvent], min_overlap: float = 0.5
) -> list[ConsensusEvent]:
    """Keep one orientation when a trio is reported with the roles exchanged.

    Which of three closely related sequences is the recombinant and which are
    the parents cannot be settled by a scan alone. Two things this has to get
    right:

    - The region has to match. Keying on the trio alone merged two genuinely
      different events among the same three sequences -- a sequence with two
      donated blocks has both described by the same trio -- and the second
      block vanished from the results.

    - p-values never decide, here as in `drop_recombinant_as_parent`. This
      used to keep whichever orientation came first in a list sorted by
      p-value, which is the same thing as letting the p-value choose, while
      the docstring claimed the better-supported one was kept. On a clear
      event every method saturates at the floating-point floor, so that
      ordering carries no information about which way round the event runs.

    The orientation not kept is recorded on the survivor rather than deleted,
    so a sequence reported as the recombinant by one orientation can still be
    found when another orientation is the one shown.
    """

    def overlaps(a: ConsensusEvent, b: ConsensusEvent) -> bool:
        inter = max(0, min(a.end, b.end) - max(a.start, b.start) + 1)
        union = max(a.end, b.end) - min(a.start, b.start) + 1
        return bool(union) and inter / union >= min_overlap

    def evidence(ev: ConsensusEvent) -> tuple[int, int]:
        return (ev.n_methods, len(ev.supporting))

    kept: list[ConsensusEvent] = []
    groups: dict[frozenset, list[ConsensusEvent]] = {}
    for ev in reported:
        trio = frozenset({ev.query, ev.parent_major, ev.parent_minor})
        winner = None
        for other in groups.get(trio, []):
            if overlaps(ev, other):
                winner = other
                break
        if winner is None:
            groups.setdefault(trio, []).append(ev)
            kept.append(ev)
            continue
        if evidence(ev) > evidence(winner):
            # the better-supported orientation takes the place of the other
            absorb(ev, winner)
            kept[kept.index(winner)] = ev
            groups[trio][groups[trio].index(winner)] = ev
        else:
            absorb(winner, ev)
    return kept
