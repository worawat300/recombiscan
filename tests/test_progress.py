"""Progress reporting.

Bootscan ran for ten minutes on a real enterovirus dataset without printing
a single line, so there was no way to tell a slow run from a stuck one short
of watching the clock. Every method now reports how far along it is.
"""
from __future__ import annotations

import numpy as np
import pytest

from recombiscan.methods import bootscan, maxchi, rdp, siscan
from recombiscan.methods.base import (
    count_triplets,
    pairwise_identity,
    triplets,
    windowed_candidate_parents,
)
from recombiscan.pipeline import _fmt_secs, _ticker
from recombiscan.seqio.fasta import Alignment


@pytest.fixture(scope="module")
def alignment() -> Alignment:
    rng = np.random.default_rng(3)
    letters = np.array(list("ACGT"))
    base = rng.choice(letters, 400)
    records = []
    for i in range(6):
        seq = base.copy()
        spots = rng.choice(400, 40, replace=False)
        seq[spots] = rng.choice(letters, 40)
        if i == 5:  # one sequence that swapped a block with another
            seq[120:260] = records[1][1][120:260]
            records.append((f"s{i}", "".join(seq)))
            continue
        records.append((f"s{i}", "".join(seq)))
    return Alignment.from_records([(n, s) for n, s in records])


@pytest.fixture(scope="module")
def pool(alignment):
    return windowed_candidate_parents(
        alignment, max_parents=5, identity=pairwise_identity(alignment, None)
    )


def test_count_triplets_matches_what_is_yielded(alignment, pool):
    assert count_triplets(alignment.n, pool) == sum(
        1 for _ in triplets(alignment.n, pool)
    )


@pytest.mark.parametrize(
    "scan",
    [rdp.scan, maxchi.scan_maxchi, maxchi.scan_chimaera, siscan.scan],
    ids=["rdp", "maxchi", "chimaera", "siscan"],
)
def test_every_fast_method_reports_its_way_through(scan, alignment, pool):
    seen: list[tuple[int, int]] = []
    scan(alignment, max_parents=5, pool=pool, progress=lambda d, t: seen.append((d, t)))

    total = count_triplets(alignment.n, pool)
    assert seen, "the method never reported anything"
    assert [d for d, _ in seen] == list(range(1, total + 1))
    assert {t for _, t in seen} == {total}


def test_bootscan_reports_its_way_through(alignment):
    work = [("s5", "s1", "s2"), ("s5", "s2", "s3"), ("s4", "s0", "s1")]
    seen: list[tuple[int, int]] = []
    bootscan.scan(
        alignment,
        restrict_to=work,
        replicates=20,
        progress=lambda d, t: seen.append((d, t)),
    )
    assert [d for d, _ in seen] == [1, 2, 3]
    assert {t for _, t in seen} == {len(work)}


def test_a_method_still_runs_when_nobody_is_watching(alignment, pool):
    """progress is optional: the results must not depend on it."""
    with_cb = rdp.scan(alignment, max_parents=5, pool=pool, progress=lambda d, t: None)
    without = rdp.scan(alignment, max_parents=5, pool=pool)
    assert with_cb.n_tests == without.n_tests
    assert len(with_cb.events) == len(without.events)
    assert [e.as_row() for e in with_cb.events] == [
        e.as_row() for e in without.events
    ]


# ------------------------------------------------------------- the ticker


def test_the_ticker_says_nothing_about_a_quick_method():
    said: list[tuple] = []
    tick = _ticker(lambda *a: said.append(a), "scan", "RDP", quiet=10.0)
    for done in range(1, 500):
        tick(done, 500)
    assert said == []


def test_the_ticker_reports_once_the_wait_gets_long(monkeypatch):
    said: list[tuple] = []
    now = [1000.0]
    monkeypatch.setattr("recombiscan.pipeline.time.time", lambda: now[0])
    tick = _ticker(lambda *a: said.append(a), "bootscan", "Bootscan",
                   quiet=10.0, every=15.0)

    tick(1, 100)             # straight away: nothing
    now[0] += 9
    tick(10, 100)            # still inside the quiet period
    assert said == []

    now[0] += 2              # 11 s in
    tick(20, 100)
    now[0] += 5              # too soon after the last one
    tick(30, 100)
    now[0] += 20
    tick(50, 100)

    assert len(said) == 2
    key, phase, detail = said[0]
    assert (key, phase) == ("bootscan", "running")
    assert "Bootscan 20% (20/100)" in detail
    assert "left" in detail


def test_the_ticker_survives_a_method_with_nothing_to_do(monkeypatch):
    said: list[tuple] = []
    now = [0.0]
    monkeypatch.setattr("recombiscan.pipeline.time.time", lambda: now[0])
    tick = _ticker(lambda *a: said.append(a), "scan", "RDP", quiet=1.0)
    now[0] = 50.0
    tick(0, 0)
    assert "0%" in said[0][2]


@pytest.mark.parametrize(
    "seconds,text",
    [(0, "0s"), (9.4, "9s"), (59.6, "1m 00s"), (75, "1m 15s"), (3700, "1h 01m"), (3720, "1h 02m")],
)
def test_durations_read_as_durations(seconds, text):
    assert _fmt_secs(seconds) == text
