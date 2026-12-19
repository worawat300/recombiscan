"""End-to-end and unit tests. Run: PYTHONPATH=. python3 -m pytest -q"""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from recombiscan.methods.base import informative_pattern, max_segment
from recombiscan.pipeline import Params, run
from recombiscan.seqio.fasta import Alignment, encode
from recombiscan.seqio.qc import run_qc
from recombiscan.stats import correction

ROOT = Path(__file__).resolve().parents[1]
SIM = ROOT / "examples" / "simulate.py"


def _simulate(tmp_path: Path, *extra: str) -> Path:
    out = tmp_path / "sim"
    subprocess.run(
        [sys.executable, str(SIM), "-o", str(out), *extra],
        check=True,
        capture_output=True,
    )
    return out


# ---------------------------------------------------------------- unit tests


def test_alignment_rejects_unequal_lengths():
    with pytest.raises(ValueError, match="not aligned"):
        Alignment.from_records([("a", "ACGT"), ("b", "ACG")])


def test_encode_roundtrip():
    assert list(encode("ACGT-N")) == [0, 1, 2, 3, 4, 5]


def test_informative_pattern_picks_exclusive_matches():
    #            site: 0    1    2    3
    recs = [
        ("q", "ACGT"),
        ("a", "ACTT"),  # matches q at 0,1,3 ; differs at 2
        ("b", "AGGT"),  # matches q at 0,2,3 ; differs at 1
    ]
    aln = Alignment.from_records(recs)
    pos, signs = informative_pattern(aln.matrix, 0, 1, 2)
    assert list(pos) == [1, 2]
    assert list(signs) == [1, -1]  # site1 favours a, site2 favours b


def test_max_segment_finds_the_minor_parent_run():
    signs = np.array([1, 1, 1, -1, -1, -1, -1, 1, 1], dtype=np.int8)
    i, j, score = max_segment(signs)
    assert (i, j, score) == (3, 6, 4)


def test_qc_drops_ambiguous_and_duplicates():
    recs = [
        ("clean1", "ACGTACGTAC"),
        ("clean2", "ACGTACGTAG"),
        ("clean3", "ACGTACGTAT"),
        ("clean4", "ACGTACGTCC"),
        ("dupe", "ACGTACGTAC"),
        ("ambig", "NNNNNNNNNN"),
    ]
    res = run_qc(Alignment.from_records(recs))
    assert set(res.excluded_names) == {"dupe", "ambig"}
    assert res.alignment.n == 4


def test_bonferroni_and_holm_are_monotone():
    p = [0.001, 0.01, 0.04]
    assert list(correction.bonferroni(p, 10)) == [0.01, 0.1, 0.4]
    holm = correction.holm(p, 3)
    assert holm[0] <= holm[1] <= holm[2]


# ---------------------------------------------------------- pipeline tests


@pytest.fixture(scope="module")
def positive(tmp_path_factory):
    tmp = tmp_path_factory.mktemp("pos")
    simdir = _simulate(tmp, "--seed", "7")
    result = run(
        simdir / "simulated.fasta",
        tmp / "out",
        Params(max_parents=14, phi_permutations=200, bootscan_replicates=150),
    )
    truth = json.loads((simdir / "truth.json").read_text())
    return result, truth


def test_phi_detects_recombination(positive):
    result, _ = positive
    assert result.phi["p_value"] < 0.05


def test_every_planted_event_is_recovered(positive):
    result, truth = positive
    found = {ev.query for ev in result.reported}
    assert {t["recombinant"] for t in truth} <= found


def test_no_extra_sequences_are_called_recombinant(positive):
    result, truth = positive
    planted = {t["recombinant"] for t in truth}
    assert {ev.query for ev in result.reported} == planted


def test_one_event_per_recombinant(positive):
    result, _ = positive
    queries = [ev.query for ev in result.reported]
    assert len(queries) == len(set(queries))


def test_breakpoints_land_near_the_truth(positive):
    result, truth = positive
    by_query = {ev.query: ev for ev in result.reported}
    for t in truth:
        ev = by_query[t["recombinant"]]
        # the boundary can only be placed at the nearest informative site,
        # so allow a tolerance of a few per cent of the sequence length
        assert abs(ev.start - t["start"]) <= 60, (t, ev.start)
        assert abs(ev.end - t["end"]) <= 60, (t, ev.end)


def test_true_parents_are_among_the_reported_candidates(positive):
    result, truth = positive
    by_query = {ev.query: ev for ev in result.reported}
    for t in truth:
        ev = by_query[t["recombinant"]]
        majors = {ev.parent_major, *ev.alt_major}
        minors = {ev.parent_minor, *ev.alt_minor}
        # the donor lineage must be right; the individual tip is
        # interchangeable within a clade
        assert any(m.startswith("LinA") for m in majors)
        assert all(m.startswith("LinB") for m in minors)
        assert t["minor_parent"] in minors or t["minor_parent"] == ev.parent_minor


def test_clonal_dataset_reports_nothing(tmp_path):
    simdir = _simulate(tmp_path, "--no-recombinants", "--seed", "11")
    result = run(
        simdir / "simulated.fasta",
        tmp_path / "out",
        Params(max_parents=14, phi_permutations=200, bootscan_replicates=150),
    )
    assert result.reported == [], [ev.as_row() for ev in result.reported]


def test_outputs_are_written(positive, tmp_path):
    from recombiscan.report import writer

    result, _ = positive
    writer.write_events_csv(tmp_path / "events.csv", result.reported)
    writer.write_run_json(tmp_path / "run.json", result)
    writer.write_html(tmp_path / "report.html", result)
    writer.write_bed(tmp_path / "events.bed", result.reported)
    assert (tmp_path / "events.csv").read_text().startswith("query,")
    assert "RecombiScan report" in (tmp_path / "report.html").read_text()
    assert json.loads((tmp_path / "run.json").read_text())["events"]


def test_echo_event_naming_a_recombinant_as_parent_is_dropped():
    from recombiscan.stats.consensus import ConsensusEvent, drop_recombinant_as_parent

    real = ConsensusEvent(
        query="REC_1",
        parent_major="LinA_01",
        parent_minor="LinB_01",
        start=300,
        end=700,
        start_ci=(295, 305),
        end_ci=(695, 705),
        best_p=1e-50,
        methods={"RDP": 1e-50, "MaxChi": 1e-20, "SiScan": 1e-18},
    )
    echo = ConsensusEvent(
        query="LinB_02",
        parent_major="LinB_09",
        parent_minor="REC_1",
        start=305,
        end=690,
        start_ci=(300, 310),
        end_ci=(685, 695),
        best_p=1e-30,
        methods={"RDP": 1e-30, "MaxChi": 1e-12, "SiScan": 1e-10},
    )
    kept = drop_recombinant_as_parent([real, echo])
    assert [e.query for e in kept] == ["REC_1"]


def test_complementary_event_is_collapsed_to_the_shorter_region():
    from recombiscan.stats.consensus import ConsensusEvent, drop_complementary

    short = ConsensusEvent(
        query="REC_3",
        parent_major="LinA_18",
        parent_minor="LinB_07",
        start=129,
        end=423,
        start_ci=(120, 135),
        end_ci=(415, 430),
        best_p=1e-54,
        methods={"RDP": 1e-54},
        alt_major=["LinA_15"],
        alt_minor=["LinB_04"],
    )
    long = ConsensusEvent(
        query="REC_3",
        parent_major="LinB_07",
        parent_minor="LinA_15",
        start=457,
        end=1496,
        start_ci=(450, 460),
        end_ci=(1490, 1500),
        best_p=1e-57,
        methods={"Bootscan": 1e-57},
        alt_major=["LinB_04"],
        alt_minor=["LinA_18"],
    )
    kept = drop_complementary([long, short])
    assert len(kept) == 1
    assert kept[0].start == 129 and kept[0].end == 423


def test_any_extra_call_is_rejected_by_the_phylogeny(tmp_path):
    """Defence in depth: if a window method sneaks a call through consensus,
    the phylogenetic step must not confirm it."""
    from recombiscan.pipeline import Params, run

    simdir = _simulate(tmp_path, "--seed", "7")
    truth = json.loads((simdir / "truth.json").read_text())
    planted = {t["recombinant"] for t in truth}
    res = run(
        simdir / "simulated.fasta",
        tmp_path / "out",
        Params(
            max_parents=14, phi_permutations=100, bootscan_replicates=150,
            bootstrap=150, null_replicates=30, confirm_neighbours=3,
        ),
    )
    for ev in res.reported:
        conf = res.confirmations.get(
            f"{ev.query}|{ev.parent_major}|{ev.parent_minor}"
        )
        if ev.query in planted:
            assert conf is None or conf.verdict == "confirmed", (ev.query, conf.reason)
        else:
            assert conf is not None and conf.verdict != "confirmed", (
                f"{ev.query} is not a planted recombinant but was confirmed"
            )


def test_echo_is_dropped_whichever_order_and_p_value():
    """The echo can carry a lower p-value than the real event, because on a
    clear event every method saturates at the floating-point floor."""
    from recombiscan.stats.consensus import ConsensusEvent, drop_recombinant_as_parent

    def make(query, major, minor, start, end, n_methods, p):
        return ConsensusEvent(
            query=query, parent_major=major, parent_minor=minor,
            start=start, end=end, start_ci=(start, start), end_ci=(end, end),
            best_p=p, methods={f"m{i}": p for i in range(n_methods)},
        )

    real = make("REC_1", "LinA_07", "LinB_17", 313, 672, 3, 5.9e-52)
    echo = make("LinB_01", "LinB_12", "REC_1", 336, 672, 3, 5.9e-54)
    for order in ([real, echo], [echo, real]):
        kept = drop_recombinant_as_parent(list(order))
        assert [e.query for e in kept] == ["REC_1"], order


def test_unrelated_events_in_the_same_region_both_survive():
    from recombiscan.stats.consensus import ConsensusEvent, drop_recombinant_as_parent

    def make(query, major, minor):
        return ConsensusEvent(
            query=query, parent_major=major, parent_minor=minor,
            start=300, end=700, start_ci=(300, 300), end_ci=(700, 700),
            best_p=1e-40, methods={"RDP": 1e-40, "MaxChi": 1e-20, "SiScan": 1e-18},
        )

    a = make("REC_1", "LinA_01", "LinB_01")
    b = make("REC_9", "LinA_02", "LinB_02")
    assert len(drop_recombinant_as_parent([a, b])) == 2


def test_chimaera_produces_events_through_the_pipeline(tmp_path):
    """Chimaera's window is a count of informative sites. The pipeline passes
    a nucleotide `window` to every method; when this parameter shared that
    name, Chimaera asked for 200 informative sites per triplet, never found
    them, and silently contributed nothing to any run."""
    from recombiscan.pipeline import Params, run

    simdir = _simulate(tmp_path, "--seed", "7")
    res = run(
        simdir / "simulated.fasta",
        tmp_path / "out",
        Params(max_parents=14, phi_permutations=100, confirm=False, window=200),
    )
    chimaera = res.per_method["Chimaera"]
    assert chimaera.n_tests > 0
    assert len(chimaera.events) > 0, "Chimaera returned nothing — window collision?"


def test_chimaera_ignores_a_nucleotide_window_argument():
    from recombiscan.methods import maxchi
    from recombiscan.seqio.fasta import Alignment
    import numpy as np

    rng = np.random.default_rng(3)
    base = rng.choice(list("ACGT"), 600)

    def mutate(seq, rate):
        out = seq.copy()
        idx = rng.choice(len(seq), int(len(seq) * rate), replace=False)
        for i in idx:
            out[i] = rng.choice([b for b in "ACGT" if b != out[i]])
        return out

    a, b = mutate(base, 0.12), mutate(base, 0.12)
    recs = [(f"A{i}", "".join(mutate(a, 0.01))) for i in range(4)]
    recs += [(f"B{i}", "".join(mutate(b, 0.01))) for i in range(4)]
    child = mutate(a, 0.01)
    child[200:400] = mutate(b, 0.01)[200:400]
    recs.append(("REC", "".join(child)))
    aln = Alignment.from_records(recs)

    # the nucleotide window must not become the informative-site window
    with_nt_window = maxchi.scan_chimaera(aln, window=200, max_parents=8)
    default = maxchi.scan_chimaera(aln, max_parents=8)
    assert len(with_nt_window.events) == len(default.events)
    assert len(default.events) > 0


def test_echo_rule_ignores_alternative_parent_lists():
    """Interchangeable clade members in alt_* made a one-way relationship look
    mutual, which dropped the real event and kept its echo."""
    from recombiscan.stats.consensus import ConsensusEvent, drop_recombinant_as_parent

    real = ConsensusEvent(
        query="REC_1", parent_major="LinA_07", parent_minor="LinB_17",
        start=313, end=672, start_ci=(313, 313), end_ci=(672, 672),
        best_p=5.9e-52, methods={"RDP": 5.9e-52, "Bootscan": 1e-40, "SiScan": 1e-30},
        alt_minor=["LinB_01", "LinB_12"],          # the echo's query, as an alternative
        alt_major=["LinA_01"],
    )
    echo = ConsensusEvent(
        query="LinB_01", parent_major="LinB_12", parent_minor="REC_1",
        start=336, end=672, start_ci=(336, 336), end_ci=(672, 672),
        best_p=5.9e-54, methods={"RDP": 5.9e-54, "Bootscan": 1e-41, "SiScan": 1e-31},
    )
    for order in ([real, echo], [echo, real]):
        kept = drop_recombinant_as_parent(list(order))
        assert [e.query for e in kept] == ["REC_1"], order


# --------------------------------------------------------------------------
# Echo removal. This rule has been wrong three times, each time by deleting
# the real event and keeping the artefact, and each time no test caught it.
# These tests encode the exact shapes that fooled it.

def _consensus_event(query, major, minor, start, end, methods, p=6.2e-54):
    from recombiscan.stats.consensus import ConsensusEvent

    return ConsensusEvent(
        query=query,
        parent_major=major,
        parent_minor=minor,
        start=start,
        end=end,
        start_ci=(start, start),
        end_ci=(end, end),
        best_p=p,
        methods={name: p for name in methods},
    )


def test_echo_removal_keeps_the_better_supported_event():
    """The real event must survive the echoes it produces.

    Taken from the simulated data: REC_1 came back on four methods, and the
    two echoes of it named REC_1's own parents as recombinants. Counting
    those parents first made the true event look the more derived of the
    pair, and it was deleted.
    """
    from recombiscan.stats.consensus import drop_recombinant_as_parent

    truth = _consensus_event(
        "REC_1", "LinA_01", "LinB_04", 302, 672,
        ["RDP", "MaxChi", "Chimaera", "SiScan"],
    )
    echo_from_minor = _consensus_event(
        "LinB_04", "LinB_12", "REC_1", 336, 672, ["MaxChi", "Chimaera", "SiScan"]
    )
    echo_from_major = _consensus_event(
        "LinA_01", "REC_1", "REC_3", 457, 660, ["MaxChi", "SiScan", "RDP"],
        p=1.77e-42,
    )

    kept = drop_recombinant_as_parent(
        [truth, echo_from_minor, echo_from_major]
    )
    assert [ev.query for ev in kept] == ["REC_1"]


def test_echo_removal_survives_any_input_order():
    """The outcome must not depend on which echo happens to come first."""
    import itertools

    from recombiscan.stats.consensus import drop_recombinant_as_parent

    for order in itertools.permutations(range(3)):
        events = [
            _consensus_event("REC_1", "LinA_01", "LinB_04", 302, 672,
                             ["RDP", "MaxChi", "Chimaera", "SiScan"]),
            _consensus_event("LinB_04", "LinB_12", "REC_1", 336, 672,
                             ["MaxChi", "Chimaera", "SiScan"]),
            _consensus_event("LinA_01", "REC_1", "REC_3", 457, 660,
                             ["MaxChi", "SiScan", "RDP"], p=1.77e-42),
        ]
        kept = drop_recombinant_as_parent([events[i] for i in order])
        assert [ev.query for ev in kept] == ["REC_1"], f"failed for order {order}"


def test_echo_removal_leaves_unrelated_events_alone():
    """Two real events that share a parent are not echoes of each other."""
    from recombiscan.stats.consensus import drop_recombinant_as_parent

    first = _consensus_event("REC_1", "LinA_01", "LinB_04", 302, 672,
                             ["RDP", "MaxChi", "Chimaera"])
    second = _consensus_event("REC_2", "LinA_10", "LinB_04", 921, 1221,
                              ["RDP", "MaxChi", "SiScan"])
    kept = drop_recombinant_as_parent([first, second])
    assert sorted(ev.query for ev in kept) == ["REC_1", "REC_2"]


def test_echo_removal_merges_the_echo_support_into_the_survivor():
    """Evidence from the echo is not thrown away, it joins the real event."""
    from recombiscan.stats.consensus import drop_recombinant_as_parent

    truth = _consensus_event("REC_1", "LinA_01", "LinB_04", 302, 672,
                             ["RDP", "MaxChi", "Chimaera", "SiScan"])
    echo = _consensus_event("LinB_04", "LinB_12", "REC_1", 336, 672,
                            ["Bootscan"])
    kept = drop_recombinant_as_parent([truth, echo])
    assert [ev.query for ev in kept] == ["REC_1"]
    assert "Bootscan" in kept[0].methods
    assert kept[0].n_methods == 5


# ------------------------------------------- orientation is not thrown away
#
# On a real enterovirus set the program reported a 1952 prototype strain as
# the recombinant and the user's own 2011 isolate as its major parent, for an
# event the published analysis attributes to the isolate. The raw hits held
# both orientations in quantity; the consensus filters kept one and deleted
# the other, so the isolate was absent from the results altogether. Which
# member of a clade is "the" recombinant is not something a scan can settle,
# so the orientation not chosen is now recorded instead of deleted.


def test_the_orientation_not_kept_is_recorded_on_the_survivor():
    from recombiscan.stats.consensus import drop_recombinant_as_parent

    truth = _consensus_event(
        "REC_1", "LinA_01", "LinB_04", 302, 672,
        ["RDP", "MaxChi", "Chimaera", "SiScan"],
    )
    echo = _consensus_event(
        "LinB_04", "LinB_12", "REC_1", 336, 672, ["MaxChi", "Chimaera", "SiScan"]
    )
    kept = drop_recombinant_as_parent([truth, echo])
    assert [ev.query for ev in kept] == ["REC_1"]
    assert kept[0].alt_queries == ["LinB_04"]
    assert kept[0].as_row()["alt_recombinants"] == 1
    assert "LinB_04" in kept[0].as_row()["alt_recombinant_examples"]


def test_redundant_orientations_are_chosen_on_evidence_not_p_value():
    """The p-value must not decide which way round an event is reported.

    On a clear event every method saturates at the floating-point floor, so
    the orientation with the lower number is not the better-supported one.
    This used to keep whichever came first in a p-value-sorted list.
    """
    from recombiscan.stats.consensus import drop_redundant

    weak = _consensus_event("A", "B", "C", 300, 700, ["RDP", "MaxChi", "SiScan"],
                            p=1e-60)
    strong = _consensus_event("B", "A", "C", 310, 690,
                              ["RDP", "MaxChi", "SiScan", "Chimaera", "Bootscan"],
                              p=1e-40)
    for order in ([weak, strong], [strong, weak]):
        kept = drop_redundant(list(order))
        assert len(kept) == 1, order
        assert kept[0].query == "B", order
        assert kept[0].alt_queries == ["A"], order


def test_two_events_among_the_same_trio_in_different_regions_both_survive():
    """A sequence with two donated blocks has both described by one trio.

    Keying on the trio alone merged them and the second block disappeared.
    """
    from recombiscan.stats.consensus import drop_redundant

    first = _consensus_event("A", "B", "C", 300, 700, ["RDP", "MaxChi", "SiScan"])
    second = _consensus_event("A", "B", "C", 2000, 2600,
                              ["RDP", "MaxChi", "SiScan"])
    kept = drop_redundant([first, second])
    assert len(kept) == 2
    assert [(e.start, e.end) for e in kept] == [(300, 700), (2000, 2600)]


def test_a_clade_sharing_one_event_keeps_every_member_findable():
    """Several isolates of one lineage carrying the same ancestral event.

    Whichever one the filters settle on, the others have to remain findable:
    this is the case where the user's own isolates vanished.
    """
    from recombiscan.stats.consensus import drop_recombinant_as_parent, drop_redundant

    members = ["ISO_1", "ISO_2", "ISO_3"]
    events = [
        _consensus_event(m, "PROTOTYPE", f"DONOR_{i}", 3800, 7600,
                         ["RDP", "MaxChi", "SiScan"])
        for i, m in enumerate(members)
    ]
    events.append(
        _consensus_event("PROTOTYPE", "ISO_1", "DONOR_X", 3826, 7638,
                         ["RDP", "MaxChi", "SiScan", "Bootscan"])
    )
    kept = drop_recombinant_as_parent(drop_redundant(events))
    findable = {e.query for e in kept} | {q for e in kept for q in e.alt_queries}
    for m in members:
        assert m in findable, f"{m} cannot be found in the results at all"


def test_the_report_names_the_orientations_that_were_set_aside(positive, tmp_path):
    """A sequence recorded only as an alternative must still be readable.

    events.csv carries it either way, but the report is what gets read, and
    a name that appears nowhere in it is a name the user cannot find.
    """
    from recombiscan.report import writer

    result, _ = positive
    assert result.reported, "the fixture reported nothing to attach this to"
    result.reported[0].alt_queries.append("SOME_OTHER_ISOLATE")
    writer.write_html(tmp_path / "report.html", result)
    html_text = (tmp_path / "report.html").read_text()
    assert "SOME_OTHER_ISOLATE" in html_text
    assert "also reported as the recombinant" in html_text

    writer.write_events_csv(tmp_path / "events.csv", result.reported)
    assert "SOME_OTHER_ISOLATE" in (tmp_path / "events.csv").read_text()
