"""Tests for the phylogenetic confirmation module.

The important one is test_rate_hotspot_is_not_confirmed: a stretch of genome
evolving faster fools every sliding-window method, and rejecting it is the
whole reason this module exists.
"""
from __future__ import annotations

import json
import os
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from recombiscan.methods.base import pairwise_identity
from recombiscan.phylo import backends, newick, nulltest, quartet
from recombiscan.phylo.confirm import (
    CONFIRMED,
    INCONCLUSIVE,
    NOT_CONFIRMED,
    choose_taxa,
    confirm_event,
    region_columns,
)
from recombiscan.phylo.tanglegram import render
from recombiscan.seqio.fasta import Alignment
from recombiscan.seqio.qc import column_mask

ROOT = Path(__file__).resolve().parents[1]
SIM = ROOT / "examples" / "simulate.py"
MOCK_BIN = Path(__file__).parent / "mock_bin"

LADDER = "(((A:0.1,B:0.1)98:0.2,(C:0.1,D:0.1)87:0.2)91:0.3,E:0.5);"
SWAPPED = "(((A:0.1,C:0.1)96:0.2,(B:0.1,D:0.1)80:0.2)90:0.3,E:0.5);"


def _simulate(tmp: Path, *extra: str) -> Path:
    out = tmp / "sim"
    subprocess.run(
        [sys.executable, str(SIM), "-o", str(out), *extra], check=True,
        capture_output=True,
    )
    return out


def _context(fasta: Path):
    aln = Alignment.read(fasta)
    mask = column_mask(aln)
    return aln, mask, pairwise_identity(aln, mask)


# ------------------------------------------------------------------ newick


def test_parse_and_write_roundtrip():
    assert newick.write(newick.parse(LADDER)) == LADDER


def test_parser_rejects_broken_newick():
    with pytest.raises(newick.NewickError):
        newick.parse("((A,B)")


def test_splits_ignore_the_root_position():
    rerooted = "((A:0.1,B:0.1)98:0.2,(C:0.1,D:0.1)87:0.2,E:0.8);"
    assert newick.splits(newick.parse(LADDER)) == newick.splits(newick.parse(rerooted))


def test_rf_is_zero_for_the_same_tree_and_positive_otherwise():
    a, b = newick.parse(LADDER), newick.parse(SWAPPED)
    assert newick.robinson_foulds(a, a)["rf"] == 0
    assert newick.robinson_foulds(a, b)["rf"] > 0


def test_clade_support_modes():
    tree = newick.parse(LADDER)
    smallest = newick.clade_support(tree, {"A", "B"}, {"C"}, mode="smallest")
    assert smallest["support"] == 98.0 and smallest["size"] == 2
    # A and C are only together in a clade that also holds D and E
    far = newick.clade_support(tree, {"A", "C"}, {"B"})
    assert far["size"] > 2


def test_clade_support_reports_the_best_supported_qualifying_clade():
    # the AB pair has 60; the ABCD clade separating them from E has 99
    tree = newick.parse("(((A:0.1,B:0.1)60:0.2,(C:0.1,D:0.1)70:0.2)99:0.3,E:0.5);")
    best = newick.clade_support(tree, {"A", "B"}, {"E"})
    assert best["support"] == 99.0
    assert best["smallest_size"] == 2


def test_prune_and_patristic():
    tree = newick.parse(LADDER)
    pruned = newick.prune(tree, {"A", "B", "C", "E"})
    assert sorted(newick.tips(pruned)) == ["A", "B", "C", "E"]
    assert newick.patristic(tree, "A", "B") == pytest.approx(0.2)
    assert newick.patristic(tree, "A", "Z") is None


# ------------------------------------------------------------- AU parsing


def test_au_table_parser():
    report = """
USER TREES
----------

Tree      logL    deltaL  bp-RELL    p-KH     p-SH    p-WKH    p-WSH       c-ELW       p-AU
-------------------------------------------------------------------------------------------
  1 -2345.67890       0  0.8721 +  0.873 +      1 +   0.873 +   0.873 +     0.872 +    0.901 +
  2 -2360.12340  14.4445  0.1279 -  0.127 -  0.127 -   0.127 -   0.127 -     0.128 -   0.0043 -

deltaL  : logL difference from the maximal logl in the set.
"""
    rows = backends.parse_au_table(report)
    assert len(rows) == 2
    assert rows[0]["logL"] == pytest.approx(-2345.6789)
    assert rows[0]["p_au"] == pytest.approx(0.901)
    assert rows[1]["p_au"] == pytest.approx(0.0043)


def test_au_parser_returns_nothing_without_the_table():
    assert backends.parse_au_table("IQ-TREE 2.2.2\nnothing here\n") == []


def test_missing_backend_is_reported_clearly(monkeypatch):
    monkeypatch.setattr(backends, "find_iqtree", lambda: None)
    with pytest.raises(RuntimeError, match="not found on PATH"):
        backends.resolve("iqtree")
    assert backends.resolve("auto") in {"fasttree", "nj"}


# ------------------------------------------------------------- components


def test_region_columns_masks_other_events():
    inside, outside = region_columns(100, (20, 30), None, other_regions=[(60, 70)])
    assert inside.min() == 19 and inside.max() == 29
    assert not set(range(19, 30)) & set(outside.tolist())
    assert not set(range(59, 70)) & set(outside.tolist())


def test_choose_taxa_returns_lineage_groups(tmp_path):
    aln, mask, ident = _context(_simulate(tmp_path) / "simulated.fasta")
    taxa, outgroup, major_group, minor_group = choose_taxa(
        aln, ident, "REC_1", "LinA_01", "LinB_01", per_parent=3, max_taxa=20
    )
    assert "REC_1" in taxa and len(taxa) <= 20
    assert all(n.startswith("LinA") for n in major_group)
    assert all(n.startswith("LinB") for n in minor_group)
    assert outgroup is not None and outgroup.startswith("OUT")


def test_quartet_switches_parent_across_the_breakpoint(tmp_path):
    aln, _, _ = _context(_simulate(tmp_path) / "simulated.fasta")
    inside = np.arange(299, 700)
    outside = np.concatenate([np.arange(0, 299), np.arange(700, 1500)])
    q_in = quartet.support(aln, "REC_1", "LinA_01", "LinB_01", "OUT_01", inside)
    q_out = quartet.support(aln, "REC_1", "LinA_01", "LinB_01", "OUT_01", outside)
    assert q_in["best"] == "query_with_minor"
    assert q_out["best"] == "query_with_major"


def test_null_distribution_puts_a_real_event_in_the_tail(tmp_path):
    aln, mask, _ = _context(_simulate(tmp_path) / "simulated.fasta")
    rows = [
        "REC_1", "LinA_01", "LinA_02", "LinA_03",
        "LinB_01", "LinB_02", "LinB_03", "OUT_01", "OUT_02",
    ]
    sub = aln.subset([aln.index(n) for n in rows])
    res = nulltest.random_region_null(sub, (300, 700), replicates=40, seed=1)
    assert res["ok"]
    assert res["observed_nrf"] > res["null_mean"]
    assert res["p_value"] < 0.05


def test_tanglegram_highlights_the_query():
    svg = render(LADDER, SWAPPED, query="A", major="B", minor="C")
    assert svg.startswith("<svg") and svg.rstrip().endswith("</svg>")
    assert "#0E7490" in svg  # the query's line and label
    for tip in "ABCDE":
        assert f">{tip}<" in svg


# -------------------------------------------------------------- verdicts


@pytest.fixture(scope="module")
def positive(tmp_path_factory):
    tmp = tmp_path_factory.mktemp("conf_pos")
    simdir = _simulate(tmp, "--seed", "7")
    aln, mask, ident = _context(simdir / "simulated.fasta")
    truth = json.loads((simdir / "truth.json").read_text())
    return aln, mask, ident, truth


def test_planted_events_are_confirmed(positive):
    aln, mask, ident, truth = positive
    for t in truth:
        conf = confirm_event(
            aln, ident, t["recombinant"], t["major_parent"], t["minor_parent"],
            (t["start"], t["end"]), usable=mask, bootstrap=150,
            null_replicates=40, per_parent=3,
        )
        assert conf.verdict == CONFIRMED, (t, conf.reason)
        assert conf.support_in and conf.support_in >= 70
        assert conf.tree_in and conf.tree_out


def test_rate_hotspot_is_not_confirmed(tmp_path):
    """The point of the module: a fast-evolving stretch is not recombination."""
    simdir = _simulate(tmp_path, "--rate-hotspot", "--seed", "5")
    hotspot = json.loads((simdir / "hotspot.json").read_text())
    assert hotspot["recombination"] is False
    aln, mask, ident = _context(simdir / "simulated.fasta")

    from recombiscan.pipeline import Params, run

    res = run(
        simdir / "simulated.fasta",
        tmp_path / "out",
        Params(
            max_parents=14, phi_permutations=100, confirm=False,
            bootstrap=150, null_replicates=40,
        ),
    )
    # the window methods are expected to be fooled: collect their own hits
    # inside the hotspot, whatever the consensus rule then does with them
    lo, hi = hotspot["start"] - 150, hotspot["end"] + 150
    hits = {
        (e.query, e.parent_major, e.parent_minor, e.start, e.end): e
        for result in res.per_method.values()
        for e in result.events
        if e.p_value <= 0.05 and e.start >= lo and e.end <= hi
    }
    assert hits, "the window methods were expected to flag the hotspot"

    ident = pairwise_identity(res.alignment, mask)
    verdicts = []
    for ev in sorted(hits.values(), key=lambda e: e.p_value)[:4]:
        conf = confirm_event(
            res.alignment, ident,
            ev.query, ev.parent_major, ev.parent_minor, (ev.start, ev.end),
            usable=mask, bootstrap=150, null_replicates=40, per_parent=3,
        )
        verdicts.append(conf.verdict)
    assert CONFIRMED not in verdicts, verdicts
    assert NOT_CONFIRMED in verdicts, verdicts


def test_short_region_is_inconclusive_not_negative(positive):
    aln, mask, ident, truth = positive
    t = truth[0]
    conf = confirm_event(
        aln, ident, t["recombinant"], t["major_parent"], t["minor_parent"],
        (t["start"], t["start"] + 55), usable=mask, bootstrap=100,
        null_replicates=20, min_region_nt=100,
    )
    assert conf.verdict == INCONCLUSIVE
    assert "too little information" in conf.reason


def test_region_covering_everything_is_inconclusive(positive):
    aln, mask, ident, truth = positive
    t = truth[0]
    conf = confirm_event(
        aln, ident, t["recombinant"], t["major_parent"], t["minor_parent"],
        (1, aln.length), usable=mask, bootstrap=100, null_replicates=20,
    )
    assert conf.verdict == INCONCLUSIVE
    assert "no outside left" in conf.reason


# ------------------------------------------------------- IQ-TREE via mock


@pytest.fixture
def mock_iqtree(monkeypatch):
    monkeypatch.setenv("PATH", f"{MOCK_BIN}{os.pathsep}{os.environ['PATH']}")
    monkeypatch.setenv("PYTHONPATH", str(ROOT))
    if backends.find_iqtree() is None:
        pytest.skip("mock iqtree2 not executable here")
    return backends.find_iqtree()


def test_iqtree_backend_runs_the_au_test(positive, mock_iqtree):
    aln, mask, ident, truth = positive
    t = truth[0]
    conf = confirm_event(
        aln, ident, t["recombinant"], t["major_parent"], t["minor_parent"],
        (t["start"], t["end"]), usable=mask, backend="iqtree",
        bootstrap=1000, null_replicates=30, per_parent=3,
    )
    assert conf.backend == "iqtree"
    names = {c.name: c.status for c in conf.checks}
    assert names["au_test"] == "pass", conf.reason
    assert conf.au_p_in is not None and conf.au_p_in < 0.05
    assert conf.verdict == CONFIRMED
    assert conf.as_row()["checks_passed"] == "4/4"


def test_without_iqtree_the_au_test_is_skipped_not_failed(positive):
    aln, mask, ident, truth = positive
    t = truth[0]
    conf = confirm_event(
        aln, ident, t["recombinant"], t["major_parent"], t["minor_parent"],
        (t["start"], t["end"]), usable=mask, backend="nj",
        bootstrap=150, null_replicates=30, per_parent=3,
    )
    au = next(c for c in conf.checks if c.name == "au_test")
    assert au.status == "skipped" and "IQ-TREE" in au.detail
    assert conf.verdict == CONFIRMED
    assert "au_test not run" in conf.reason


# --------------------------------------------------------------- outputs


def test_confirmation_reaches_csv_report_and_trees(positive, tmp_path):
    from recombiscan.pipeline import Params, run
    from recombiscan.report import writer

    aln, mask, ident, truth = positive
    simdir = tmp_path / "sim"
    subprocess.run(
        [sys.executable, str(SIM), "-o", str(simdir), "--seed", "7"],
        check=True, capture_output=True,
    )
    res = run(
        simdir / "simulated.fasta",
        tmp_path / "out",
        Params(
            max_parents=12, phi_permutations=100, bootstrap=150,
            null_replicates=30, confirm_neighbours=3,
        ),
    )
    assert res.confirmations
    writer.write_events_csv(
        tmp_path / "events.csv", res.reported, res.confirmations
    )
    writer.write_html(tmp_path / "report.html", res)
    writer.write_run_json(tmp_path / "run.json", res)
    trees = writer.write_trees(tmp_path, res.confirmations)

    header = (tmp_path / "events.csv").read_text().splitlines()[0]
    for column in ("verdict", "support_in", "au_p_in", "nrf_p", "tree_backend"):
        assert column in header
    html_text = (tmp_path / "report.html").read_text()
    assert "<svg" in html_text and "Phylogeny" in html_text
    assert json.loads((tmp_path / "run.json").read_text())["confirmations"]
    assert trees and all(p.read_text().strip().endswith(";") for p in trees)


# ------------------------------------------------- IQ-TREE version handling

MOCK_BIN_V1 = Path(__file__).parent / "mock_bin_v1"


def test_command_builders_use_the_right_flags_per_version():
    v1 = backends.IqtreeInfo("iqtree", (1, 6, 12))
    v2 = backends.IqtreeInfo("iqtree2", (2, 3, 6))
    assert v1.is_v1 and not v2.is_v1

    c1 = backends.build_tree_cmd(
        v1, Path("a.fa"), Path("p"), "GTR+F+G4", 1000, 8, 0
    )
    c2 = backends.build_tree_cmd(
        v2, Path("a.fa"), Path("p"), "GTR+F+G4", 1000, 8, 0
    )
    for flag in ("-pre", "-bb", "-nt", "-seed", "-quiet"):
        assert flag in c1
    for flag in ("--prefix", "-B", "-T", "--seed", "--quiet"):
        assert flag not in c1
        assert flag in c2
    assert "-pre" not in c2

    a1 = backends.build_au_cmd(
        v1, Path("a.fa"), Path("t.nwk"), Path("au"), "GTR+F+G4", 4, 10000, 0
    )
    assert "-au" in a1 and "-zb" in a1 and "-pre" in a1
    assert "--prefix" not in a1


def test_no_bootstrap_flag_below_a_thousand_replicates():
    info = backends.IqtreeInfo("iqtree", (1, 6, 12))
    cmd = backends.build_tree_cmd(
        info, Path("a.fa"), Path("p"), "GTR+F+G4", 200, 1, 0
    )
    assert "-bb" not in cmd


def test_version_detection_reads_the_binary(monkeypatch):
    monkeypatch.setenv("PATH", f"{MOCK_BIN_V1}{os.pathsep}{os.environ['PATH']}")
    monkeypatch.setenv("PYTHONPATH", str(ROOT))
    backends._INFO_CACHE.clear()
    info = backends.iqtree_info(refresh=True)
    assert info is not None
    assert info.version[:2] == (1, 6)
    assert info.is_v1
    backends._INFO_CACHE.clear()


def test_unreadable_version_falls_back_to_v2_flags(monkeypatch, tmp_path):
    fake = tmp_path / "iqtree"
    fake.write_text("#!/bin/sh\necho 'no version here'\n")
    fake.chmod(0o755)
    backends._INFO_CACHE.clear()
    info = backends.iqtree_info(str(fake), refresh=True)
    assert info is not None and info.version == ()
    assert not info.is_v1 and info.prefix_flag == "--prefix"
    backends._INFO_CACHE.clear()


def test_model_simplification_for_older_binaries():
    assert backends.simplify_model("GTR+F+G4") == "GTR+G4"
    assert backends.simplify_model("GTR+G4") == "GTR"
    assert backends.simplify_model("GTR") is None


@pytest.fixture
def mock_iqtree_v1(monkeypatch):
    monkeypatch.setenv("PATH", f"{MOCK_BIN_V1}{os.pathsep}{os.environ['PATH']}")
    monkeypatch.setenv("PYTHONPATH", str(ROOT))
    backends._INFO_CACHE.clear()
    if backends.find_iqtree() is None:
        pytest.skip("mock iqtree v1 not executable here")
    yield backends.find_iqtree()
    backends._INFO_CACHE.clear()


def test_version_1_binary_runs_the_full_confirmation(positive, mock_iqtree_v1):
    """The v1 mock rejects every version-2 flag, so this fails if the wrong
    command line is built."""
    aln, mask, ident, truth = positive
    t = truth[0]
    conf = confirm_event(
        aln, ident, t["recombinant"], t["major_parent"], t["minor_parent"],
        (t["start"], t["end"]), usable=mask, backend="iqtree",
        bootstrap=1000, null_replicates=30, per_parent=3,
    )
    assert conf.backend == "iqtree"
    assert conf.backend_version.startswith("1.6")
    assert conf.as_row()["tree_backend"] == "iqtree 1.6.12"
    names = {c.name: c.status for c in conf.checks}
    assert names["au_test"] == "pass", conf.reason
    assert conf.verdict == CONFIRMED


def test_au_table_parsed_when_columns_differ_between_versions():
    """IQ-TREE 1.6 and 2.x do not print the same column set, and the first
    version of this parser read values by position."""
    header_long = (
        "Tree      logL    deltaL  bp-RELL    p-KH     p-SH    p-WKH    "
        "p-WSH       c-ELW       p-AU"
    )
    rows_long = (
        "  1 -2345.67890       0  0.8721 +  0.873 +      1 +   0.873 +   "
        "0.873 +     0.872 +    0.901 +\n"
        "  2 -2360.12340  14.4445  0.1279 -  0.127 -  0.127 -   0.127 -   "
        "0.127 -     0.128 -   0.0043 -"
    )
    header_short = "Tree      logL    deltaL  bp-RELL    p-KH     p-SH       c-ELW       p-AU"
    rows_short = (
        "  1 -2345.67890       0  0.8721 +  0.873 +      1 +     0.872 +    0.901 +\n"
        "  2 -2360.12340  14.4445  0.1279 -  0.127 -  0.127 -     0.128 -   0.0043 -"
    )
    for header, body in ((header_long, rows_long), (header_short, rows_short)):
        report = f"USER TREES\n----------\n\n{header}\n{'-' * 80}\n{body}\n\n"
        parsed = backends.parse_au_table(report)
        assert len(parsed) == 2, header
        assert parsed[0]["p_au"] == pytest.approx(0.901)
        assert parsed[1]["p_au"] == pytest.approx(0.0043)
        assert parsed[1]["logL"] == pytest.approx(-2360.1234)


def test_au_table_without_a_p_au_column_is_not_guessed_at():
    report = (
        "USER TREES\n----------\n"
        "Tree      logL    deltaL  bp-RELL    p-KH     p-SH\n"
        "  1 -2345.6 0 0.87 + 0.87 + 1 +\n"
    )
    assert backends.parse_au_table(report) == []


# ------------------------------------------------------- tanglegram labels
#
# Real tip names are long: an enterovirus alignment carries names like
# AF039205|EV-B|CVB6|Schmitt_Philippines_53_1-15-21, 49 characters. The
# figure reserved a fixed 86 px for them, enough for about 14 characters, and
# SVG neither wraps nor clips text, so the left and right columns printed one
# over the other and no name could be read at all.


LONG_TIPS = [
    "AF039205|EV-B|CVB6|Schmitt_Philippines_53_1-15-21",
    "NC_038307|EV-B|CVB3|Nancy_Connecticut_US_49",
    "AY421769|EV-A|CVA14|G-14_SOA_1950",
    "U22521|EV-A|EV-A71|BrCr-USA-1970_A",
    "AB575912|EV-A|EV-A71|10857_NED_1996_B0",
]


def _label_boxes(svg: str):
    """Where each tip label actually sits, from the monospace advance width."""
    from recombiscan.phylo.tanglegram import CHAR_W

    boxes = []
    for m in re.finditer(
        r'<text x="([-\d.]+)" y="([-\d.]+)" font-size="([\d.]+)"([^>]*)>'
        r"(?:<title>.*?</title>)?(.*?)</text>",
        svg,
    ):
        x, y, size, attrs, text = (
            float(m[1]), float(m[2]), float(m[3]), m[4], m[5]
        )
        if size < 8.0:  # branch support numbers, not tip labels
            continue
        width = len(text) * size * CHAR_W
        if 'text-anchor="end"' in attrs:
            left = x - width
        elif 'text-anchor="middle"' in attrs:
            left = x - width / 2
        else:
            left = x
        boxes.append((left, left + width, y, size, text))
    return boxes


def _overlaps(boxes):
    out = []
    for i, a in enumerate(boxes):
        for b in boxes[i + 1 :]:
            same_line = abs(a[2] - b[2]) < max(a[3], b[3]) * 0.9
            if same_line and a[0] < b[1] and b[0] < a[1]:
                out.append((a[4], b[4]))
    return out


def _two_trees(tips):
    left = "(" + ",".join(tips) + ");"
    right = "(" + ",".join(reversed(tips)) + ");"
    return left, right


def test_long_tip_names_do_not_print_over_each_other():
    left, right = _two_trees(LONG_TIPS)
    svg = render(left, right, LONG_TIPS[0], LONG_TIPS[1], LONG_TIPS[2])
    boxes = _label_boxes(svg)
    assert boxes, "no labels were drawn"
    assert _overlaps(boxes) == []


def test_nothing_is_drawn_outside_the_figure():
    left, right = _two_trees(LONG_TIPS)
    for full in (False, True):
        svg = render(
            left, right, LONG_TIPS[0], LONG_TIPS[1], LONG_TIPS[2],
            full_tip_labels=full,
        )
        width = float(re.search(r'viewBox="0 0 ([\d.]+) ', svg)[1])
        for box in _label_boxes(svg):
            assert box[0] >= -0.5 and box[1] <= width + 0.5, box[4]


def test_shortened_names_stay_distinct_and_keep_both_ends():
    from recombiscan.phylo.tanglegram import fit_labels

    display, _, _, _, shortened = fit_labels(LONG_TIPS)
    assert shortened
    assert len(set(display.values())) == len(LONG_TIPS)
    for full, shown in display.items():
        # a shortened label is never mistaken for a different sequence:
        # the accession at the front and the strain at the back both survive
        assert full.startswith(shown[:6])
        assert full.endswith(shown[-6:])


def test_full_tip_labels_writes_the_whole_name():
    left, right = _two_trees(LONG_TIPS)
    svg = render(
        left, right, LONG_TIPS[0], LONG_TIPS[1], LONG_TIPS[2],
        full_tip_labels=True,
    )
    for tip in LONG_TIPS:
        assert f">{tip}<" in svg
    assert _overlaps(_label_boxes(svg)) == []


def test_a_shortened_label_says_so_and_keeps_the_full_name_on_hover():
    left, right = _two_trees(LONG_TIPS)
    svg = render(left, right, LONG_TIPS[0], LONG_TIPS[1], LONG_TIPS[2])
    assert "shortened" in svg
    assert f"<title>{LONG_TIPS[0]}</title>" in svg


def test_short_names_are_left_exactly_as_they_are():
    svg = render(LADDER, SWAPPED, query="A", major="B", minor="C")
    for tip in "ABCDE":
        assert f">{tip}<" in svg
    assert "shortened" not in svg
    assert 'viewBox="0 0 760 ' in svg  # unchanged for the ordinary case
