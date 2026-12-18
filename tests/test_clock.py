"""The clock: whose time is it, and does the output say so.

These exist because of a real failure. The Windows build runs the analysis
inside its own WSL distribution, which had no timezone set and so kept UTC.
A run the user started at 16:17 Bangkok time was filed under a folder named
20261218-091746 and its log was stamped 09:17, with nothing anywhere saying
the two were the same moment.
"""
from __future__ import annotations

import importlib
import logging
import time

import pytest

import recombiscan.clock as clock


@pytest.fixture(autouse=True)
def clean_env(monkeypatch):
    """Each test decides the environment for itself."""
    monkeypatch.delenv("RECOMBISCAN_TZ", raising=False)
    monkeypatch.delenv("TZ", raising=False)
    time.tzset()
    importlib.reload(clock)
    yield
    importlib.reload(clock)


def test_an_explicit_zone_wins():
    clock.configure("Asia/Bangkok")
    assert clock.name() == "Asia/Bangkok"
    assert clock.offset() == "+07:00"


def test_the_environment_is_used_when_nothing_is_asked_for(monkeypatch):
    monkeypatch.setenv("RECOMBISCAN_TZ", "Asia/Bangkok")
    clock.configure()
    assert clock.offset() == "+07:00"


def test_the_command_line_beats_the_environment(monkeypatch):
    monkeypatch.setenv("RECOMBISCAN_TZ", "Asia/Bangkok")
    clock.configure("UTC")
    assert clock.offset() == "+00:00"


def test_a_posix_tz_string_still_works(monkeypatch):
    """What the Windows launcher passes into WSL: no zone name, just an
    offset, which the C library applies before Python ever sees it."""
    monkeypatch.setenv("TZ", "<+07>-7")
    time.tzset()
    clock.configure()
    assert clock.offset() == "+07:00"


def test_an_unknown_zone_falls_back_instead_of_leaving_the_clock_wrong(caplog):
    with caplog.at_level(logging.WARNING, logger="recombiscan"):
        clock.configure("Nowhere/Fake")
    assert "not recognised" in caplog.text
    # and it still produces a usable time rather than raising
    assert clock.offset().startswith(("+", "-"))


def test_the_same_moment_in_two_zones_is_seven_hours_apart():
    moment = 1_766_049_466.0
    clock.configure("Asia/Bangkok")
    bangkok, bangkok_id = clock.at(moment), clock.compact(moment)
    clock.configure("UTC")
    utc, utc_id = clock.at(moment), clock.compact(moment)
    assert bangkok.hour == (utc.hour + 7) % 24
    assert bangkok_id != utc_id  # the run id carried the wrong hour
    assert bangkok.timestamp() == utc.timestamp()


def test_every_stamp_names_its_offset():
    clock.configure("Asia/Bangkok")
    assert clock.stamp().endswith("+07:00")
    assert clock.isoformat().endswith("+07:00")
    assert clock.describe() == "Asia/Bangkok (+07:00)"


def test_log_records_are_stamped_in_the_chosen_zone():
    clock.configure("Asia/Bangkok")
    formatter = clock.Formatter("%(asctime)s %(message)s", "%H:%M:%S")
    record = logging.LogRecord(
        "recombiscan", logging.INFO, __file__, 1, "hello", None, None
    )
    record.created = 1_766_049_466.0  # 2025-12-18 09:17:46 UTC
    assert formatter.format(record).startswith("16:17:46")

    clock.configure("UTC")
    assert formatter.format(record).startswith("09:17:46")
