"""One place that decides what time it is for the person reading the output.

The Windows build runs the analysis inside a WSL distribution of its own, and
a freshly imported Linux root filesystem has no timezone configured, so it
keeps UTC. Every time the program wrote down then sat hours away from the
clock on the user's wall: a run started at 16:17 in Bangkok was filed as
09:17, under a folder named for the wrong hour, and nothing in the output
said the two were the same moment.

The timezone is resolved once, in this order, first one that works:

  1. the zone asked for on the command line (``--timezone``)
  2. ``RECOMBISCAN_TZ``
  3. ``TZ``
  4. whatever the operating system calls local time

A zone that cannot be resolved is reported and then ignored, rather than
silently leaving the clock wrong, which is the failure this module exists to
end. Resolution 3 and 4 are the same answer on Linux, where the C library
already reads ``TZ``; the entry is there for the case where ``TZ`` holds an
IANA name that libc has no database for but Python's bundled ``tzdata`` does.
"""
from __future__ import annotations

import datetime as _dt
import logging
import os

log = logging.getLogger("recombiscan")

# None means "follow the operating system", re-read on every call so a run
# that crosses a daylight-saving change keeps up with it.
_tz: _dt.tzinfo | None = None
_label: str = ""
_complained: set[str] = set()


def _resolve(name: str | None) -> tuple[_dt.tzinfo | None, str]:
    if not name or not name.strip():
        return None, ""
    name = name.strip()
    if name.upper() in {"UTC", "GMT", "Z"}:
        return _dt.timezone.utc, "UTC"
    try:
        from zoneinfo import ZoneInfo

        return ZoneInfo(name), name
    except Exception:  # noqa: BLE001 - no tzdata, or not a zone name at all
        return None, ""


def configure(name: str | None = None) -> str:
    """Choose the timezone. Returns a short description of what was chosen."""
    global _tz, _label
    for candidate, source in (
        (name, "--timezone"),
        (os.environ.get("RECOMBISCAN_TZ"), "RECOMBISCAN_TZ"),
        (os.environ.get("TZ"), "TZ"),
    ):
        if not candidate:
            continue
        tz, label = _resolve(candidate)
        if tz is not None:
            _tz, _label = tz, label
            return describe()
        if source != "TZ" and candidate not in _complained:
            # TZ is often a POSIX string rather than a zone name, and the C
            # library has already applied it, so failing to parse it here is
            # normal and not worth saying anything about
            _complained.add(candidate)
            log.warning(
                "timezone %r not recognised (no time zone database for it?) — "
                "using this computer's local time instead",
                candidate,
            )
    _tz, _label = None, ""
    return describe()


def at(epoch: float | None = None) -> _dt.datetime:
    """That moment as an aware datetime in the chosen zone."""
    when = (
        _dt.datetime.now(_dt.timezone.utc)
        if epoch is None
        else _dt.datetime.fromtimestamp(epoch, _dt.timezone.utc)
    )
    return when.astimezone(_tz) if _tz is not None else when.astimezone()


def offset(epoch: float | None = None) -> str:
    """The UTC offset as +07:00."""
    raw = at(epoch).strftime("%z") or "+0000"
    return f"{raw[:3]}:{raw[3:]}"


def name(epoch: float | None = None) -> str:
    """What to call the zone: the IANA name if we have one, else the
    abbreviation the operating system reports."""
    return _label or at(epoch).tzname() or "local time"


def describe(epoch: float | None = None) -> str:
    return f"{name(epoch)} ({offset(epoch)})"


def stamp(epoch: float | None = None) -> str:
    """A timestamp nobody has to guess the zone of."""
    return at(epoch).strftime("%Y-%m-%d %H:%M:%S ") + offset(epoch)


def isoformat(epoch: float | None = None) -> str:
    return at(epoch).isoformat(timespec="seconds")


def compact(epoch: float | None = None) -> str:
    """The stamp used in run ids and folder names."""
    return at(epoch).strftime("%Y%m%d-%H%M%S")


class Formatter(logging.Formatter):
    """A log formatter whose clock is the one above, not the C library's."""

    def formatTime(self, record, datefmt=None):  # noqa: N802 - logging's name
        return at(record.created).strftime(datefmt or "%H:%M:%S")


configure()
