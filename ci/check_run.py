"""Score a finished run against the simulator's truth table.

Usage: python ci/check_run.py <simulated dir> <run outdir> [--tolerance 150]

This is the test that says the installed program still works, as opposed to
merely starting: every planted recombinant has to come back, and nothing that
was not planted may be called one.
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path


def main() -> int:
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    tol = 150
    for a in sys.argv[1:]:
        if a.startswith("--tolerance"):
            tol = int(a.split("=", 1)[1]) if "=" in a else tol
    if len(args) < 2:
        print("usage: check_run.py <simulated dir> <run outdir>")
        return 2
    truth = json.loads((Path(args[0]) / "truth.json").read_text())
    events_path = Path(args[1]) / "events.csv"
    if not events_path.is_file():
        print("no events.csv in", args[1])
        return 1
    with events_path.open() as fh:
        events = list(csv.DictReader(fh))

    print(f"{len(events)} event(s) reported, {len(truth)} planted")
    failures = []
    found = set()
    for want in truth:
        name = want["recombinant"]
        hits = [e for e in events if e.get("query") == name]
        if not hits:
            failures.append(f"{name} was planted but not reported")
            continue
        found.add(name)
        near = [
            e for e in hits
            if abs(int(e["start"]) - want["start"]) <= tol
            and abs(int(e["end"]) - want["end"]) <= tol
        ]
        best = hits[0]
        where = f'{best["start"]}-{best["end"]}'
        if near:
            print(f"  {name}: found at {where} "
                  f'(planted {want["start"]}-{want["end"]}), '
                  f'verdict={best.get("verdict", "?")}')
        else:
            failures.append(
                f'{name} reported at {where} but was planted at '
                f'{want["start"]}-{want["end"]} (more than {tol} nt out)'
            )

    # a sequence that was never recombined must not be called one
    planted = {t["recombinant"] for t in truth}
    spurious = sorted({e["query"] for e in events} - planted)
    if spurious:
        failures.append(f"reported recombinants that were not planted: {spurious}")

    for line in failures:
        print("FAIL:", line)
    print(f"{len(found)}/{len(truth)} planted events recovered")
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
