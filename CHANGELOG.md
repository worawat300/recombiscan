# Changelog

## 0.4.0

**Fixed: a real recombination event could be deleted and its artefacts kept.**
On the standard simulated dataset (seed 7) RecombiScan reported only two of
the three planted recombinants and named two sequences that were not
recombinant at all. The true event — `REC_1 <- LinA_01 + LinB_04, 302-672`,
found by four methods — survived every consensus filter and was then removed
by the last one, `drop_recombinant_as_parent`.

The cause was the tie-break between an event and its echo. It began by
counting how many of an event's parents were themselves reported
recombinants, on the reasoning that the derived description has more. But at
that moment the event's *other* echoes are still in the list, and they name
those parents: the true event scored 2 against the echo's 1 and lost, outvoted
by the artefacts it had produced. The tie-break now weighs the evidence first
— how many methods found the event, then how many hits support it — and uses
the structural count only to settle a tie it cannot otherwise break. p-values
still play no part, because on a clear event every method saturates at the
floating-point floor.

After the change, on the same data: 3 of 3 planted events recovered, no
sequence falsely called a recombinant, breakpoints within 30 nt of the truth.
The clonal control still reports nothing and the rate-hotspot control still
comes back `not_confirmed`. Four regression tests now cover the shape that
fooled it, including every input ordering.

**Added: the program can be installed and opened from an icon.**

- `recombiscan-gui`, the command the desktop icon runs: finds a free port,
  starts the server, opens the browser, and stops cleanly. Clicking the icon
  again opens the window that is already running instead of starting a second
  copy. Results go to `~/RecombiScan/runs` by default, since an icon has no
  working directory the user chose.
- A **Quit RecombiScan** button at the foot of the sidebar, and an optional
  tray icon when `pystray` is installed. The `/api/shutdown` endpoint behind
  the button is gated by a per-process token handed out by `/api/environment`,
  so another page open in the same browser cannot stop a run.
- One-click installers for macOS (`.pkg`), Linux (`.sh`) and Windows
  (`-Setup.exe`), built by GitHub Actions. They carry MAFFT and IQ-TREE, so
  all four confirmation checks work on a machine with nothing else installed.
  On Windows the server runs in a bundled WSL distribution, because bioconda
  publishes no Windows builds of either tool.
- A conda recipe, for `conda install -c worawat300 recombiscan`.
- Verified on CI across macOS (Apple Silicon and Intel), Linux and
  Windows: installed from the built installer, started the way the icon
  does, and 3 of 3 planted events recovered on each. The installers carry
  IQ-TREE 3.1.4 and all four confirmation checks run on it.
- `ci/launch_check.py` and `ci/check_run.py`: the installer workflows install
  the result on the runner, start it the way the icon does, check that IQ-TREE
  came with it, scan the simulated data and score it against the truth table.
  An installer that produces a program which starts but cannot find IQ-TREE
  fails the build rather than reaching a user.

## 0.3.0

Web GUI (Phase 2) with per-figure download; manual.

## 0.2.3

Echo removal no longer breaks ties on p-values; primary parents only.

## 0.2.2

First attempt at the echo-removal tie-break.

## 0.2.1

Phylogenetic confirmation (Phase 3) with IQ-TREE 1.6 and 2.x support.
