# Changelog

## 0.4.2

**Fixed: the consensus filters deleted the other description of an event.**
One recombination can be described from more than one side -- any member of a
clade that shares an ancestral acquisition is a recombinant with respect to
the others -- and the filters resolved this by keeping one description and
deleting the rest. On a real enterovirus dataset that silently removed 65
names across 18 of the 51 reported events, and 12 of the 16 isolates the
published analysis calls recombinant were absent from the results
altogether: the program reported a 1952 prototype strain as the recombinant
and the user's own 2011 isolate as its major parent, for the same partition
and the same region.

The description not kept is now recorded on the survivor as
`alt_recombinants`, the way interchangeable parents were already recorded,
and named in the report and in events.csv. Two further faults in
`drop_redundant` are fixed with it: it keyed on the trio of sequences while
ignoring the region, so a sequence with two donated blocks had both
described by one trio and the second block disappeared; and it kept
whichever orientation came first in a list sorted by p-value while its
docstring claimed the better-supported one was kept. It now requires the
regions to overlap and chooses on the weight of evidence, which is the rule
`drop_recombinant_as_parent` already follows.

On the enterovirus dataset all 51 primary events are identical before and
after -- same recombinant, same parents, same region. This change adds
information; it does not alter a conclusion the program draws.

What it does not fix: which description is the primary one is still chosen
by the same logic, and on that dataset it still lands on the prototype
rather than on the isolate. `alt_recombinants` is a weaker claim than the
primary assignment -- all five isolates the published analysis calls clonal
also appear in some alternative list -- so it reads as "this sequence was
also reported as the recombinant here", not as a detection.

## 0.4.1

**Fixed: the clock inside the Windows engine ran on UTC.** The Windows build
runs the analysis in a WSL distribution of its own, and a root filesystem
imported from a tarball has no timezone configured, so it keeps UTC. A run
started at 16:17 in Bangkok was filed under a folder named
`20261218-091746`, its log was stamped `09:17`, and nothing in the output
said the two were the same moment — the only way to tell the program was
still alive was to compare its log against the wall clock, which disagreed
by seven hours.

Three things changed. The engine now has a timezone of its own
(`ENGINE_TZ`, Asia/Bangkok by default) and the build fails if it is not set.
The Windows launcher passes the host computer's current offset to the engine
at startup, so the zone follows the machine rather than the image. And a new
`recombiscan.clock` module decides the time for everything the program
writes: `--timezone` or `RECOMBISCAN_TZ` override it, every run begins with a
line naming the zone in force, `recombiscan backends` reports the clock, and
report and `run.json` carry a timestamp with its UTC offset attached. In the
web interface the browser renders the clock times itself, from epoch
seconds, so they read correctly whatever the engine's own zone is.

**Fixed: tip names in the tanglegram printed on top of each other.** The
figure reserved a fixed 86 px for a tip label — about 14 characters at the
size they are drawn. Real names are longer: 44 of the 53 sequences in an
enterovirus alignment exceed 30 characters and the longest needs 309 px.
SVG neither wraps nor clips text, so the left and right columns overprinted
and no name could be read at all. Label width is now measured from the
longest name actually present; names too long for the column are cut in the
middle, keeping the accession at the front and the strain at the back, and
the limit is raised until no two labels read alike. The figure says when it
has shortened anything, and the full name is on hover. `--full-tip-labels`
writes names out in full and widens the figure instead, which then scrolls
sideways rather than being scaled down.

**Added: long methods report how far along they are.** Bootscan ran for ten
minutes on a real dataset without printing a line, so a slow run and a stuck
one looked identical. Every method now reports the triplets it has done out
of the total, with elapsed time and an estimate of what is left, to the log
and to the progress panel. Nothing is printed in the first ten seconds, so
the fast methods stay as quiet as they were.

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
