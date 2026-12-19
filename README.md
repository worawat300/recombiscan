# RecombiScan 0.4.2

Detection of genetic recombination among viral sequences of one species,
with phylogenetic confirmation of every event it reports, from the command
line or a local web interface.

## Install

Three ways, depending on what you want.

**One-click installer** (nothing else to install; carries MAFFT and IQ-TREE):
download from the Releases page — `.pkg` for macOS, `.sh` for Linux,
`-Setup.exe` for Windows. All three install for one user and need no
administrator password. Afterwards RecombiScan is in the applications menu,
Launchpad, or the Start menu; opening it opens the window in your browser.

On Windows the server and its two tools run inside a WSL distribution that
the installer sets up, because bioconda publishes no Windows builds of MAFFT
or IQ-TREE. WSL must be enabled first; if it is not, the installer says so and
tells you the one command your IT staff has to run.

**conda** (for a machine that already has conda):

```bash
conda install -c conda-forge -c bioconda -c worawat300 recombiscan
recombiscan-gui
```

**From source** (for development):

```bash
pip install -e .          # numpy and scipy only
```

Two external programs are optional but worth having:

| Program | What it adds | Without it |
|---|---|---|
| **MAFFT** | aligns unaligned input automatically | pass an alignment instead |
| **IQ-TREE** | maximum-likelihood trees, UFBoot support, and the AU topology test | trees come from the built-in neighbour-joining code and the AU test is skipped |

IQ-TREE 1.6, 2.x and 3.x all work. 1.6.12 has been run end to end against the
real binary with the AU test returning values, and 3.1.4 is what the installers
carry, exercised on every CI run: all four confirmation checks ran on it. They take different flags for the same things
(`-pre` vs `--prefix`, `-bb` vs `-B`, `-nt` vs `-T`), so the version is read
from the binary and the right command line is built; the version used is
recorded in `events.csv` and the report. If the binary rejects the model
string, a plainer one is tried once and the substitution is logged. Version
1.6 supports both UFBoot and the AU test, so all four checks run on it.

```bash
conda install -c bioconda mafft iqtree    # or see iqtree.github.io
recombiscan backends                      # what was found, and what it means
```

## Use

```bash
# what the program icon runs: picks a free port, opens the browser,
# and quits from the button in the page or the tray icon
recombiscan-gui

# the same server without the launcher around it
# the local web interface — opens a browser, nothing to configure
recombiscan serve

# full scan from the command line, with phylogenetic confirmation
recombiscan scan alignment.fasta -o run_out

# dataset-level screen only: is there recombination at all?
recombiscan phi alignment.fasta

# which tree programs are installed
recombiscan backends
```

Useful options:

| Option | Meaning |
|---|---|
| `--window / --step` | sliding window, in alignment columns (default 200/20) |
| `--min-methods` | how many methods must agree before an event is reported (3) |
| `--methods` | `rdp,maxchi,chimaera,bootscan,siscan` |
| `--max-parents` | candidate parents per query (20) |
| `--correction` | `bonferroni`, `holm` or `bh` |
| `--alpha` | significance threshold after correction (0.05) |
| `--tree-backend` | `auto`, `iqtree`, `fasttree` or `nj` |
| `--tree-model` | substitution model for IQ-TREE (`GTR+F+G4`) |
| `--bootstrap` | UFBoot replicates (1000) |
| `--min-support` | support a grouping needs to count as confirmed (70) |
| `--null-replicates` | random regions used for the topology null (100) |
| `--chimaera-sites` | Chimaera's window, in informative sites, not nucleotides (10) |
| `--no-confirm` | skip the phylogenetic step |

## Stopping it

The server keeps running after the last browser tab is closed, so there are
two ways out, and one of them always works:

- **Quit RecombiScan** at the foot of the sidebar. Needs nothing installed.
  It asks first if a run is still going.
- **a tray icon**, if `pystray` is there (`pip install pystray pillow`). It is
  not in the installers, because it needs a desktop indicator service that not
  every machine has; when it is missing the launcher just carries on without
  it.

Clicking the icon again while RecombiScan is already running opens the window
that is already there instead of starting a second copy.

## The web interface

```bash
recombiscan serve                      # http://127.0.0.1:8000
recombiscan serve --port 9000 --runs-dir ~/recombiscan
```

It runs on Python's standard library alone — no web framework to install —
and listens on the loopback address, so nothing is exposed to the network.
Four screens: set up a run, watch it (steps, timings and the live log),
read the events, and open one event to see its figures and the checks behind
its verdict. Uploads and results are kept per run under `--runs-dir`, so a
run can be reopened later. One analysis runs at a time; a second request
gets a clear answer rather than competing for the same cores.

Every figure can be downloaded on its own, as **SVG** (the same vector file
the screen shows, ready for a figure panel) or **PNG** at 2× for a slide.
The buttons sit next to each figure, in the web interface and in
`report.html` — the HTML report carries them with it, so a file sent to a
colleague keeps them. Each run also offers every figure in one zip, and a
second zip with the whole run.

## What it does, in order

1. **Load / align** — FASTA in; MAFFT only if the input is unaligned.
2. **QC** — drops sequences with too many ambiguous bases, heavy gapping or
   an exact duplicate, and masks columns that are mostly gaps. Each of these
   mimics recombination, so they are removed before anything is tested.
3. **PHI test** — a dataset-level screen (Bruen *et al.* 2006): are
   neighbouring sites more compatible with each other than after shuffling?
4. **Candidate parents** — the best match *in each window*, not overall
   similarity. A minor parent is distant across the whole sequence by
   definition, so a nearest-neighbour pool misses it entirely.
5. **Scan** — four methods on every triplet:
   - **RDP** — informative sites become a ±1 walk; the maximal-scoring run
     (Kadane) is the donated block, with a run-corrected binomial p-value.
   - **MaxChi** — largest 2×2 χ² across a single sliding split point.
   - **Chimaera** — the same test for an internal block with two breakpoints.
   - **SiScan** — window-wise z-score of the informative-site imbalance.
6. **Bootscan** — column resampling inside each window, on the triplets the
   faster methods flagged. It is the slow one, so it is not run blind.
7. **Correction** — every p-value is corrected for the number of tests.
8. **Consensus** — an event is reported only when `--min-methods` methods
   place the same block in the same sequence. Then three de-duplication rules:
   interchangeable parents within a clade are collapsed to the best pair with
   the alternatives counted; the mirror image of a crossover seen from the
   other side is dropped in favour of the shorter region; and echoes that name
   an already-reported recombinant as a parent are removed.
9. **Breakpoint refinement** — boundaries re-estimated on the triplet's
   informative sites, with a bootstrap 95% CI.
10. **Phylogenetic confirmation** — see below.

## Phylogenetic confirmation

A window method sees similarity change along the sequence. That has two very
different causes: the sequence really switched ancestry at a point, or that
stretch of genome simply evolves faster, or is misaligned. Only the first
changes the tree. So each reported event gets two trees — one from inside the
region, one from outside it, with every other detected region in that
sequence masked out — and four checks:

1. **Clade support** — inside the region, does the query sit in the minor
   parent's lineage, away from the major parent's, and with what support?
   Outside, the other way round. The question is about lineages, not
   individual sequences: within a clade of near-identical sequences no single
   pairing earns bootstrap support, but the split between the two lineages
   does.
2. **AU topology test** — does each region's data reject the other region's
   topology? The formal version of "the trees really differ". Needs IQ-TREE.
3. **nRF against random regions** — a short region gives a different tree
   from the whole alignment even with no recombination anywhere, so the
   observed difference is compared against 100 random regions of the same
   length. Without this control the tree distance means nothing.
4. **Quartet site patterns** — of the sites that distinguish the three
   possible arrangements of (query, major, minor, outgroup), what fraction
   favour each, inside and outside? No tree needed, so it still says
   something when the region is too short for one.

Each check passes, fails, or is skipped, and all of them are reported. The
verdict is one of three:

| Verdict | Meaning |
|---|---|
| **confirmed** | no check failed and at least two ran |
| **not confirmed** | no check passed — the ancestry never changed |
| **inconclusive** | mixed, or the region is too short or too invariant to place a tree |

`inconclusive` is deliberately separate from `not confirmed`: too little
information is not evidence of absence.

## When several sequences share one event

A recombination that happened in a common ancestor is carried by every
descendant, so each of them is a recombinant with respect to the others and
the same partition can be reported from any of their points of view. Which
one to call "the" recombinant is not something a scan can settle: it needs
the direction of time, which the statistics do not have.

RecombiScan reports one of them and names the others beside it, in the
report and in the `alt_recombinants` columns of events.csv:

```
recombinant  AF114383|EV-B|CVB5|Faulkner_Kentucky_US_52
major        OM417128|EV-B|CVB5|CVB5_SiICRC22_TH_2011_D
minor        AY302545|EV-B|E2|Cornelis_Connecticut_US_51
also reported as the recombinant of this region:
             CVB5_SiICRC19 .. CVB5_SiICRC24  (all six isolates of the clade)
```

Read the primary assignment as the best-supported description, not as a
claim about which sequence acquired the block. If you are looking for a
particular sequence in the results, search the `alt_recombinant_examples`
column as well as the `query` column.

## Times and the clock

Every timestamp RecombiScan writes — the log, the run id, the report, the
times shown in the web interface — is in one zone, and the program says
which at the top of every run:

```
21:43:49 INFO  RecombiScan 0.4.1 - started 2026-12-18 21:43:49 +07:00; times below are Asia/Bangkok (+07:00)
```

`recombiscan backends` prints the same thing, which is the quickest way to
check a machine you are not sure about. The zone is taken from `--timezone`
if given, then `RECOMBISCAN_TZ`, then `TZ`, then the computer's own setting.

This matters most on Windows, where the analysis runs inside a WSL
distribution with a clock of its own. The installer gives that distribution
a zone (Asia/Bangkok, set with `ENGINE_TZ` when building) and the launcher
passes it the host computer's offset at startup. Running the engine by hand
from PowerShell skips the launcher, so set the zone there yourself if it
differs from the one built in:

```powershell
wsl -d RecombiScan -e /usr/local/bin/recombiscan scan input.fasta -o out --timezone Asia/Bangkok
```

## Outputs

| File | Contents |
|---|---|
| `events.csv` | reported events: parents, region, CIs, p per method, alternative parents, and the confirmation verdict with every value behind it |
| `method_hits.csv` | every hit from every method, before consensus |
| `breakpoints.bed` | regions for a genome browser |
| `run.json` | full record: parameters, QC, timings, similarity profiles — reproduces the run |
| `report.html` | readable report: similarity plot, tanglegram and null histogram per event, each with its own SVG and PNG download |
| `figures/` | every figure again as a standalone `.svg`, plus `index.json` |
| `trees/` | Newick files for the inside and outside tree of each event |
| `alignment.qc.fasta` | the alignment actually scanned |
| `run.log` | the log |

## Verifying it works

```bash
python3 examples/simulate.py -o examples/sim             # 3 planted recombinants
recombiscan scan examples/sim/simulated.fasta -o /tmp/out

python3 examples/simulate.py -o /tmp/clonal --no-recombinants   # negative control
recombiscan scan /tmp/clonal/simulated.fasta -o /tmp/out2       # expect 0 events

PYTHONPATH=. python3 -m pytest tests -q
```

There is a third control, and it is the one that matters for Phase 3:

```bash
python3 examples/simulate.py -o /tmp/hotspot --rate-hotspot
recombiscan scan /tmp/hotspot/simulated.fasta -o /tmp/out3 --min-methods 2
```

`--rate-hotspot` plants no recombination at all. It makes one stretch of the
genome evolve eight times faster in every sequence. The window methods are
fooled — Chimaera, SiScan and Bootscan all flag it — and the phylogenetic
step returns **not confirmed**, because ancestry never changed. That is the
whole reason the step exists, and `test_rate_hotspot_is_not_confirmed` holds
it to it.

On the simulated set all three planted events are recovered and confirmed,
with breakpoints within a few tens of nucleotides of the truth; no other
sequence is called a recombinant; the clonal control reports nothing. 143
sequences × 1,700 nt takes about 18 s for the scan on one core, plus a few
seconds per event for confirmation with the built-in backend.

## Limits

- **Verified here only with the built-in NJ backend.** The IQ-TREE code path
  is tested against two mocks — one taking version 2's flags, one taking only
  version 1.6's and failing on any version-2 flag — so the version detection,
  the invocation and the AU-table parsing are covered. It has still never run
  against IQ-TREE 2.x; only 1.6.12 has been run for real, on simulated data.
  Run `recombiscan backends`, then check the first real run: `au_p_in` and
  `au_p_out` in `events.csv` must carry numbers. If the AU table cannot be
  parsed, the error names a saved copy of the report and the log holds its
  first 60 lines.
- Single-threaded except for what is passed to MAFFT and IQ-TREE.
- Confirmation prunes to ~25 taxa per event. A different taxon set can give a
  different topology; the trio, several relatives of each parent and an
  outgroup are kept so the parents' clades are visible, but the choice is
  still a choice.
- The quartet check needs a sequence outside both parent lineages. If the
  dataset has no such outgroup the check is skipped rather than guessed at.
- The web interface has no reference panels and no reassortment mode; both
  are shown as unavailable rather than hidden, so the screen matches what the
  program can actually do.
- Tanglegram tips are not untangled: within a clade of near-identical
  sequences the drawing order is arbitrary, so more lines cross than the
  single clade swap that matters.
- No reassortment mode for segmented viruses — Phase 4.
- 3SEQ and GARD are not called yet — Phase 5.
- No GENECONV. Papers that list a standard method set usually include it.
- Which of three related sequences is the recombinant, and which individual
  sequence donated a region, cannot be settled by a scan. The output names a
  representative pair and counts the interchangeable alternatives.

**A confirmed event is still a hypothesis, just a much better supported
one.** Which of three related sequences is the recombinant, and which
individual sequence donated the region, cannot be settled by any of this.
Tip names are shortened in the middle when they are too long for the column
— the accession at the front and the strain at the back are both kept, and
no two labels are ever shortened to the same text. Hover a name to read it
in full, or pass `--full-tip-labels` to write every name out and let the
figure scroll sideways instead.

Read the tanglegram: one tip crossing while the rest stay parallel is a clade
swap, many tips crossing means neither tree is resolved and nothing should be
concluded. Then weigh what is known about where and when the sequences were
collected.
