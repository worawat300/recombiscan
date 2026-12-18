"""Command-line entry point: recombiscan scan / phi."""
from __future__ import annotations

import argparse
import json
import logging
import sys
from pathlib import Path

from . import clock
from .pipeline import DEFAULT_METHODS, Params, run
from .report import writer

VERSION = "0.4.1"

log = logging.getLogger("recombiscan")


def _setup_logging(verbose: bool, logfile: Path | None) -> None:
    handlers: list[logging.Handler] = [logging.StreamHandler(sys.stderr)]
    if logfile:
        handlers.append(logging.FileHandler(logfile))
    for handler in handlers:
        handler.setFormatter(
            clock.Formatter("%(asctime)s %(levelname)-5s %(message)s", "%H:%M:%S")
        )
    logging.basicConfig(
        level=logging.DEBUG if verbose else logging.INFO,
        handlers=handlers,
    )


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="recombiscan",
        description="Detect genetic recombination among viral sequences.",
    )
    p.add_argument("--version", action="version", version=f"recombiscan {VERSION}")
    sub = p.add_subparsers(dest="command", required=True)

    s = sub.add_parser("scan", help="run the full detection pipeline")
    s.add_argument("input", help="FASTA file (aligned, or unaligned with --align)")
    s.add_argument("-o", "--outdir", default="recombiscan_out")
    s.add_argument("--align", action="store_true", help="align the input with MAFFT first")
    s.add_argument("--window", type=int, default=200)
    s.add_argument("--step", type=int, default=20)
    s.add_argument("--alpha", type=float, default=0.05)
    s.add_argument(
        "--min-methods",
        type=int,
        default=3,
        help="how many methods must agree before an event is reported",
    )
    s.add_argument(
        "--methods",
        default=",".join(DEFAULT_METHODS),
        help="comma-separated: rdp,maxchi,chimaera,bootscan,siscan",
    )
    s.add_argument(
        "--max-parents",
        type=int,
        default=20,
        help="candidate parents per query (nearest neighbours)",
    )
    s.add_argument("--correction", default="bonferroni", choices=["bonferroni", "holm", "bh"])
    s.add_argument(
        "--chimaera-sites",
        type=int,
        default=10,
        help="Chimaera's window, counted in informative sites (not nucleotides)",
    )
    s.add_argument("--bootscan-replicates", type=int, default=200)
    s.add_argument("--bootscan-threshold", type=float, default=0.70)
    s.add_argument("--phi-permutations", type=int, default=1000)
    s.add_argument("--max-ambiguous", type=float, default=0.05)
    s.add_argument("--max-gap", type=float, default=0.50)
    s.add_argument(
        "--no-confirm",
        dest="confirm",
        action="store_false",
        help="skip phylogenetic confirmation of the reported events",
    )
    s.add_argument(
        "--tree-backend",
        default="auto",
        choices=["auto", "iqtree", "fasttree", "nj"],
        help="auto picks IQ-TREE, then FastTree, then the built-in NJ",
    )
    s.add_argument("--tree-model", default="GTR+F+G4", help="model for IQ-TREE")
    s.add_argument("--bootstrap", type=int, default=1000, help="UFBoot replicates")
    s.add_argument("--min-support", type=float, default=70.0)
    s.add_argument("--min-region-nt", type=int, default=100)
    s.add_argument("--null-replicates", type=int, default=100)
    s.add_argument("--confirm-max-taxa", type=int, default=25)
    s.add_argument(
        "--full-tip-labels",
        action="store_true",
        help="write tip names in the tanglegram in full; the figure is drawn "
        "wider and scrolls sideways instead of being shortened to fit",
    )
    s.add_argument("--threads", type=int, default=1)
    s.add_argument("--seed", type=int, default=0)
    s.add_argument(
        "--timezone",
        default=None,
        metavar="ZONE",
        help="the zone to write times in, e.g. Asia/Bangkok. Default: "
        "RECOMBISCAN_TZ, then TZ, then this computer's local time",
    )
    s.add_argument("-v", "--verbose", action="store_true")

    w = sub.add_parser("serve", help="open the local web interface")
    w.add_argument("--host", default="127.0.0.1")
    w.add_argument("--port", type=int, default=8000)
    w.add_argument(
        "--runs-dir",
        default="recombiscan_runs",
        help="where uploads and results are kept",
    )
    w.add_argument(
        "--no-browser", dest="browser", action="store_false",
        help="do not open a browser window",
    )
    w.add_argument(
        "--timezone",
        default=None,
        metavar="ZONE",
        help="the zone to write times in, e.g. Asia/Bangkok",
    )
    w.add_argument("-v", "--verbose", action="store_true")

    g = sub.add_parser(
        "gui", help="open the window the desktop icon opens (server + browser)"
    )
    g.add_argument("--host", default="127.0.0.1")
    g.add_argument("--port", type=int, default=8000)
    g.add_argument("--runs-dir", default=None)
    g.add_argument("--no-browser", dest="browser", action="store_false")
    g.add_argument(
        "--timezone",
        default=None,
        metavar="ZONE",
        help="the zone to write times in, e.g. Asia/Bangkok",
    )
    g.add_argument("--no-tray", dest="tray", action="store_false")
    g.add_argument("-v", "--verbose", action="store_true")

    t = sub.add_parser("backends", help="show which tree programs were found")
    t.add_argument("-v", "--verbose", action="store_true")

    f = sub.add_parser("phi", help="dataset-level PHI test only")
    f.add_argument("input")
    f.add_argument("--permutations", type=int, default=1000)
    f.add_argument("--align", action="store_true")
    f.add_argument("--threads", type=int, default=1)
    f.add_argument("-v", "--verbose", action="store_true")
    return p


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    clock.configure(getattr(args, "timezone", None))

    if args.command == "serve":
        _setup_logging(args.verbose, None)
        from .web.server import serve

        serve(
            host=args.host,
            port=args.port,
            runs_dir=args.runs_dir,
            open_browser=args.browser,
        )
        return 0

    if args.command == "gui":
        from .web.launcher import main as gui_main

        argv2 = ["--host", args.host, "--port", str(args.port)]
        if args.runs_dir:
            argv2 += ["--runs-dir", args.runs_dir]
        if not args.browser:
            argv2.append("--no-browser")
        if not args.tray:
            argv2.append("--no-tray")
        if args.timezone:
            argv2 += ["--timezone", args.timezone]
        if args.verbose:
            argv2.append("-v")
        return gui_main(argv2)

    if args.command == "backends":
        from .phylo import backends as tb

        # the clock belongs in the diagnostic command: a wrong one here is
        # what made a run started at 16:17 get filed as 09:17
        print(f"clock: {clock.describe()}   now: {clock.stamp()}")
        print()
        found = tb.available()
        print("tree backends")
        for name, path in found.items():
            mark = "found " if path else "missing"
            print(f"  {name:10s} {mark}  {path or ''}")
        print(f"\nauto would use: {tb.resolve('auto')}")
        info = tb.iqtree_info()
        if info is not None:
            if info.is_v1:
                print(
                    f"\nIQ-TREE {info.label} detected — the version 1 command "
                    "line will be used\n(-pre, -bb, -nt). UFBoot and the AU test "
                    "both work on this version."
                )
            elif info.version:
                print(f"\nIQ-TREE {info.label} detected — version 2 command line.")
        if not found["iqtree"]:
            print(
                "\nIQ-TREE 2 is not installed, so the AU topology test cannot run.\n"
                "Install it to get the full set of confirmation checks:\n"
                "  conda install -c bioconda iqtree   (or see iqtree.github.io)"
            )
        return 0

    if args.command == "phi":
        _setup_logging(args.verbose, None)
        from .align.mafft import load_or_align
        from .methods import phi
        from .seqio.qc import column_mask

        alignment = load_or_align(
            args.input, threads=args.threads, force_align=args.align
        )
        result = phi.run(
            alignment,
            col_mask=column_mask(alignment),
            permutations=args.permutations,
        )
        print(json.dumps(result, indent=2))
        return 0

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    _setup_logging(args.verbose, outdir / "run.log")
    log.info(
        "RecombiScan %s — started %s; times below are %s",
        VERSION,
        clock.stamp(),
        clock.describe(),
    )

    params = Params(
        window=args.window,
        step=args.step,
        alpha=args.alpha,
        min_methods=args.min_methods,
        max_parents=args.max_parents,
        methods=[m.strip().lower() for m in args.methods.split(",") if m.strip()],
        correction=args.correction,
        chimaera_sites=args.chimaera_sites,
        bootscan_replicates=args.bootscan_replicates,
        bootscan_threshold=args.bootscan_threshold,
        phi_permutations=args.phi_permutations,
        max_ambiguous=args.max_ambiguous,
        max_gap=args.max_gap,
        align=args.align,
        threads=args.threads,
        seed=args.seed,
        confirm=args.confirm,
        tree_backend=args.tree_backend,
        tree_model=args.tree_model,
        bootstrap=args.bootstrap,
        min_support=args.min_support,
        min_region_nt=args.min_region_nt,
        null_replicates=args.null_replicates,
        confirm_max_taxa=args.confirm_max_taxa,
        full_tip_labels=args.full_tip_labels,
    )

    result = run(args.input, outdir, params)

    writer.write_events_csv(
        outdir / "events.csv", result.reported, result.confirmations
    )
    if result.confirmations:
        writer.write_trees(outdir, result.confirmations)
    writer.write_method_hits_csv(outdir / "method_hits.csv", result.per_method)
    writer.write_bed(outdir / "breakpoints.bed", result.reported)
    writer.write_run_json(outdir / "run.json", result)
    writer.write_html(outdir / "report.html", result)

    log.info("wrote %s", outdir / "events.csv")
    log.info("wrote %s", outdir / "report.html")

    print()
    if not result.reported:
        print("No event reached the consensus threshold.")
    else:
        print(f"{len(result.reported)} event(s) reported:\n")
        hdr = (
            f"{'recombinant':<20}{'major':<20}{'minor':<20}{'region':<18}"
            f"{'p':<11}{'methods':<9}verdict"
        )
        print(hdr)
        print("-" * len(hdr))
        for ev in result.reported:
            region = f"{ev.start}-{ev.end}"
            key = f"{ev.query}|{ev.parent_major}|{ev.parent_minor}"
            conf = result.confirmations.get(key)
            verdict = conf.verdict if conf else ("not run" if not params.confirm else "-")
            methods = f"{ev.n_methods}/{len(result.per_method)}"
            print(
                f"{ev.query:<20}{ev.parent_major:<20}{ev.parent_minor:<20}"
                f"{region:<18}{ev.best_p:<11.3g}{methods:<9}{verdict}"
            )
        if result.tree_backend and result.tree_backend != "iqtree":
            print(
                f"\nConfirmation used {result.tree_backend}; the AU test was "
                "skipped. Install IQ-TREE 2 for the full set of checks."
            )
    print(f"\nReport: {outdir / 'report.html'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
