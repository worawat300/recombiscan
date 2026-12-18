"""Make a test dataset with recombinants whose breakpoints are known.

Two diverged lineages, a handful of tips in each, then a few recombinants
built by transplanting a region from a lineage-B tip into a lineage-A tip.
The truth table is written next to the FASTA so a run can be scored.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

BASES = np.array(list("ACGT"))


def mutate(seq: np.ndarray, rate: float, rng: np.random.Generator) -> np.ndarray:
    out = seq.copy()
    n = rng.binomial(seq.size, rate)
    if n == 0:
        return out
    sites = rng.choice(seq.size, size=n, replace=False)
    for s in sites:
        choices = [b for b in BASES if b != out[s]]
        out[s] = rng.choice(choices)
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("-o", "--outdir", default="examples/sim")
    ap.add_argument("--length", type=int, default=1500)
    ap.add_argument("--tips", type=int, default=18, help="tips per lineage")
    ap.add_argument("--divergence", type=float, default=0.09)
    ap.add_argument(
        "--outgroup-tips",
        type=int,
        default=3,
        help="tips of a third, more distant lineage, so quartet tests have an outgroup",
    )
    ap.add_argument("--outgroup-divergence", type=float, default=0.28)
    ap.add_argument("--tip-rate", type=float, default=0.012)
    ap.add_argument("--seed", type=int, default=7)
    ap.add_argument(
        "--no-recombinants",
        action="store_true",
        help="negative control: clonal lineages only, nothing transplanted",
    )
    ap.add_argument(
        "--rate-hotspot",
        action="store_true",
        help=(
            "negative control: no recombination, but one stretch of the genome "
            "evolves much faster in every sequence. Window methods flag it; "
            "the topology never changes, so confirmation must reject it."
        ),
    )
    ap.add_argument(
        "--shared-region",
        action="store_true",
        help="plant several recombinants that all take the SAME region from "
             "the same donor lineage, the way enteroviruses recombine in the "
             "3' non-structural region. The parents of one such event are then "
             "themselves recombinant inside that region, which is what a "
             "lineage chosen by whole-genome identity gets wrong.",
    )
    ap.add_argument("--shared-count", type=int, default=5)
    ap.add_argument("--hotspot-start", type=int, default=600)
    ap.add_argument("--hotspot-end", type=int, default=900)
    ap.add_argument("--hotspot-multiplier", type=float, default=8.0)
    args = ap.parse_args()
    if args.tips < 3:
        ap.error("--tips must be at least 3 so each lineage can hold three parents")

    rng = np.random.default_rng(args.seed)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    root = rng.choice(BASES, size=args.length)
    anc_a = mutate(root, args.divergence / 2, rng)
    anc_b = mutate(root, args.divergence / 2, rng)

    def tip(ancestor):
        seq = mutate(ancestor, args.tip_rate, rng)
        if args.rate_hotspot:
            lo, hi = args.hotspot_start - 1, args.hotspot_end
            block = seq[lo:hi].copy()
            extra = mutate(block, args.tip_rate * (args.hotspot_multiplier - 1), rng)
            seq[lo:hi] = extra
        return seq

    records: dict[str, np.ndarray] = {}
    for i in range(args.tips):
        records[f"LinA_{i+1:02d}"] = tip(anc_a)
        records[f"LinB_{i+1:02d}"] = tip(anc_b)

    # a third lineage far from both, to serve as the outgroup
    anc_out = mutate(root, args.outgroup_divergence, rng)
    for i in range(args.outgroup_tips):
        records[f"OUT_{i+1:02d}"] = tip(anc_out)

    # parents are picked from however many tips there are, so a small test
    # dataset does not ask for a sequence that was never made
    def spread(offset: float) -> list[int]:
        return [
            1 + int(round((i + offset) * (args.tips - 1) / 3.0)) % args.tips
            for i in range(3)
        ]

    majors, minors = spread(0.0), spread(0.5)
    if len(set(majors)) < 3 or len(set(minors)) < 3:
        majors = [1 + (i % args.tips) for i in range(3)]
        minors = [1 + ((i + args.tips // 2) % args.tips) for i in range(3)]

    regions = [(300, 700), (900, 1200), (120, 420)]
    truth = []
    if args.shared_region:
        # every recombinant takes the same block from a different member of
        # lineage B, so inside that block they all sit with lineage B while
        # outside it they remain lineage A -- the shape of a 3' recombination
        # hotspot shared across a species
        lo, hi = min(900, args.length - 200), min(1400, args.length)
        n = min(args.shared_count, args.tips - 1)
        plan = [
            (
                f"REC_{i + 1}",
                f"LinA_{i + 1:02d}",
                f"LinB_{((i * 3) % args.tips) + 1:02d}",
                lo,
                hi,
            )
            for i in range(n)
        ]
    else:
        plan = (
        []
        if (args.no_recombinants or args.rate_hotspot)
        else [
            (
                f"REC_{i + 1}",
                f"LinA_{majors[i]:02d}",
                f"LinB_{minors[i]:02d}",
                min(regions[i][0], args.length - 50),
                min(regions[i][1], args.length),
            )
            for i in range(3)
        ]
        )
    for name, major, minor, start, end in plan:
        child = records[major].copy()
        child[start - 1 : end] = records[minor][start - 1 : end]
        child = mutate(child, args.tip_rate / 3, rng)
        records[name] = child
        truth.append(
            {
                "recombinant": name,
                "major_parent": major,
                "minor_parent": minor,
                "start": start,
                "end": end,
            }
        )

    fasta = outdir / "simulated.fasta"
    with open(fasta, "w") as fh:
        for name, seq in records.items():
            s = "".join(seq)
            fh.write(f">{name}\n")
            for i in range(0, len(s), 70):
                fh.write(s[i : i + 70] + "\n")
    (outdir / "truth.json").write_text(json.dumps(truth, indent=2))
    if args.rate_hotspot:
        (outdir / "hotspot.json").write_text(
            json.dumps(
                {
                    "start": args.hotspot_start,
                    "end": args.hotspot_end,
                    "multiplier": args.hotspot_multiplier,
                    "recombination": False,
                },
                indent=2,
            )
        )
    print(f"wrote {fasta} ({len(records)} sequences, {args.length} nt)")
    print(f"wrote {outdir / 'truth.json'} ({len(truth)} planted events)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
