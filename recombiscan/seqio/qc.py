"""Input QC: the checks that stop false recombination signal at the source."""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from .fasta import AMBIG, GAP, Alignment


@dataclass
class QCFlag:
    name: str
    reason: str
    detail: str


@dataclass
class QCResult:
    alignment: Alignment
    excluded: list[QCFlag] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)

    @property
    def excluded_names(self) -> list[str]:
        return [f.name for f in self.excluded]


def ambiguous_fraction(alignment: Alignment) -> np.ndarray:
    """Fraction of ambiguous bases per sequence, counting only non-gap sites."""
    mat = alignment.matrix
    ambig = (mat == AMBIG).sum(axis=1)
    non_gap = (mat != GAP).sum(axis=1)
    return np.divide(ambig, np.maximum(non_gap, 1), dtype=float)


def gap_fraction(alignment: Alignment) -> np.ndarray:
    return (alignment.matrix == GAP).mean(axis=1)


def run_qc(
    alignment: Alignment,
    max_ambiguous: float = 0.05,
    max_gap: float = 0.50,
    drop_duplicates: bool = True,
    keep: set[str] | None = None,
) -> QCResult:
    """Flag and drop sequences that cannot support a reliable scan.

    Ambiguity and heavy gapping both mimic recombination: a stretch of Ns
    lowers similarity to every parent, and a misplaced indel shifts whole
    windows out of register.
    """
    keep = keep or set()
    n = alignment.n
    drop: dict[int, QCFlag] = {}

    amb = ambiguous_fraction(alignment)
    gap = gap_fraction(alignment)

    for i in range(n):
        name = alignment.names[i]
        if name in keep:
            continue
        if amb[i] > max_ambiguous:
            drop[i] = QCFlag(name, "ambiguous_bases", f"{amb[i]*100:.1f}% ambiguous")
        elif gap[i] > max_gap:
            drop[i] = QCFlag(name, "gap_fraction", f"{gap[i]*100:.1f}% gaps")

    if drop_duplicates:
        seen: dict[bytes, str] = {}
        for i in range(n):
            if i in drop:
                continue
            key = alignment.matrix[i].tobytes()
            if key in seen:
                if alignment.names[i] in keep:
                    continue
                drop[i] = QCFlag(
                    alignment.names[i], "duplicate", f"identical to {seen[key]}"
                )
            else:
                seen[key] = alignment.names[i]

    rows = [i for i in range(n) if i not in drop]
    result = QCResult(
        alignment=alignment.subset(rows),
        excluded=[drop[i] for i in sorted(drop)],
    )

    if result.alignment.n < 4:
        raise ValueError(
            f"only {result.alignment.n} sequences left after QC — "
            "a triplet scan needs at least 4"
        )

    informative = count_variable_sites(result.alignment)
    if informative < 20:
        result.warnings.append(
            f"only {informative} variable sites in the alignment — "
            "statistical power will be very low"
        )
    return result


def count_variable_sites(alignment: Alignment) -> int:
    mat = alignment.matrix
    resolved = mat < GAP
    out = 0
    for j in range(mat.shape[1]):
        col = mat[:, j][resolved[:, j]]
        if col.size > 1 and np.unique(col).size > 1:
            out += 1
    return out


def column_mask(alignment: Alignment, max_gap_per_site: float = 0.2) -> np.ndarray:
    """Columns usable for scanning: mostly resolved across the pool."""
    resolved = alignment.is_resolved()
    return resolved.mean(axis=0) >= (1.0 - max_gap_per_site)
