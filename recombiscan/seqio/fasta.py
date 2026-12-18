"""FASTA reading/writing and the encoded alignment matrix."""
from __future__ import annotations

import gzip
from dataclasses import dataclass
from pathlib import Path

import numpy as np

# Encoding: 0=A 1=C 2=G 3=T, 4=gap, 5=ambiguous/other
BASE_CODES = {"A": 0, "C": 1, "G": 2, "T": 3, "U": 3, "-": 4, ".": 4}
GAP = 4
AMBIG = 5
CODE_TO_CHAR = np.array(list("ACGT-N"), dtype="<U1")


def _open(path: Path):
    path = Path(path)
    if path.suffix == ".gz":
        return gzip.open(path, "rt")
    return open(path, "r")


def read_fasta(path) -> list[tuple[str, str]]:
    """Read a FASTA file into a list of (name, sequence) pairs."""
    records: list[tuple[str, list[str]]] = []
    with _open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                records.append((line[1:].split()[0] if line[1:].strip() else f"seq{len(records)+1}", []))
            else:
                if not records:
                    raise ValueError(f"{path}: sequence data before the first header")
                records[-1][1].append(line)
    if not records:
        raise ValueError(f"{path}: no sequences found")
    return [(name, "".join(chunks).upper()) for name, chunks in records]


def write_fasta(path, records: list[tuple[str, str]], wrap: int = 70) -> None:
    with open(path, "w") as fh:
        for name, seq in records:
            fh.write(f">{name}\n")
            for i in range(0, len(seq), wrap):
                fh.write(seq[i : i + wrap] + "\n")


def encode(seq: str) -> np.ndarray:
    arr = np.frombuffer(seq.encode("ascii", "replace"), dtype=np.uint8)
    out = np.full(arr.shape, AMBIG, dtype=np.uint8)
    for ch, code in BASE_CODES.items():
        out[arr == ord(ch)] = code
    return out


def decode(codes: np.ndarray) -> str:
    return "".join(CODE_TO_CHAR[np.clip(codes, 0, 5)])


@dataclass
class Alignment:
    """An aligned set of sequences as an (n_seq, n_col) uint8 matrix."""

    names: list[str]
    matrix: np.ndarray  # uint8, shape (n, L)

    @property
    def n(self) -> int:
        return self.matrix.shape[0]

    @property
    def length(self) -> int:
        return self.matrix.shape[1]

    def index(self, name: str) -> int:
        return self.names.index(name)

    def subset(self, rows) -> "Alignment":
        rows = list(rows)
        return Alignment([self.names[i] for i in rows], self.matrix[rows].copy())

    def to_records(self) -> list[tuple[str, str]]:
        return [(n, decode(self.matrix[i])) for i, n in enumerate(self.names)]

    def is_resolved(self) -> np.ndarray:
        """True where a site is an unambiguous nucleotide."""
        return self.matrix < GAP

    @classmethod
    def from_records(cls, records: list[tuple[str, str]]) -> "Alignment":
        lengths = {len(s) for _, s in records}
        if len(lengths) != 1:
            raise ValueError(
                "sequences have unequal lengths (%s) — the input is not aligned; "
                "run with --align or supply an alignment" % sorted(lengths)[:4]
            )
        names = [n for n, _ in records]
        dup = {x for x in names if names.count(x) > 1}
        if dup:
            raise ValueError(f"duplicate sequence names: {sorted(dup)[:5]}")
        matrix = np.vstack([encode(s) for _, s in records])
        return cls(names, matrix)

    @classmethod
    def read(cls, path) -> "Alignment":
        return cls.from_records(read_fasta(path))
