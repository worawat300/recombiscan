"""Optional MAFFT wrapper. Phase 1 works on a supplied alignment if MAFFT is absent."""
from __future__ import annotations

import shutil
import subprocess
import tempfile
from pathlib import Path

from ..seqio.fasta import Alignment, read_fasta, write_fasta


class MafftNotAvailable(RuntimeError):
    pass


def mafft_path() -> str | None:
    return shutil.which("mafft")


def align_records(
    records: list[tuple[str, str]],
    threads: int = 1,
    extra_args: list[str] | None = None,
    log=None,
) -> Alignment:
    exe = mafft_path()
    if exe is None:
        raise MafftNotAvailable(
            "mafft was not found on PATH. Install MAFFT, or pass an alignment "
            "that is already aligned (equal sequence lengths)."
        )
    with tempfile.TemporaryDirectory() as tmp:
        src = Path(tmp) / "in.fasta"
        write_fasta(src, records)
        cmd = [exe, "--auto", "--thread", str(threads)] + (extra_args or []) + [str(src)]
        if log:
            log.info("running: %s", " ".join(cmd))
        proc = subprocess.run(cmd, capture_output=True, text=True)
        if proc.returncode != 0:
            raise RuntimeError(f"mafft failed ({proc.returncode}): {proc.stderr[-500:]}")
        out = Path(tmp) / "out.fasta"
        out.write_text(proc.stdout)
        return Alignment.from_records(read_fasta(out))


def load_or_align(path, threads: int = 1, force_align: bool = False, log=None) -> Alignment:
    """Read a FASTA file; align it only when it is unaligned or forced."""
    records = read_fasta(path)
    lengths = {len(s) for _, s in records}
    if force_align or len(lengths) != 1:
        if log:
            log.info("input is unaligned (%d distinct lengths) — aligning", len(lengths))
        return align_records(records, threads=threads, log=log)
    return Alignment.from_records(records)
