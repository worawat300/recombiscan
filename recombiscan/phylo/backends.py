"""Tree-building backends: IQ-TREE 2, FastTree, or the built-in NJ.

IQ-TREE is preferred — maximum likelihood with UFBoot support, and the only
backend that can run the AU topology test. FastTree is the quick option for
large sets. The built-in neighbour-joining backend needs nothing installed,
so the module always produces something, and it is what the null
distribution uses, where hundreds of topologies are built and compared.
"""
from __future__ import annotations

import logging
import re
import shutil
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from ..seqio.fasta import Alignment, write_fasta
from . import newick, nj
from .newick import Node

log = logging.getLogger("recombiscan.phylo")

IQTREE_NAMES = ("iqtree2", "iqtree")

MODEL_ERROR_HINTS = ("model", "unknown", "invalid", "not supported")


def simplify_model(model: str) -> str | None:
    """Drop the parts of a model string that an older IQ-TREE may not parse.

    Version 1.6 accepts most of version 2's syntax, but not all of it, and a
    rejected model string stops the run dead. Rather than hard-code which
    version takes which suffix, the caller retries once with a plainer model.
    """
    for suffix in ("+F", "+I"):
        if suffix in model:
            plainer = model.replace(suffix, "", 1)
            if plainer and plainer != model:
                return plainer
    base = model.split("+")[0]
    return base if base and base != model else None
FASTTREE_NAMES = ("FastTree", "fasttree", "FastTreeMP")


@dataclass
class IqtreeInfo:
    """Which IQ-TREE is installed, and what its command line looks like.

    Version 1.6 and version 2 take different flags for the same things, and
    the 1.x binary is still what most Linux distributions package. Detecting
    the version is cheaper than asking the user to install a second copy.
    """

    exe: str
    version: tuple[int, ...]
    raw: str = ""

    @property
    def major(self) -> int:
        return self.version[0] if self.version else 2

    @property
    def is_v1(self) -> bool:
        return self.major < 2

    @property
    def label(self) -> str:
        return ".".join(str(v) for v in self.version) if self.version else "unknown"

    # flag names that moved between the two major versions
    @property
    def prefix_flag(self) -> str:
        return "-pre" if self.is_v1 else "--prefix"

    @property
    def bootstrap_flag(self) -> str:
        return "-bb" if self.is_v1 else "-B"

    @property
    def threads_flag(self) -> str:
        return "-nt" if self.is_v1 else "-T"

    @property
    def seed_flag(self) -> str:
        return "-seed" if self.is_v1 else "--seed"

    @property
    def quiet_flag(self) -> str:
        return "-quiet" if self.is_v1 else "--quiet"


VERSION_RE = re.compile(r"version\s+v?(\d+)\.(\d+)(?:\.(\d+))?", re.IGNORECASE)
_INFO_CACHE: dict[str, IqtreeInfo] = {}


def iqtree_info(exe: str | None = None, refresh: bool = False) -> IqtreeInfo | None:
    """Ask the installed IQ-TREE which version it is."""
    exe = exe or find_iqtree()
    if exe is None:
        return None
    if not refresh and exe in _INFO_CACHE:
        return _INFO_CACHE[exe]
    text = ""
    for flag in ("--version", "-version"):
        try:
            proc = subprocess.run(
                [exe, flag], capture_output=True, text=True, timeout=60
            )
        except (OSError, subprocess.SubprocessError):
            continue
        text = f"{proc.stdout}\n{proc.stderr}"
        if VERSION_RE.search(text):
            break
    match = VERSION_RE.search(text)
    version = tuple(int(g) for g in match.groups() if g) if match else ()
    if not version:
        log.warning(
            "could not read the IQ-TREE version from %s — assuming version 2 "
            "command-line options",
            exe,
        )
    info = IqtreeInfo(exe=exe, version=version, raw=text.strip().splitlines()[0] if text.strip() else "")
    _INFO_CACHE[exe] = info
    return info


def build_tree_cmd(
    info: IqtreeInfo,
    aln: Path,
    prefix: Path,
    model: str,
    bootstrap: int,
    threads: int,
    seed: int,
) -> list[str]:
    cmd = [
        info.exe,
        "-s", str(aln),
        "-m", model,
        info.prefix_flag, str(prefix),
        info.threads_flag, str(max(threads, 1)),
        info.seed_flag, str(seed),
        info.quiet_flag,
        "-redo",
    ]
    if bootstrap >= 1000:
        cmd += [info.bootstrap_flag, str(bootstrap)]
    return cmd


def build_au_cmd(
    info: IqtreeInfo,
    aln: Path,
    trees: Path,
    prefix: Path,
    model: str,
    threads: int,
    replicates: int,
    seed: int,
) -> list[str]:
    return [
        info.exe,
        "-s", str(aln),
        "-m", model,
        "-z", str(trees),
        "-n", "0",
        "-zb", str(replicates),
        "-au",
        info.prefix_flag, str(prefix),
        info.threads_flag, str(max(threads, 1)),
        info.seed_flag, str(seed),
        info.quiet_flag,
        "-redo",
    ]


@dataclass
class TreeResult:
    tree: Node
    newick: str
    backend: str
    model: str
    supports: bool
    stdout_tail: str = ""
    version: str = ""


def find_iqtree() -> str | None:
    for name in IQTREE_NAMES:
        path = shutil.which(name)
        if path:
            return path
    return None


def find_fasttree() -> str | None:
    for name in FASTTREE_NAMES:
        path = shutil.which(name)
        if path:
            return path
    return None


def available() -> dict[str, str | None]:
    exe = find_iqtree()
    label = exe
    if exe:
        info = iqtree_info(exe)
        if info and info.version:
            label = f"{exe} (v{info.label})"
    return {
        "iqtree": label,
        "fasttree": find_fasttree(),
        "nj": "built-in",
    }


def resolve(preference: str = "auto") -> str:
    """Pick a backend. 'auto' takes the best one installed."""
    if preference == "auto":
        if find_iqtree():
            return "iqtree"
        if find_fasttree():
            return "fasttree"
        return "nj"
    if preference == "iqtree" and not find_iqtree():
        raise RuntimeError(
            "iqtree was requested but not found on PATH. Install IQ-TREE 2, or "
            "use --tree-backend auto to fall back to FastTree or built-in NJ."
        )
    if preference == "fasttree" and not find_fasttree():
        raise RuntimeError("FastTree was requested but not found on PATH.")
    if preference not in ("iqtree", "fasttree", "nj"):
        raise ValueError(f"unknown tree backend {preference!r}")
    return preference


# --------------------------------------------------------------- IQ-TREE


def _run(cmd: list[str], cwd: Path) -> subprocess.CompletedProcess:
    log.debug("running: %s", " ".join(cmd))
    proc = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)
    if proc.returncode != 0:
        tail = (proc.stderr or proc.stdout or "")[-600:]
        raise RuntimeError(f"{Path(cmd[0]).name} failed ({proc.returncode}): {tail}")
    return proc


def _iqtree_build(
    records: list[tuple[str, str]],
    model: str,
    bootstrap: int,
    threads: int,
    seed: int,
    keep_dir: Path | None = None,
) -> TreeResult:
    info = iqtree_info()
    if info is None:
        raise RuntimeError("iqtree not found")
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(keep_dir) if keep_dir else Path(tmp)
        work.mkdir(parents=True, exist_ok=True)
        aln = work / "region.fasta"
        write_fasta(aln, records)
        used_model = model
        try:
            proc = _run(
                build_tree_cmd(
                    info, aln, work / "tree", used_model, bootstrap, threads, seed
                ),
                work,
            )
        except RuntimeError as exc:
            fallback = simplify_model(used_model)
            if fallback is None or not any(
                hint in str(exc).lower() for hint in MODEL_ERROR_HINTS
            ):
                raise
            log.warning(
                "IQ-TREE %s rejected the model %s; retrying with %s",
                info.label,
                used_model,
                fallback,
            )
            used_model = fallback
            proc = _run(
                build_tree_cmd(
                    info, aln, work / "tree", used_model, bootstrap, threads, seed
                ),
                work,
            )
        treefile = work / "tree.treefile"
        if not treefile.exists():
            raise RuntimeError("iqtree produced no .treefile")
        text = treefile.read_text().strip()
        return TreeResult(
            tree=newick.parse(text),
            newick=text,
            backend="iqtree",
            model=used_model,
            supports=bootstrap >= 1000,
            stdout_tail=(proc.stdout or "")[-300:],
            version=info.label,
        )


AU_HEADER = re.compile(r"^\s*Tree\s+.*\bp-AU\b", re.MULTILINE | re.IGNORECASE)
AU_ROW = re.compile(r"^\s*(\d+)\s+(-?\d[\d.eE+-]*)\s+(.*)$")

# column name in the report -> field name in the parsed row
AU_COLUMNS = {
    "logl": "logL",
    "deltal": "deltaL",
    "bp-rell": "bp_rell",
    "p-kh": "p_kh",
    "p-sh": "p_sh",
    "p-wkh": "p_wkh",
    "p-wsh": "p_wsh",
    "c-elw": "c_elw",
    "p-au": "p_au",
}


def _au_numbers(rest: str) -> list[float]:
    """Numbers on one table row, with the +/- significance markers dropped."""
    out: list[float] = []
    for token in rest.split():
        token = token.strip()
        if token in {"+", "-"}:
            continue
        token = token.rstrip("+-")
        if not token:
            continue
        try:
            out.append(float(token))
        except ValueError:
            break
    return out


def parse_au_table(iqtree_report: str) -> list[dict]:
    """Read the USER TREES table from an .iqtree report, by column name.

    The set of columns differs between IQ-TREE versions and with which tests
    were asked for, so the header is read first and the values are matched to
    it by name. Reading them by position breaks the moment a column is added
    or left out, which is how this first failed against IQ-TREE 1.6.
    """
    match = AU_HEADER.search(iqtree_report)
    if not match:
        return []
    header = match.group(0).split()
    # the first column is the tree number; the rest name the statistics
    fields = [AU_COLUMNS.get(h.lower()) for h in header[1:]]
    if "p_au" not in [f for f in fields if f]:
        return []

    rows: list[dict] = []
    for line in iqtree_report[match.end() :].splitlines():
        stripped = line.strip()
        if not stripped:
            if rows:
                break
            continue
        if set(stripped) <= {"-"}:
            continue
        m = AU_ROW.match(line)
        if not m:
            if rows:
                break
            continue
        numbers = [float(m.group(1))] + _au_numbers(
            f"{m.group(2)} {m.group(3)}"
        )
        row: dict = {"tree": int(numbers[0])}
        for field, value in zip(fields, numbers[1:]):
            if field:
                row[field] = value
        if "p_au" not in row:
            continue
        rows.append(row)
    return rows


def iqtree_topology_test(
    records: list[tuple[str, str]],
    trees: list[str],
    model: str = "GTR+F+G4",
    threads: int = 1,
    replicates: int = 10000,
    seed: int = 0,
    keep_dir: Path | None = None,
) -> list[dict]:
    """AU / KH / SH tests of candidate topologies against one region's data."""
    info = iqtree_info()
    if info is None:
        raise RuntimeError("the AU test needs IQ-TREE; none found on PATH")
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(keep_dir) if keep_dir else Path(tmp)
        work.mkdir(parents=True, exist_ok=True)
        aln = work / "region.fasta"
        write_fasta(aln, records)
        tree_file = work / "candidates.treels"
        tree_file.write_text("\n".join(t.rstrip(";") + ";" for t in trees) + "\n")
        try:
            _run(
                build_au_cmd(
                    info, aln, tree_file, work / "au", model, threads,
                    replicates, seed,
                ),
                work,
            )
        except RuntimeError as exc:
            fallback = simplify_model(model)
            if fallback is None or not any(
                hint in str(exc).lower() for hint in MODEL_ERROR_HINTS
            ):
                raise
            log.warning(
                "IQ-TREE %s rejected the model %s in the AU test; retrying with %s",
                info.label, model, fallback,
            )
            _run(
                build_au_cmd(
                    info, aln, tree_file, work / "au", fallback, threads,
                    replicates, seed,
                ),
                work,
            )
        report = work / "au.iqtree"
        if not report.exists():
            raise RuntimeError("iqtree produced no .iqtree report for the AU test")
        text = report.read_text()
        rows = parse_au_table(text)
        if len(rows) != len(trees):
            saved = ""
            if keep_dir is None:
                # the report is about to be deleted with the temp directory;
                # keep a copy so the failure can actually be diagnosed
                try:
                    import tempfile as _tf

                    dest = Path(_tf.mkdtemp(prefix="recombiscan_au_")) / "au.iqtree"
                    dest.write_text(text)
                    saved = f" A copy of the report is at {dest}."
                except OSError:
                    saved = ""
            log.error(
                "could not parse the AU table from IQ-TREE %s. Report follows:\n%s",
                info.label,
                "\n".join(text.splitlines()[:60]),
            )
            raise RuntimeError(
                f"AU table has {len(rows)} rows for {len(trees)} trees — "
                f"could not parse the report from IQ-TREE {info.label}.{saved}"
            )
        return rows


# -------------------------------------------------------------- FastTree


def _fasttree_build(records: list[tuple[str, str]], threads: int) -> TreeResult:
    exe = find_fasttree()
    if exe is None:
        raise RuntimeError("FastTree not found")
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        aln = work / "region.fasta"
        write_fasta(aln, records)
        proc = _run([exe, "-nt", "-gtr", "-quiet", str(aln)], work)
        text = proc.stdout.strip()
        if not text:
            raise RuntimeError("FastTree produced no tree")
        return TreeResult(
            tree=newick.parse(text),
            newick=text,
            backend="fasttree",
            model="GTR",
            supports=True,  # SH-like local supports, written as node labels
        )


# -------------------------------------------------------------- built-in


def _nj_build(
    alignment: Alignment,
    mask: np.ndarray | None,
    bootstrap: int,
    seed: int,
    model: str = "k2p",
) -> TreeResult:
    if bootstrap > 0:
        tree = nj.bootstrap_support(
            alignment.names, alignment.matrix, replicates=bootstrap,
            model=model, mask=mask, seed=seed,
        )
    else:
        tree = nj.build(alignment.names, alignment.matrix, model=model, mask=mask)
    return TreeResult(
        tree=tree,
        newick=newick.write(tree),
        backend="nj",
        model=f"NJ/{model.upper()}",
        supports=bootstrap > 0,
    )


# ------------------------------------------------------------------ API


def build_tree(
    alignment: Alignment,
    backend: str = "auto",
    bootstrap: int = 1000,
    model: str = "GTR+F+G4",
    threads: int = 1,
    seed: int = 0,
    mask: np.ndarray | None = None,
    keep_dir: Path | None = None,
) -> TreeResult:
    """Build one tree from an alignment with the chosen backend."""
    chosen = resolve(backend)
    if chosen == "nj":
        return _nj_build(alignment, mask, min(bootstrap, 500), seed)
    records = alignment.to_records()
    if chosen == "iqtree":
        return _iqtree_build(records, model, bootstrap, threads, seed, keep_dir)
    return _fasttree_build(records, threads)
