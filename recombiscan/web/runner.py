"""Runs the pipeline in the background for the local web GUI.

One run at a time. The analysis is CPU-bound and the GUI is for one person
at one desk, so queueing is clearer than competing for cores — and the
pipeline logs to a single logger, which two runs would interleave.
"""
from __future__ import annotations

import json
import logging
import threading
import time
import uuid
from collections import deque
from dataclasses import asdict, dataclass, field
from pathlib import Path

from .. import clock
from ..pipeline import STEPS, Params, run as run_pipeline
from ..report import figures as figure_lib
from ..report import writer

log = logging.getLogger("recombiscan")

MAX_LOG_LINES = 2000


@dataclass
class Step:
    key: str
    label: str
    state: str = "pending"  # pending | running | done | skipped
    detail: str = ""
    seconds: float | None = None


@dataclass
class RunState:
    id: str
    name: str
    input_name: str
    status: str = "queued"  # queued | running | done | failed | cancelled
    created: float = field(default_factory=time.time)
    started: float | None = None
    finished: float | None = None
    error: str = ""
    params: dict = field(default_factory=dict)
    steps: list = field(default_factory=list)
    summary: dict = field(default_factory=dict)

    def as_dict(self) -> dict:
        out = asdict(self)
        out["elapsed"] = (
            (self.finished or time.time()) - self.started if self.started else 0.0
        )
        # the browser renders the clock times itself, from the epoch seconds
        # above, so they read the same whatever zone the engine runs in
        out["timezone"] = clock.describe(self.started or self.created)
        return out


class _LogCollector(logging.Handler):
    def __init__(self, sink: deque):
        super().__init__(level=logging.INFO)
        self.sink = sink
        self.setFormatter(
            clock.Formatter("%(asctime)s %(levelname)-5s %(message)s", "%H:%M:%S")
        )

    def emit(self, record):
        try:
            self.sink.append(
                {"level": record.levelname, "text": self.format(record)}
            )
        except Exception:
            pass


class RunManager:
    def __init__(self, root: Path):
        self.root = Path(root)
        self.root.mkdir(parents=True, exist_ok=True)
        self._lock = threading.Lock()
        self._states: dict[str, RunState] = {}
        self._logs: dict[str, deque] = {}
        self._results: dict[str, object] = {}
        self._active: str | None = None
        self._load_existing()

    # ------------------------------------------------------------ storage

    def _dir(self, run_id: str) -> Path:
        return self.root / run_id

    def _load_existing(self) -> None:
        for path in sorted(self.root.glob("*/state.json")):
            try:
                data = json.loads(path.read_text())
            except (OSError, ValueError):
                continue
            state = RunState(**{k: v for k, v in data.items() if k != "elapsed"})
            if state.status in {"queued", "running"}:
                state.status = "failed"
                state.error = "interrupted — the server stopped while it was running"
            self._states[state.id] = state

    def _save(self, state: RunState) -> None:
        try:
            (self._dir(state.id) / "state.json").write_text(
                json.dumps(state.as_dict(), indent=2)
            )
        except OSError:
            log.debug("could not save run state", exc_info=True)

    # --------------------------------------------------------------- api

    def create(self, input_name: str, data: bytes, name: str = "") -> RunState:
        run_id = clock.compact() + "-" + uuid.uuid4().hex[:4]
        folder = self._dir(run_id)
        (folder / "out").mkdir(parents=True, exist_ok=True)
        safe = Path(input_name).name or "input.fasta"
        (folder / safe).write_bytes(data)
        state = RunState(
            id=run_id,
            name=name or safe,
            input_name=safe,
            steps=[asdict(Step(k, label)) for k, label in STEPS],
        )
        with self._lock:
            self._states[run_id] = state
            self._logs[run_id] = deque(maxlen=MAX_LOG_LINES)
        self._save(state)
        return state

    def start(self, run_id: str, params: Params) -> RunState:
        with self._lock:
            state = self._states.get(run_id)
            if state is None:
                raise KeyError(run_id)
            if self._active and self._active != run_id:
                other = self._states[self._active]
                raise RuntimeError(
                    f"run {other.id} is still going; only one run at a time"
                )
            if state.status == "running":
                return state
            state.status = "running"
            state.started = time.time()
            state.params = params.as_dict()
            state.error = ""
            state.steps = [asdict(Step(k, label)) for k, label in STEPS]
            self._logs[run_id] = deque(maxlen=MAX_LOG_LINES)
            self._active = run_id
        self._save(state)
        threading.Thread(
            target=self._execute, args=(run_id, params), daemon=True
        ).start()
        return state

    def _set_step(self, run_id: str, key: str, state_name: str, detail: str) -> None:
        state = self._states[run_id]
        for step in state.steps:
            if step["key"] == key:
                step["state"] = state_name
                if detail:
                    step["detail"] = detail
                break

    def _execute(self, run_id: str, params: Params) -> None:
        state = self._states[run_id]
        folder = self._dir(run_id)
        outdir = folder / "out"
        collector = _LogCollector(self._logs[run_id])
        # the GUI is often the only consumer of the log, so make sure INFO
        # records actually reach the handler even when nothing called
        # logging.basicConfig
        previous_level = log.level
        if not log.isEnabledFor(logging.INFO):
            log.setLevel(logging.INFO)
        log.addHandler(collector)
        started = {}

        def progress(key: str, phase: str, detail: str) -> None:
            if phase == "running":
                # a step now reports its progress while it runs, and each of
                # those is another "running": keep the first start time
                started.setdefault(key, time.time())
            elif key in started:
                for step in state.steps:
                    if step["key"] == key:
                        step["seconds"] = round(time.time() - started[key], 1)
            self._set_step(run_id, key, phase, detail)

        try:
            result = run_pipeline(
                folder / state.input_name, outdir, params, progress=progress
            )
            writer.write_events_csv(
                outdir / "events.csv", result.reported, result.confirmations
            )
            writer.write_method_hits_csv(outdir / "method_hits.csv", result.per_method)
            writer.write_bed(outdir / "breakpoints.bed", result.reported)
            writer.write_run_json(outdir / "run.json", result)
            writer.write_html(outdir / "report.html", result)
            if result.confirmations:
                writer.write_trees(outdir, result.confirmations)
            self._write_figures(outdir, result)

            verdicts: dict[str, int] = {}
            for conf in result.confirmations.values():
                verdicts[conf.verdict] = verdicts.get(conf.verdict, 0) + 1
            state.summary = {
                "sequences": result.alignment.n,
                "columns": result.alignment.length,
                "tests": result.n_tests,
                "events": len(result.reported),
                "candidates": len(result.candidates),
                "excluded": len(result.qc.excluded),
                "phi_p": result.phi.get("p_value"),
                "tree_backend": result.tree_backend,
                "verdicts": verdicts,
            }
            with self._lock:
                self._results[run_id] = result
            state.status = "done"
        except BaseException as exc:  # noqa: BLE001 - surfaced to the user
            state.status = "failed"
            state.error = f"{type(exc).__name__}: {exc}"
            log.error("run %s failed: %s", run_id, exc, exc_info=True)
        finally:
            state.finished = time.time()
            log.removeHandler(collector)
            log.setLevel(previous_level)
            with self._lock:
                if self._active == run_id:
                    self._active = None
            self._save(state)

    def _write_figures(self, outdir: Path, result) -> None:
        """Save every figure as its own SVG, next to the report."""
        figdir = outdir / "figures"
        figdir.mkdir(parents=True, exist_ok=True)
        index: dict[str, list[str]] = {}
        for key, figs in figure_lib.all_figures(result).items():
            names = []
            for name, svg in figs.items():
                path = figdir / figure_lib.filename(key, name)
                path.write_text(figure_lib.standalone(svg, f"{key} — {name}"))
                names.append(path.name)
            index[key] = names
        (figdir / "index.json").write_text(json.dumps(index, indent=2))

    # ------------------------------------------------------------ reading

    def state(self, run_id: str) -> RunState | None:
        return self._states.get(run_id)

    def result(self, run_id: str):
        return self._results.get(run_id)

    def logs(self, run_id: str, offset: int = 0) -> tuple[list, int]:
        buffer = self._logs.get(run_id)
        if buffer is None:
            return [], 0
        lines = list(buffer)
        return lines[offset:], len(lines)

    def list(self) -> list[dict]:
        return [
            s.as_dict()
            for s in sorted(
                self._states.values(), key=lambda s: s.created, reverse=True
            )
        ]

    def outdir(self, run_id: str) -> Path:
        return self._dir(run_id) / "out"

    @property
    def active(self) -> str | None:
        return self._active
