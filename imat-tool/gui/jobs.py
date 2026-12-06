"""Server-side session and job state (survives browser refresh; shared by all tabs).

The GUI is a single-user local app, so there is one wizard session and at most one
active job per server process. Jobs run in a daemon thread; the thread only mutates
plain attributes under a lock and the UI polls them with timers, so no UI element is
ever touched from the worker thread.
"""
from __future__ import annotations

import itertools
import re
import threading
import time
import traceback
from collections import deque
from dataclasses import dataclass, field
from datetime import datetime
from pathlib import Path
from typing import Any, Callable

from gui.backend import RESULTS_ROOT, UPLOADS_ROOT, core

STAGES_BASELINE = ("prepare", "score", "imat", "statistics", "plots")
STAGES_TARGET = ("zeroing", "score", "imat", "statistics")
STAGE_NAMES = {"prepare": "Prepare expression", "score": "Score reactions", "imat": "iMAT",
               "statistics": "Statistics", "plots": "Plots", "zeroing": "Zero targets"}
STAGE_WEIGHTS = {"prepare": 6, "score": 8, "imat": 70, "statistics": 10, "plots": 6, "zeroing": 6}


@dataclass
class Session:
    """Everything the wizard needs; kept on the server so a refresh loses nothing."""
    folder: Path | None = None
    step: int = 1
    furthest: int = 1
    expression_path: Path | None = None
    expression_name: str | None = None
    expression_info: dict | None = None
    expression_error: str | None = None
    metadata_path: Path | None = None
    metadata_name: str | None = None
    metadata_info: dict | None = None
    metadata_error: str | None = None
    using_demo: bool = False
    control_label: str | None = None
    gurobi: dict | None = None
    solver_choice: str | None = None        # "GUROBI" | "GUROBI_LIC" | "GLPK" | "MOCK"
    license_path: str = ""
    license_status: dict | None = None
    reaction_filter: str = "raw"            # "raw" (recommended) | "bh"
    workers: int | None = None              # None = automatic
    step2: dict | None = None
    baseline: dict | None = None            # info dict returned by run_expression_only
    baseline_run: dict | None = None        # load_run(...) of the baseline
    targets_path: Path | None = None
    targets_name: str | None = None
    targets_info: dict | None = None
    targets_error: str | None = None
    target_result: dict | None = None
    target_run: dict | None = None
    source_run: str | None = None           # set when the wizard was continued from a history run
    version: int = 0

    def upload_folder(self) -> Path:
        if self.folder is None:
            self.folder = UPLOADS_ROOT / datetime.now().strftime("session_%Y%m%d-%H%M%S")
        self.folder.mkdir(parents=True, exist_ok=True)
        return self.folder

    def touch(self) -> None:
        self.version += 1

    @property
    def case_label(self) -> str | None:
        labels = (self.metadata_info or {}).get("labels") or []
        others = [label for label in labels if label != self.control_label]
        return others[0] if len(others) == 1 else None

    @property
    def solver(self) -> str | None:
        return "GUROBI" if self.solver_choice == "GUROBI_LIC" else self.solver_choice

    def data_ready(self) -> bool:
        return bool(self.expression_info and self.metadata_info and not self.metadata_info.get("problems"))

    def groups_ready(self) -> bool:
        return self.data_ready() and self.control_label is not None and self.case_label is not None

    def solver_ready(self) -> bool:
        if self.solver_choice == "GUROBI_LIC":
            return bool(self.license_status and self.license_status.get("license_works"))
        if self.solver_choice == "GUROBI":
            return bool(self.gurobi and self.gurobi.get("license_works"))
        return self.solver_choice in {"GLPK", "MOCK"}

    def reset_downstream(self, from_step: int) -> None:
        """Inputs changed: forget results that depended on them."""
        if from_step <= 1:
            self.control_label = None
        if from_step <= 3:
            self.step2 = None
            self.baseline = None
            self.baseline_run = None
            self.target_result = None
            self.target_run = None
        self.touch()


@dataclass
class Job:
    id: int
    kind: str                                 # "baseline" | "target"
    stages: tuple[str, ...]
    description: str
    status: str = "running"                   # running | done | failed | cancelled
    stage: str | None = None
    done: int = 0
    total: int = 0
    stage_done: set = field(default_factory=set)
    started: float = field(default_factory=time.time)
    finished: float | None = None
    error: str | None = None
    error_kind: str | None = None             # "input" | "internal"
    result: Any = None
    cancel: threading.Event = field(default_factory=threading.Event)
    lines: deque = field(default_factory=lambda: deque(maxlen=4000))
    seq: int = 0
    log_file: Path | None = None
    workers: int | None = None              # resolved count, parsed from the core's log

    @property
    def running(self) -> bool:
        return self.status == "running"

    @property
    def elapsed(self) -> float:
        return (self.finished or time.time()) - self.started

    def fraction(self) -> float:
        total_weight = sum(STAGE_WEIGHTS[s] for s in self.stages)
        value = sum(STAGE_WEIGHTS[s] for s in self.stages if s in self.stage_done and s != self.stage)
        if self.stage in self.stages and self.stage not in self.stage_done:
            part = self.done / self.total if self.total else 0.0
            value += STAGE_WEIGHTS[self.stage] * part
        elif self.stage in self.stage_done:
            value += STAGE_WEIGHTS[self.stage]
        return 1.0 if self.status == "done" else min(value / total_weight, 0.999)

    def stage_text(self) -> str:
        if self.status == "done":
            return "Finished"
        if self.stage is None:
            return "Starting"
        name = STAGE_NAMES.get(self.stage, self.stage)
        if self.stage == "imat" and self.total:
            return f"iMAT {self.done}/{self.total} samples"
        return name


# Solver license details never belong in a screen or a shared screenshot.
_SECRET = re.compile(r"(Set parameter (?:WLSAccessID|WLSSecret|LicenseID|WLSToken\w*|CSAPIAccessID|CSAPISecret)"
                     r"(?: to value)?)\s*.*$|((?:Academic|Named-user|WLS|Restricted)\s+license)\b.*$",
                     re.IGNORECASE)
# Third-party deprecation chatter that only confuses users (kept in the log file).
_NOISE = re.compile(r"UserWarning:\s*$|wrappers\.external_wrappers module will be deprecated|"
                    r"Available ModelObjectReader classes|reader can also be created using the get_model_reader|"
                    r"^\s*(?:\[part \d+\]\s*)?\s*warnings\.warn\($")
_WORKERS = re.compile(r"Starting (\d+) concurrent worker")


class JobManager:
    def __init__(self) -> None:
        self.lock = threading.Lock()
        self.current: Job | None = None
        self._ids = itertools.count(1)

    @property
    def busy(self) -> bool:
        return self.current is not None and self.current.running

    def start(self, kind: str, description: str, work: Callable[[Any], Any],
              on_done: Callable[[Job], None] | None = None) -> Job:
        with self.lock:
            if self.busy:
                raise RuntimeError("Another analysis is already running. Wait for it to finish or cancel it.")
            stages = STAGES_BASELINE if kind == "baseline" else STAGES_TARGET
            job = Job(id=next(self._ids), kind=kind, stages=stages, description=description)
            folder = SESSION.upload_folder()
            job.log_file = folder / f"job_{job.id:02d}_{kind}.log"
            self.current = job

        def log(line: str) -> None:
            text = str(line).rstrip("\n")
            with self.lock:
                for part in text.splitlines() or [""]:
                    part = _SECRET.sub(lambda m: (m.group(1) or m.group(2)) + " [hidden]", part)
                    stamp = time.strftime("%H:%M:%S")
                    try:
                        with job.log_file.open("a", encoding="utf-8") as stream:
                            stream.write(f"{stamp} {part}\n")
                    except OSError:
                        pass
                    if _NOISE.search(part):
                        continue
                    found = _WORKERS.search(part)
                    if found:
                        job.workers = int(found.group(1))
                    job.seq += 1
                    job.lines.append((job.seq, stamp, part))

        def progress(stage: str, done: int, total: int) -> None:
            with self.lock:
                if job.stage and job.stage != stage:
                    job.stage_done.add(job.stage)
                job.stage, job.done, job.total = stage, int(done), int(total)
                if total and done >= total:
                    job.stage_done.add(stage)

        ctx = core.RunContext(log=log, progress=progress, cancel=job.cancel, results_root=RESULTS_ROOT)

        def runner() -> None:
            try:
                job.result = work(ctx)
                if on_done is not None:  # before "done", so JOBS.busy stays True until the session has the results
                    on_done(job)
                with self.lock:
                    job.status = "done"
                    job.stage_done.update(job.stages)
            except core.Cancelled:
                with self.lock:
                    job.status = "cancelled"
                log("Run cancelled by user. Input files were not changed.")
            except core.InputError as exc:
                with self.lock:
                    job.status, job.error, job.error_kind = "failed", str(exc), "input"
                log(f"Stopped: {exc}")
            except Exception as exc:  # noqa: BLE001 - shown to the user, full trace in the log
                with self.lock:
                    job.status, job.error, job.error_kind = "failed", f"{type(exc).__name__}: {exc}", "internal"
                log("Stopped with an unexpected error:")
                log(traceback.format_exc())
            finally:
                with self.lock:
                    job.finished = time.time()
                SESSION.touch()

        log(f"Started: {description}")  # before the thread, so it is always the first log line
        threading.Thread(target=runner, name=f"imat-job-{job.id}", daemon=True).start()
        return job

    def of(self, kind: str) -> Job | None:
        """The current job if it is of this kind ("baseline" | "target")."""
        job = self.current
        return job if job is not None and job.kind == kind else None

    def cancel(self) -> None:
        with self.lock:
            if self.current is not None and self.current.running:
                self.current.cancel.set()

    def lines_since(self, seq: int) -> list[tuple[int, str, str]]:
        with self.lock:
            job = self.current
            if job is None:
                return []
            return [item for item in job.lines if item[0] > seq]


SESSION = Session()
JOBS = JobManager()
