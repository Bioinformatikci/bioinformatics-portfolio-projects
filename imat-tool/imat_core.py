"""Public core API shared by the terminal CLI and the GUI (see docs/core_api.md).

Only the standard library is imported at module import time. The analysis modules
(pandas, cobra, troppo, ...) are imported inside the functions that need them.
"""
from __future__ import annotations

import csv
from contextlib import contextmanager
import json
import os
import subprocess
import sys
import threading
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
from typing import Callable, Optional


from common import RESULTS, control_candidates, run_number  # RESULTS: <tool folder>/results or IMAT_HOME
SOLVERS = ("GUROBI", "GLPK", "MOCK")
RUN_KINDS = ("expression_only", "target_zeroed")
RUN_INFO = "run_info.json"


class Cancelled(RuntimeError):
    """The run was cancelled through RunContext.cancel."""


class InputError(ValueError):
    """A user-fixable input problem; the message is shown verbatim."""


@dataclass
class RunContext:
    log: Callable[[str], None] = print
    progress: Optional[Callable[[str, int, int], None]] = None
    cancel: Optional[threading.Event] = None
    results_root: Path = RESULTS

    def report(self, stage: str, done: int, total: int) -> None:
        if self.progress is not None:
            self.progress(stage, int(done), int(total))

    def cancelled(self) -> bool:
        return self.cancel is not None and self.cancel.is_set()

    def check_cancel(self) -> None:
        if self.cancelled():
            raise Cancelled("The run was cancelled.")


def ensure_context(ctx: RunContext | None) -> RunContext:
    return ctx if ctx is not None else RunContext()


def mock_allowed() -> bool:
    return os.environ.get("IMAT_ALLOW_MOCK", "").strip() == "1"


def check_solver(solver: str) -> str:
    value = str(solver).strip().upper()
    if value not in SOLVERS:
        raise InputError("Solver must be GUROBI or GLPK.")
    if value == "MOCK" and not mock_allowed():
        raise InputError("The MOCK solver is only available when IMAT_ALLOW_MOCK=1.")
    return value


# --------------------------------------------------------------------------- inspection

def inspect_expression(path) -> dict:
    """Validate an expression matrix without writing anything."""
    from expression_step import validate_expression
    checked = validate_expression(Path(path))
    preview_frame = checked["frame"].iloc[:5, :6]
    preview = [{str(key): _plain(value) for key, value in row.items()}
               for row in preview_frame.to_dict(orient="records")]
    return {"samples": checked["samples"], "genes": int(len(checked["frame"])),
            "protein_coding": int(len(checked["clean"])), "preview": preview}


def inspect_metadata(path, samples: list[str] | None = None) -> dict:
    """Read sample metadata and report every problem found (writes nothing)."""
    from expression_only_workflow import load_metadata_table, metadata_problems
    groups = load_metadata_table(Path(path))
    labels = [str(label) for label in groups.group.dropna().drop_duplicates().tolist()]
    counts = {label: int(groups.group.eq(label).sum()) for label in labels}
    candidates = control_candidates(labels)
    suggested = candidates[0] if len(candidates) == 1 else None
    problems = metadata_problems(groups, samples, suggested, require_control=False)
    return {"labels": labels, "counts": counts, "control_candidates": candidates,
            "suggested_control": suggested, "problems": problems}


def inspect_targets(path, step2: dict, metadata_path, control_label) -> dict:
    """Check a sample-gene target list against prepared expression and metadata."""
    import pandas as pd
    from expression_only_workflow import internal_groups, read_metadata
    from target_zeroing_workflow import check_targets
    mapped = pd.read_csv(step2["mapped_file"], sep="\t", index_col=0)
    groups = internal_groups(read_metadata(Path(metadata_path), mapped.columns.astype(str).tolist(),
                                           control_label))
    targets, problems = check_targets(Path(path), mapped, groups)
    samples = list(dict.fromkeys(targets.sample_id.astype(str))) if targets is not None else []
    return {"pairs": int(len(targets)) if targets is not None else 0, "samples": samples,
            "problems": problems}


def gurobi_status(license_path: Path | None = None, probe: bool = True) -> dict:
    """Report whether gurobipy is installed and (optionally) whether a license starts.

    probe=False never starts a Gurobi environment. With probe=True a short-lived
    subprocess starts and disposes one Env. When license_path is given and works,
    GRB_LICENSE_FILE is set in this process so later iMAT workers inherit it.
    """
    from bootstrap import gurobi_package_available
    package = gurobi_package_available()
    if license_path is not None and not Path(license_path).expanduser().is_file():
        return {"package": package, "license_works": False,
                "message": f"License file not found: {license_path}"}
    if not probe:
        return {"package": package, "license_works": None,
                "message": "Gurobi package is installed; license not checked." if package
                else "The Gurobi Python package is not installed."}
    if not package:
        return {"package": False, "license_works": False,
                "message": "The Gurobi Python package is not installed."}
    environment = dict(os.environ)
    if license_path is not None:
        environment["GRB_LICENSE_FILE"] = str(Path(license_path).expanduser().resolve())
    code = ("import gurobipy as gp\n"
            "e = gp.Env(empty=True)\ne.setParam('OutputFlag', 0)\n"
            "try:\n    e.start()\nfinally:\n    e.dispose()\n")
    try:
        result = subprocess.run([sys.executable, "-c", code], env=environment, timeout=120,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        works = result.returncode == 0
        detail = (result.stdout or "").strip().splitlines()[-1:] if not works else []
    except (OSError, subprocess.TimeoutExpired) as exc:
        works, detail = False, [str(exc)]
    if works and license_path is not None:
        os.environ["GRB_LICENSE_FILE"] = environment["GRB_LICENSE_FILE"]
    message = ("Gurobi is available and its license works." if works else
               "Gurobi could not start with the available license." + (f" ({detail[0]})" if detail else ""))
    return {"package": True, "license_works": works, "message": message}


# --------------------------------------------------------------------------- runs

def prepare_expression(path, ctx: RunContext | None = None) -> dict:
    """Step 2: protein-coding filter, cutoffs and Human-GEM mapping (writes results/step2/run_NNN)."""
    from expression_step import process_expression
    ctx = ensure_context(ctx)
    ctx.check_cancel()
    ctx.report("prepare", 0, 1)
    output, info = process_expression(Path(path), Path(ctx.results_root))
    info = dict(info, output=output)
    ctx.report("prepare", 1, 1)
    return info


def run_expression_only(step2: dict, metadata_path, solver: str, control_label: str | None,
                        ctx: RunContext | None = None, reaction_filter: str = "raw",
                        workers: int | None = None) -> dict:
    """reaction_filter: "raw" (default, recommended) or "bh" (optional, not recommended).
    workers: 1 or 2 iMAT worker processes; None = env IMAT_WORKERS, else 2 if >= ~12 GB RAM free."""
    from expression_only_workflow import run_expression_only as run
    ctx = ensure_context(ctx)
    solver = check_solver(solver)
    with results_lock(ctx.results_root):
        return run(step2, Path(metadata_path), solver, control_label, ctx, reaction_filter, workers)[1]


def run_target_zeroing(step2: dict, metadata_path, baseline_info: dict, targets_path,
                       ctx: RunContext | None = None, reaction_filter: str | None = None,
                       workers: int | None = None) -> dict:
    """reaction_filter=None uses the baseline run's filter."""
    from target_zeroing_workflow import run_target_zeroing as run
    ctx = ensure_context(ctx)
    baseline = dict(baseline_info)
    if "output" not in baseline and "path" in baseline:
        baseline["output"] = baseline["path"]
    baseline["solver"] = check_solver(baseline["solver"])
    with results_lock(ctx.results_root):
        output, metrics = run(step2, Path(metadata_path), baseline, Path(targets_path), ctx, reaction_filter, workers)
    return dict(metrics, output=output, summary=output / "summary.txt")


# --------------------------------------------------------------------------- run manifest

HEARTBEAT_SECONDS = 30
_run_info_lock = threading.Lock()


def write_run_info(output: Path, **fields) -> None:
    """Create or update <run>/run_info.json atomically (always refreshes "updated").

    While status is "running" the file also holds pid and host, so a run whose
    process died can later be reported as "interrupted".
    """
    from run_guard import HOST
    with _run_info_lock:
        path = Path(output) / RUN_INFO
        data = {}
        if path.is_file():
            try:
                data = json.loads(path.read_text(encoding="utf-8"))
            except (OSError, ValueError):
                data = {}
        if "created" not in data:
            data["created"] = datetime.now().isoformat(timespec="seconds")
        data.update({key: (str(value) if isinstance(value, Path) else value) for key, value in fields.items()})
        if fields.get("status") == "running":
            data.update(pid=os.getpid(), host=HOST)
        data["updated"] = datetime.now().isoformat(timespec="seconds")
        temporary = path.with_suffix(".json.tmp")
        temporary.write_text(json.dumps(data, indent=2, default=str), encoding="utf-8")
        temporary.replace(path)


@contextmanager
def heartbeat(output: Path, seconds: float | None = None):
    """Refresh run_info.json "updated" every HEARTBEAT_SECONDS while a run is active."""
    stop = threading.Event()

    def beat() -> None:
        while not stop.wait(HEARTBEAT_SECONDS if seconds is None else seconds):
            try:
                write_run_info(output)
            except OSError:
                pass
    thread = threading.Thread(target=beat, daemon=True, name="imat-heartbeat")
    thread.start()
    try:
        yield
    finally:
        stop.set()
        thread.join(timeout=5)


def tracked(output: Path, work: Callable[[], dict]) -> dict:
    """Run work() with a heartbeat; record status complete, cancelled or failed in run_info.json."""
    try:
        with heartbeat(output):
            result = work()
    except BaseException as exc:
        write_run_info(output, status="cancelled" if isinstance(exc, (Cancelled, KeyboardInterrupt)) else "failed",
                       error=str(exc))
        raise
    write_run_info(output, status="complete")
    return result


def results_lock(results_root):
    """Single-instance guard for one results folder; raises InputError if another live run holds it."""
    from run_guard import LockHeld, ResultsLock
    lock = ResultsLock(Path(results_root))
    try:
        return lock.acquire()
    except LockHeld as held:
        owner = f" (pid {held.pid})" if held.pid else ""
        raise InputError(f"Another analysis is already running in this results folder{owner}. "
                         "Wait for it to finish or cancel it, then try again.") from None


def _plain(value):
    try:
        return value.item()
    except AttributeError:
        return value


def _read_analysis(path: Path) -> dict | None:
    if not path.is_file():
        return None
    with path.open(encoding="utf-8", errors="replace", newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    if not rows:
        return None
    result = {}
    for key, value in rows[0].items():
        try:
            number = float(value)
            result[key] = int(number) if number.is_integer() and "." not in value else number
        except (TypeError, ValueError):
            result[key] = value
    return result


TABLES = {
    "sample_groups": "sample_groups.tsv",
    "sample_summary": "sample_summary.tsv",
    "matrix": "reaction_activity_matrix.tsv",
    "reaction_scores": "reaction_scores.tsv",
    "fisher": "statistics/fisher_all_reactions.tsv",
    "reporter": "reporter/reporter_like_all_pathways.tsv",
    "analysis_summary": "analysis_summary.tsv",
    "targets_used": "targets_used.tsv",
    "zeroing_audit": "zeroing_audit.tsv",
    "zeroing_qc": "zeroing_qc.tsv",
    "sample_reaction_changes": "sample_reaction_changes.tsv",
    "expression_after_zeroing": "human_gem_expression_after_zeroing.tsv",
}


FIGURE_ORDER = ("active_reactions.png", "active_reactions_before_after.png", "reaction_changes.png",
                "fisher_reactions.png", "reporter_pathways.png")


def _figures(path: Path) -> list[Path]:
    """PNG figures of a run in reading order (known names first, then any others by name)."""
    folder = path / "figures"
    if not folder.is_dir():
        return []
    found = sorted(folder.glob("*.png"))
    rank = {name: number for number, name in enumerate(FIGURE_ORDER)}
    return sorted(found, key=lambda figure: (rank.get(figure.name, len(rank)), figure.name))


def _describe_run(path: Path, with_tables: bool = False) -> dict:
    path = Path(path)
    kind = path.parent.name
    info = {}
    if (path / RUN_INFO).is_file():
        try:
            info = json.loads((path / RUN_INFO).read_text(encoding="utf-8"))
        except (OSError, ValueError):
            info = {}
        if not isinstance(info, dict):
            info = {}
    summary = path / "summary.txt"
    analysis = _read_analysis(path / "analysis_summary.tsv")
    created = info.get("created") or datetime.fromtimestamp(path.stat().st_mtime).isoformat(timespec="seconds")
    complete = summary.is_file() and info.get("status", "complete") == "complete"
    entry = {
        "kind": kind, "path": path, "created": created, "complete": complete,
        "summary_text": summary.read_text(encoding="utf-8", errors="replace") if summary.is_file() else None,
        "analysis": analysis,
        "figures": _figures(path),
        "case_label": info.get("case_label") or (analysis or {}).get("case_group"),
        "control_label": info.get("control_label") or (analysis or {}).get("control_group"),
        "solver": info.get("solver") or (analysis or {}).get("solver"),
        "status": _run_status(info, summary.is_file()),
        "updated": info.get("updated"),
        "reaction_filter": info.get("reaction_filter") or (analysis or {}).get("reaction_filter") or "raw",
    }
    for key in ("step2", "metadata_path", "targets_path", "baseline"):
        if key in info:
            entry[key] = info[key]
    if with_tables:
        entry["tables"] = {name: path / relative for name, relative in TABLES.items()
                           if (path / relative).is_file()}
    return entry


def _run_status(info: dict, has_summary: bool) -> str:
    """Recorded status; a "running" run whose process is gone (same host) is "interrupted"."""
    from run_guard import HOST, pid_alive
    status = info.get("status", "complete" if has_summary else "incomplete")
    if status == "running" and info.get("host") == HOST and pid_alive(info.get("pid")) is False:
        return "interrupted"
    return status


def _unreadable_run(path: Path, error: Exception) -> dict:
    return {"kind": path.parent.name, "path": path, "created": "", "complete": False, "summary_text": None,
            "analysis": None, "figures": [], "case_label": None, "control_label": None, "solver": None,
            "status": "unreadable", "reaction_filter": None, "updated": None, "error": str(error)}


def list_runs(results_root=None) -> list[dict]:
    """All expression-only and target-zeroed runs under results_root, newest first.

    A run folder that cannot be read is listed with status "unreadable" (or skipped
    if it vanished meanwhile); it never breaks the whole list.
    """
    root = Path(results_root) if results_root is not None else RESULTS
    runs = []
    for kind in RUN_KINDS:
        folder = root / kind
        try:
            candidates = [path for path in folder.glob("run_*") if path.is_dir()] if folder.is_dir() else []
        except OSError:
            continue
        for path in candidates:
            try:
                runs.append(_describe_run(path))
            except FileNotFoundError:
                continue  # removed while listing
            except Exception as exc:  # noqa: BLE001 - one bad run must not hide the others
                runs.append(_unreadable_run(path, exc))
    return sorted(runs, key=lambda run: (str(run["created"]), run["kind"] == "target_zeroed",
                                         run_number(run["path"])), reverse=True)


def load_run(path) -> dict:
    path = Path(path)
    if not path.is_dir():
        raise InputError(f"Run folder not found: {path}")
    try:
        return _describe_run(path, with_tables=True)
    except FileNotFoundError as exc:
        raise InputError(f"Run folder not found: {path}") from exc
    except Exception as exc:  # noqa: BLE001
        raise InputError(f"Run folder could not be read: {path} ({exc})") from exc


# --------------------------------------------------------------------------- figures only

def regenerate_figures(run_path, ctx: RunContext | None = None) -> list[Path]:
    """Redraw a finished run's figures from its saved tables (no iMAT, no statistics).

    Reads only: sample_summary.tsv / sample_groups.tsv / sample_reaction_changes.tsv,
    statistics/fisher_all_reactions.tsv, statistics/fisher_for_reporter.tsv,
    reporter/reporter_like_all_pathways.tsv, run_info.json and analysis_summary.tsv.
    Writes only figures/*.png. Returns the figure paths in reading order.
    """
    import pandas as pd
    import plots
    ctx = ensure_context(ctx)
    path = Path(run_path)
    entry = load_run(path)
    if entry["kind"] not in RUN_KINDS:
        raise InputError(f"Not an expression_only or target_zeroed run folder: {path}")
    case_label, control_label = entry.get("case_label"), entry.get("control_label")
    if not case_label or not control_label:
        raise InputError(f"Group labels are unknown for {path} (run_info.json / analysis_summary.tsv missing).")
    case_label, control_label = str(case_label), str(control_label)
    reaction_filter = entry.get("reaction_filter") or "raw"
    needed = ["statistics/fisher_all_reactions.tsv", "statistics/fisher_for_reporter.tsv",
              "reporter/reporter_like_all_pathways.tsv", "sample_groups.tsv"]
    needed += ["sample_summary.tsv"] if entry["kind"] == "expression_only" else ["sample_reaction_changes.tsv"]
    missing = [name for name in needed if not (path / name).is_file()]
    if missing:
        raise InputError(f"Cannot redraw figures; missing tables in {path}: {', '.join(missing)}")

    def internal(frame: pd.DataFrame) -> pd.DataFrame:
        frame = frame.copy()
        frame["sample_id"] = frame.sample_id.astype(str)
        frame["group"] = ["control" if str(label) == control_label else "case" for label in frame.group]
        return frame

    fisher = pd.read_csv(path / "statistics" / "fisher_all_reactions.tsv", sep="\t")
    if "case_minus_control_activity" not in fisher.columns and "ad_minus_control_activity" in fisher.columns:
        fisher["case_minus_control_activity"] = fisher["ad_minus_control_activity"]
    reporter = pd.read_csv(path / "reporter" / "reporter_like_all_pathways.tsv", sep="\t")
    from expression_only_workflow import reporter_input_count
    input_reactions = reporter_input_count(path)
    report = lambda done, total: ctx.report("plots", done, total)  # noqa: E731
    if entry["kind"] == "expression_only":
        summary = internal(pd.read_csv(path / "sample_summary.tsv", sep="\t", dtype={"sample_id": str}))
        plots.draw_expression_figures(path / "figures", summary, fisher, reporter, input_reactions,
                                      case_label, control_label, reaction_filter, report)
        names = plots.EXPRESSION_FIGURES
    else:
        changes = pd.read_csv(path / "sample_reaction_changes.tsv", sep="\t", dtype={"sample_id": str})
        groups = internal(pd.read_csv(path / "sample_groups.tsv", sep="\t", dtype={"sample_id": str}))
        plots.draw_zeroed_figures(path / "figures", changes, groups, fisher, reporter, input_reactions,
                                  case_label, control_label, reaction_filter, report)
        names = plots.ZEROED_FIGURES
    ctx.log(f"Redrew {len(names)} figures in {path / 'figures'}")
    return _figures(path)


def _main(argv: list[str] | None = None) -> int:
    import argparse
    parser = argparse.ArgumentParser(prog="python -m imat_core", description="imat_core utilities")
    commands = parser.add_subparsers(dest="command", required=True)
    redraw = commands.add_parser("regenerate-figures", help="redraw figures of finished runs from saved tables")
    redraw.add_argument("runs", nargs="+", type=Path, help="run folders (expression_only/run_NNN, target_zeroed/run_NNN)")
    args = parser.parse_args(argv)
    import imat_core as core  # the importable module, not __main__ (shared exception classes)
    for run in args.runs:
        try:
            for figure in core.regenerate_figures(run):
                print(figure)
        except core.InputError as exc:
            print(f"error: {exc}", file=sys.stderr)
            return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(_main())
