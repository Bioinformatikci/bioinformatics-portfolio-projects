"""Run bookkeeping and process safety: lock, interrupted runs, robust listing, worker cleanup."""
from __future__ import annotations

import json
import os
import signal
import subprocess
import sys
import time
from pathlib import Path

import pandas as pd
import pytest

import imat_core
import run_guard
from conftest import DATA, ROOT

LINUX = sys.platform.startswith("linux")


def dead_pid() -> int:
    process = subprocess.Popen([sys.executable, "-c", "pass"])
    process.wait()
    return process.pid


def wait_until(predicate, seconds: float = 10.0) -> bool:
    deadline = time.monotonic() + seconds
    while time.monotonic() < deadline:
        if predicate():
            return True
        time.sleep(0.1)
    return predicate()


def make_run(root: Path, kind: str, number: int, info: dict | None = None, summary: bytes | None = None) -> Path:
    path = root / kind / f"run_{number:03d}"
    path.mkdir(parents=True)
    if info is not None:
        (path / "run_info.json").write_text(json.dumps(info), encoding="utf-8")
    if summary is not None:
        (path / "summary.txt").write_bytes(summary)
    return path


def test_interrupted_and_running_status(tmp_path):
    host = run_guard.HOST
    make_run(tmp_path, "expression_only", 1, {"status": "running", "pid": dead_pid(), "host": host,
                                              "created": "2026-01-01T00:00:01"})
    make_run(tmp_path, "expression_only", 2, {"status": "running", "pid": os.getpid(), "host": host,
                                              "created": "2026-01-01T00:00:02"})
    make_run(tmp_path, "expression_only", 3, {"status": "running", "pid": dead_pid(), "host": "elsewhere",
                                              "created": "2026-01-01T00:00:03"})
    statuses = {entry["path"].name: entry["status"] for entry in imat_core.list_runs(tmp_path)}
    assert statuses == {"run_001": "interrupted", "run_002": "running", "run_003": "running"}
    entry = imat_core.load_run(tmp_path / "expression_only" / "run_001")
    assert entry["status"] == "interrupted" and entry["complete"] is False


def test_bad_runs_never_break_the_list(tmp_path):
    make_run(tmp_path, "expression_only", 1, {"status": "complete", "created": "2026-01-01T00:00:01"},
             summary="fine ✓".encode())
    make_run(tmp_path, "expression_only", 2, None, summary=b"\xff\xfe bad \xc3 bytes")
    broken = make_run(tmp_path, "target_zeroed", 1)
    (broken / "run_info.json").write_text("[1, 2", encoding="utf-8")
    (broken / "analysis_summary.tsv").write_bytes(b"case_group\tsolver\n\xff\xfe\tMOCK\n")
    weird = make_run(tmp_path, "target_zeroed", 2)
    (weird / "run_info.json").write_text("[1, 2]", encoding="utf-8")
    runs = imat_core.list_runs(tmp_path)
    assert len(runs) == 4
    by_name = {(entry["kind"], entry["path"].name): entry for entry in runs}
    assert "bad" in by_name[("expression_only", "run_002")]["summary_text"]
    assert by_name[("target_zeroed", "run_001")]["analysis"]["solver"] == "MOCK"


def test_list_skips_unreadable_entries(tmp_path, monkeypatch):
    make_run(tmp_path, "expression_only", 1, {"status": "complete", "created": "2026-01-01T00:00:01"})
    make_run(tmp_path, "expression_only", 2, {"status": "complete", "created": "2026-01-01T00:00:02"})
    original = imat_core._describe_run

    def flaky(path, with_tables=False):
        if path.name == "run_002":
            raise PermissionError("denied")
        return original(path, with_tables)

    monkeypatch.setattr(imat_core, "_describe_run", flaky)
    runs = imat_core.list_runs(tmp_path)
    assert [entry["status"] for entry in runs] == ["complete", "unreadable"]  # unknown date sorts last
    assert "denied" in runs[1]["error"]
    with pytest.raises(imat_core.InputError, match="could not be read"):
        imat_core.load_run(tmp_path / "expression_only" / "run_002")


def test_lock_in_same_process(tmp_path, monkeypatch):
    monkeypatch.setenv("IMAT_ALLOW_MOCK", "1")
    with run_guard.ResultsLock(tmp_path):
        ctx = imat_core.RunContext(log=lambda line: None, results_root=tmp_path)
        with pytest.raises(imat_core.InputError, match=rf"already running in this results folder \(pid {os.getpid()}\)"):
            imat_core.run_expression_only({}, "x", "MOCK", None, ctx)
        with pytest.raises(imat_core.InputError, match="already running"):
            imat_core.run_target_zeroing({}, "x", {"solver": "MOCK", "control_label": "c"}, "t", ctx)
    run_guard.ResultsLock(tmp_path).acquire().release()  # free again


def test_lock_held_by_other_process_and_stale_lock(tmp_path):
    code = ("import sys, time; sys.path.insert(0, sys.argv[1]); import run_guard; "
            "lock = run_guard.ResultsLock(sys.argv[2]).acquire(); print('locked', flush=True); time.sleep(60)")
    holder = subprocess.Popen([sys.executable, "-B", "-c", code, str(ROOT), str(tmp_path)],
                              stdout=subprocess.PIPE, text=True)
    try:
        assert holder.stdout.readline().strip() == "locked"
        with pytest.raises(imat_core.InputError, match=rf"\(pid {holder.pid}\)"):
            imat_core.results_lock(tmp_path)
    finally:
        holder.kill()
        holder.wait()
    assert (tmp_path / run_guard.LOCK_NAME).exists()  # stale file left behind by the killed holder
    lock = imat_core.results_lock(tmp_path)  # ... is reused, not trusted
    assert (tmp_path / run_guard.LOCK_NAME).read_text().split()[0] == str(os.getpid())
    lock.release()


def test_terminate_workers():
    process = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(60)"],
                               preexec_fn=run_guard.worker_preexec())
    run_guard.register_worker(process)
    run_guard.terminate_workers(timeout=5)
    assert process.poll() is not None
    assert process not in run_guard._workers


@pytest.mark.skipif(not LINUX, reason="PR_SET_PDEATHSIG is Linux-only")
def test_worker_dies_with_parent(tmp_path):
    code = ("import subprocess, sys, time; sys.path.insert(0, sys.argv[1]); import run_guard; "
            "child = subprocess.Popen([sys.executable, '-c', 'import time; time.sleep(60)'], "
            "preexec_fn=run_guard.worker_preexec()); print(child.pid, flush=True); time.sleep(60)")
    parent = subprocess.Popen([sys.executable, "-B", "-c", code, str(ROOT)], stdout=subprocess.PIPE, text=True)
    child_pid = int(parent.stdout.readline())
    assert run_guard.pid_alive(child_pid)
    parent.send_signal(signal.SIGKILL)
    parent.wait()
    assert wait_until(lambda: run_guard.pid_alive(child_pid) is False), "worker outlived its parent"


@pytest.mark.slow
def test_mock_run_single_worker_bookkeeping(tmp_path, monkeypatch):
    """1 control + 1 case MOCK run with workers=1: run_info fields, lock released afterwards."""
    monkeypatch.setenv("IMAT_ALLOW_MOCK", "1")
    events = []
    ctx = imat_core.RunContext(log=lambda line: None, progress=lambda *event: events.append(event),
                               results_root=tmp_path)
    step2 = imat_core.prepare_expression(DATA / "expression_1_control_1_ad.tsv.gz", ctx)
    info = imat_core.run_expression_only(step2, DATA / "metadata_1_control_1_ad.tsv", "MOCK", "control", ctx,
                                         workers=1)
    assert info["workers"] == 1 and ("imat", 2, 2) in events
    run_info = json.loads((Path(info["output"]) / "run_info.json").read_text())
    assert run_info["status"] == "complete" and run_info["pid"] == os.getpid()
    assert run_info["host"] == run_guard.HOST and run_info["updated"] >= run_info["created"]
    assert imat_core.list_runs(tmp_path)[0]["status"] == "complete"
    imat_core.results_lock(tmp_path).release()  # the run released its lock
    matrix = pd.read_csv(Path(info["output"]) / "reaction_activity_matrix.tsv", sep="\t", index_col=0)
    assert matrix.shape == (13070, 2)
    assert not run_guard._workers


def test_heartbeat_refreshes_updated(tmp_path, monkeypatch):
    imat_core.write_run_info(tmp_path, status="running")
    first = json.loads((tmp_path / "run_info.json").read_text())
    assert first["pid"] == os.getpid() and first["host"] == run_guard.HOST
    with imat_core.heartbeat(tmp_path, seconds=0.05):
        assert wait_until(lambda: json.loads((tmp_path / "run_info.json").read_text())["updated"] != first["updated"],
                          3.5)
    assert json.loads((tmp_path / "run_info.json").read_text())["status"] == "running"


def test_lock_file_removed_on_clean_release(tmp_path):
    lock_file = tmp_path / run_guard.LOCK_NAME
    with run_guard.ResultsLock(tmp_path):
        assert lock_file.read_text().split()[0] == str(os.getpid())
    assert not lock_file.exists()
    lock = imat_core.results_lock(tmp_path)
    lock.release()
    assert not lock_file.exists()
    run_guard.ResultsLock(tmp_path).release()  # releasing an unacquired lock is a no-op


def test_lock_file_recreated_after_external_removal(tmp_path):
    """If the file vanishes while held, a new owner gets a fresh file; the old owner must not delete it."""
    first = run_guard.ResultsLock(tmp_path).acquire()
    (tmp_path / run_guard.LOCK_NAME).unlink()
    second = run_guard.ResultsLock(tmp_path).acquire()  # new inode -> lockable
    first.release()
    assert (tmp_path / run_guard.LOCK_NAME).exists()  # not removed by the old owner
    with pytest.raises(run_guard.LockHeld):
        run_guard.ResultsLock(tmp_path).acquire()
    second.release()
    assert not (tmp_path / run_guard.LOCK_NAME).exists()
