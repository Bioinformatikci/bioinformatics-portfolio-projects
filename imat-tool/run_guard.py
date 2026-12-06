"""Process safety for analysis runs (standard library only, Linux).

- Worker subprocesses die with their parent: PR_SET_PDEATHSIG(SIGTERM), plus an
  atexit / SIGTERM handler in the parent that terminates every registered worker.
- One analysis at a time per results folder: an flock on <results_root>/.imat_run.lock.
  The OS releases it when the holder dies, so stale lock files are reused, never trusted.
"""
from __future__ import annotations

import atexit
import ctypes
import fcntl
import os
import signal
import socket
import subprocess
import threading
from pathlib import Path

LOCK_NAME = ".imat_run.lock"
HOST = socket.gethostname()

_workers: set[subprocess.Popen] = set()
_workers_lock = threading.Lock()
_handlers_installed = False


# --------------------------------------------------------------------------- workers

def worker_preexec():
    """preexec_fn for worker Popen calls (None if prctl is unavailable).

    prctl is looked up here, in the parent: the child runs between fork and exec while other
    threads of the GUI may hold the import lock, so it must not import or load anything.
    """
    try:
        prctl = ctypes.CDLL(None, use_errno=True).prctl
    except (OSError, AttributeError):
        return None

    def set_parent_death_signal() -> None:
        prctl(1, signal.SIGTERM, 0, 0, 0)  # PR_SET_PDEATHSIG = 1

    return set_parent_death_signal


def terminate_workers(timeout: float = 15.0, processes=None) -> None:
    """Terminate (then kill) the given workers, by default every registered one, that still run."""
    with _workers_lock:
        processes = list(_workers if processes is None else processes)
    for process in processes:
        if process.poll() is None:
            try:
                process.terminate()
            except OSError:
                pass
    for process in processes:
        try:
            process.wait(timeout=timeout)
        except subprocess.TimeoutExpired:
            process.kill()
            process.wait()
        except OSError:
            pass
        unregister_worker(process)


def _on_sigterm(_signum, _frame) -> None:
    terminate_workers(timeout=5.0)
    signal.signal(signal.SIGTERM, signal.SIG_DFL)
    os.kill(os.getpid(), signal.SIGTERM)


def _install_handlers() -> None:
    global _handlers_installed
    if _handlers_installed:
        return
    _handlers_installed = True
    atexit.register(terminate_workers, 5.0)
    if threading.current_thread() is threading.main_thread():
        try:
            if signal.getsignal(signal.SIGTERM) in (signal.SIG_DFL, None):
                signal.signal(signal.SIGTERM, _on_sigterm)
        except (ValueError, OSError):
            pass


def register_worker(process: subprocess.Popen) -> None:
    _install_handlers()
    with _workers_lock:
        _workers.add(process)


def unregister_worker(process: subprocess.Popen) -> None:
    with _workers_lock:
        _workers.discard(process)


# --------------------------------------------------------------------------- liveness

def pid_alive(pid: int | None) -> bool | None:
    """True/False when it can be told, None when unknown."""
    if not pid or pid <= 0:
        return False
    try:
        os.kill(int(pid), 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        return True
    except OSError:
        return None
    try:  # a zombie child of ours is not "alive"
        state = Path(f"/proc/{int(pid)}/stat").read_text().rsplit(")", 1)[1].split()[0]
        return state != "Z"
    except (OSError, IndexError):
        return True


# --------------------------------------------------------------------------- lock

class LockHeld(RuntimeError):
    def __init__(self, pid: int | None):
        super().__init__(f"lock held by pid {pid}")
        self.pid = pid


def _read_owner(path: Path) -> int | None:
    try:
        return int(path.read_text(encoding="utf-8").split()[0])
    except (OSError, ValueError, IndexError):
        return None


class ResultsLock:
    """Exclusive, non-blocking lock for one results folder (context manager)."""

    def __init__(self, results_root: Path):
        self.path = Path(results_root) / LOCK_NAME
        self._handle = None

    def acquire(self) -> "ResultsLock":
        """Take the lock. The owner deletes the file on release, so after locking we check that
        the path still names the file we locked (another owner may have just released and
        removed it); if not, we retry on the new file."""
        self.path.parent.mkdir(parents=True, exist_ok=True)
        for _ in range(20):
            if self._try_acquire():
                return self
        raise LockHeld(_read_owner(self.path))

    def _same_file(self, handle) -> bool:
        try:
            current = os.stat(self.path)
        except FileNotFoundError:
            return False
        opened = os.fstat(handle.fileno())
        return (current.st_dev, current.st_ino) == (opened.st_dev, opened.st_ino)

    def _try_acquire(self) -> bool:
        handle = open(self.path, "a+", encoding="utf-8")
        try:
            fcntl.flock(handle.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError as exc:
            handle.close()
            raise LockHeld(_read_owner(self.path)) from exc
        if not self._same_file(handle):
            handle.close()  # the file we locked was released and removed meanwhile; retry
            return False
        handle.seek(0)
        handle.truncate()
        handle.write(f"{os.getpid()} {HOST}\n")
        handle.flush()
        self._handle = handle
        return True

    def release(self) -> None:
        if self._handle is None:
            return
        # Remove the file while still holding the lock (only if it is still ours), then unlock;
        # a waiter that locked the old file notices the path changed and retries.
        try:
            if self._same_file(self._handle):
                self.path.unlink()
        except OSError:
            pass
        try:
            fcntl.flock(self._handle.fileno(), fcntl.LOCK_UN)
        except OSError:
            pass
        self._handle.close()
        self._handle = None

    def __enter__(self) -> "ResultsLock":
        return self if self._handle is not None else self.acquire()

    def __exit__(self, *exc) -> None:
        self.release()
