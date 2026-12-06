"""First-run Python setup and solver discovery; only standard-library imports.

Every entry script (imat_gui.py, patient_specific_imat_run.py) calls
ensure_environment(entry=...) first. It works under any Python 3 so that a clear
message can be printed, but the private environment itself is always Python 3.10:

1. If <folder>/.venv exists and works, restart the entry script inside it.
2. Otherwise (Python 3.10 required) create .venv, then restart inside it.
3. Inside .venv: if a pinned package is missing or has another version, run
   pip install -r requirements.txt -c constraints.txt once and restart again.
"""
from __future__ import annotations

import importlib
import importlib.metadata
import os
import re
import shutil
import subprocess
import sys
import venv
from pathlib import Path


ROOT = Path(__file__).resolve().parent
ENVIRONMENT = ROOT / ".venv"
PYTHON = ENVIRONMENT / "bin" / "python"
REQUIREMENTS = ROOT / "requirements.txt"
CONSTRAINTS = ROOT / "constraints.txt"
DEFAULT_ENTRY = ROOT / "patient_specific_imat_run.py"
GUROBI_VERSION = "11.0.3"
# AppImage / other frozen builds: Python and all packages (incl. gurobipy) are bundled and
# the install folder is read-only, so no .venv and never pip.
FROZEN = os.environ.get("IMAT_FROZEN") == "1"

PYTHON_HELP = """\
Python 3.10 is required (found Python {found} at {exe}).

Install Python 3.10, then start the tool again:
  Fedora:          sudo dnf install python3.10
  Ubuntu:          sudo add-apt-repository ppa:deadsnakes/ppa
                   sudo apt update && sudo apt install python3.10 python3.10-venv
  Debian:          install python3.10 from your release or use uv (below)
  Any Linux:       uv python install 3.10   (uv: https://docs.astral.sh/uv/)
                   pyenv install 3.10       (then: pyenv shell 3.10)
                   micromamba create -n py310 python=3.10

If Python 3.10 is installed somewhere unusual, start the tool with it directly:
  /path/to/python3.10 imat_gui.py
"""


def _normalize(name: str) -> str:
    return re.sub(r"[-_.]+", "-", name).lower()


def _read_pins(path: Path) -> dict[str, str]:
    versions: dict[str, str] = {}
    if not path.is_file():
        return versions
    for raw in path.read_text(encoding="utf-8").splitlines():
        line = raw.split("#", 1)[0].strip()
        if line and "==" in line:
            name, version = line.split("==", 1)
            versions[name.strip()] = version.split(";", 1)[0].strip()
    return versions


def required_packages() -> dict[str, str]:
    return _read_pins(REQUIREMENTS)


def installed_versions() -> dict[str, str]:
    versions = {}
    for dist in importlib.metadata.distributions():
        name = dist.metadata["Name"]
        if name:
            versions[_normalize(name)] = dist.version
    return versions


def missing_packages() -> list[str]:
    """Pinned packages that are absent or have another version.

    Every requirements.txt pin must be installed. A constraints.txt pin is only
    checked when that package is installed (some are optional on some platforms).
    """
    installed = installed_versions()
    missing = []
    for name, expected in required_packages().items():
        if installed.get(_normalize(name)) != expected:
            missing.append(f"{name}=={expected}")
    for name, expected in _read_pins(CONSTRAINTS).items():
        found = installed.get(_normalize(name))
        if found is not None and found != expected:
            missing.append(f"{name}=={expected} (installed {found})")
    return missing


def _venv_works() -> bool:
    if not PYTHON.is_file():
        return False
    try:
        probe = subprocess.run([str(PYTHON), "-c", "import sys; sys.exit(sys.version_info[:2] != (3, 10))"],
                               stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=60)
    except (OSError, subprocess.TimeoutExpired):
        return False
    return probe.returncode == 0


def _inside_environment() -> bool:
    return Path(sys.prefix).resolve() == ENVIRONMENT.resolve()


def _restart(entry: Path) -> None:
    """Replace this process with <.venv python> <entry> <original arguments>."""
    os.execv(str(PYTHON), [str(PYTHON), str(entry), *sys.argv[1:]])


def _pip_install(*args: str) -> None:
    command = [str(PYTHON), "-m", "pip", "install", "--disable-pip-version-check", *args]
    subprocess.run(command, check=True)


def ensure_environment(entry: str | Path | None = None) -> None:
    """Create the private .venv, install the pinned packages, then run `entry` inside it.

    `entry` is the script to (re)start inside .venv; default: the terminal tool.
    """
    if FROZEN:
        return
    entry = Path(entry).resolve() if entry else DEFAULT_ENTRY
    if not _inside_environment():
        if not _venv_works():
            if sys.version_info[:2] != (3, 10):
                raise SystemExit(PYTHON_HELP.format(found=".".join(map(str, sys.version_info[:3])),
                                                    exe=sys.executable))
            if ENVIRONMENT.exists():
                print("Repairing an incomplete private Python environment...", flush=True)
                shutil.rmtree(ENVIRONMENT)
            print(f"First launch: creating a private Python environment in {ENVIRONMENT}", flush=True)
            print("This needs internet access once and takes a few minutes.", flush=True)
            try:
                venv.EnvBuilder(with_pip=True, symlinks=True).create(ENVIRONMENT)
            except (OSError, subprocess.CalledProcessError) as exc:
                hint = "\nOn Ubuntu/Debian install the venv module: sudo apt install python3.10-venv"
                shutil.rmtree(ENVIRONMENT, ignore_errors=True)
                raise SystemExit(f"Could not create the Python environment: {exc}{hint}") from exc
        _restart(entry)

    missing = missing_packages()
    if missing:
        if os.environ.get("IMAT_BOOTSTRAP_INSTALLED") == "1":
            raise SystemExit("Required Python packages remain unavailable: " + ", ".join(missing))
        print("Installing Python packages (" + str(len(missing)) + " missing or different): "
              + ", ".join(missing), flush=True)
        try:
            _pip_install("-r", str(REQUIREMENTS), "-c", str(CONSTRAINTS))
        except (OSError, subprocess.CalledProcessError) as exc:
            raise SystemExit(f"Python package installation failed: {exc}\n"
                             "Check your internet connection and start the tool again. If it keeps "
                             f"failing, delete {ENVIRONMENT} and retry.") from exc
        os.environ["IMAT_BOOTSTRAP_INSTALLED"] = "1"
        _restart(entry)
    print("Python packages are ready.", flush=True)


def gurobi_package_available() -> bool:
    try:
        return importlib.metadata.version("gurobipy") == GUROBI_VERSION
    except importlib.metadata.PackageNotFoundError:
        return False


def install_gurobi_package() -> bool:
    if gurobi_package_available():
        return True
    if FROZEN:
        print(f"The bundled Gurobi Python package (gurobipy {GUROBI_VERSION}) is missing from this build.",
              flush=True)
        return False
    print("Installing the Gurobi Python package...", flush=True)
    try:
        _pip_install(f"gurobipy=={GUROBI_VERSION}", "-c", str(CONSTRAINTS))
    except (OSError, subprocess.CalledProcessError):
        print("The Gurobi Python package could not be installed.", flush=True)
        return False
    importlib.invalidate_caches()
    return gurobi_package_available()


def license_hint_exists() -> bool:
    if os.environ.get("GRB_LICENSE_FILE") or shutil.which("gurobi_cl"):
        return True
    return any(path.is_file() for path in
               (Path.home() / "gurobi.lic", Path.home() / ".gurobi" / "gurobi.lic"))


GLPK_NOTE = ("GLPK (free) is supported but very slow on the full Human-GEM model; "
             "Gurobi is strongly recommended.")


def choose_solver() -> str:
    """Prefer a working Gurobi license; otherwise ask for a file or use GLPK."""
    from imat_core import gurobi_status
    print("Checking for a working Gurobi installation and license...", flush=True)
    if (gurobi_package_available() or license_hint_exists()) and install_gurobi_package():
        if gurobi_status(probe=True)["license_works"]:
            print("Gurobi is available and its license works.", flush=True)
            return "GUROBI"
    print(GLPK_NOTE, flush=True)
    while True:
        answer = input("Enter your gurobi.lic file location, or type No to use GLPK: ").strip()
        if answer.casefold() in {"no", "n"}:
            print("Using GLPK. " + GLPK_NOTE, flush=True)
            return "GLPK"
        if not answer:
            print("Enter a license file path or No.", flush=True)
            continue
        license_path = Path(answer).expanduser().resolve()
        if not license_path.is_file():
            print(f"License file not found: {license_path}", flush=True)
            continue
        if install_gurobi_package() and gurobi_status(license_path, probe=True)["license_works"]:
            print("Gurobi is available and its license works.", flush=True)
            return "GUROBI"
        print("Gurobi could not start with that license. Check the file or type No.", flush=True)
