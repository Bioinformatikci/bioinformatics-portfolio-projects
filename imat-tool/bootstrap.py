"""First-run Python setup and solver discovery; only standard-library imports."""
from __future__ import annotations

import importlib
import importlib.metadata
import os
import shutil
import subprocess
import sys
import venv
from pathlib import Path


ROOT = Path(__file__).resolve().parent
ENTRY = ROOT / "imat_run.py"
ENVIRONMENT = ROOT / ".venv"
PYTHON = ENVIRONMENT / ("Scripts/python.exe" if os.name == "nt" else "bin/python")
GUROBI_VERSION = "11.0.3"


def required_packages() -> dict[str, str]:
    versions = {}
    for raw in (ROOT / "requirements.txt").read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if line and not line.startswith("#"):
            name, version = line.split("==", 1)
            versions[name] = version
    return versions


def missing_packages() -> list[str]:
    missing = []
    for name, expected in required_packages().items():
        try:
            installed = importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError:
            installed = None
        if installed != expected:
            missing.append(f"{name}=={expected}")
    return missing


def ensure_environment() -> None:
    """Create a private venv, install missing pinned packages, then restart cleanly."""
    if sys.version_info[:2] != (3, 10):
        raise SystemExit("Python 3.10 is required. Start with python3.10 (Windows: py -3.10).")
    if PYTHON.is_file():
        probe = subprocess.run([str(PYTHON), "-c", "import sys"],
                               stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        if probe.returncode != 0:
            print("Repairing an incomplete private Python environment...", flush=True)
            shutil.rmtree(ENVIRONMENT)
    if not PYTHON.is_file():
        print(f"Creating a private Python environment: {ENVIRONMENT}", flush=True)
        try:
            venv.EnvBuilder(with_pip=True, symlinks=(os.name != "nt")).create(ENVIRONMENT)
        except (OSError, subprocess.CalledProcessError) as exc:
            raise SystemExit(f"Could not create the Python environment: {exc}") from exc
    if Path(sys.prefix).resolve() != ENVIRONMENT.resolve():
        os.execv(str(PYTHON), [str(PYTHON), str(ENTRY), *sys.argv[1:]])

    missing = missing_packages()
    if missing:
        if os.environ.get("IMAT_BOOTSTRAP_INSTALLED") == "1":
            raise SystemExit("Required Python packages remain unavailable: " + ", ".join(missing))
        print("Installing missing Python packages: " + ", ".join(missing), flush=True)
        try:
            subprocess.run([str(PYTHON), "-m", "pip", "install", "-r",
                            str(ROOT / "requirements.txt"), "-c",
                            str(ROOT / "constraints.txt")], check=True)
        except (OSError, subprocess.CalledProcessError) as exc:
            raise SystemExit(f"Python package installation failed: {exc}") from exc
        os.environ["IMAT_BOOTSTRAP_INSTALLED"] = "1"
        os.execv(str(PYTHON), [str(PYTHON), str(ENTRY), *sys.argv[1:]])
    print("Python packages are ready.", flush=True)


def gurobi_package_available() -> bool:
    try:
        return importlib.metadata.version("gurobipy") == GUROBI_VERSION
    except importlib.metadata.PackageNotFoundError:
        return False


def install_gurobi_package() -> bool:
    if gurobi_package_available():
        return True
    print("Installing the Gurobi Python package...", flush=True)
    try:
        subprocess.run([str(PYTHON), "-m", "pip", "install",
                        f"gurobipy=={GUROBI_VERSION}"], check=True)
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


def gurobi_license_works() -> bool:
    try:
        import gurobipy as gp
        environment = gp.Env(empty=True)
        environment.setParam("OutputFlag", 0)
        try:
            environment.start()
        finally:
            environment.dispose()
        return True
    except Exception:
        return False


def choose_solver() -> str:
    """Prefer a working Gurobi license; otherwise ask for a file or use GLPK."""
    print("Checking for a working Gurobi installation and license...", flush=True)
    if (gurobi_package_available() or license_hint_exists()) and install_gurobi_package():
        if gurobi_license_works():
            print("Gurobi is available and its license works.", flush=True)
            return "GUROBI"
    while True:
        answer = input("Enter your gurobi.lic file location, or type No to use GLPK: ").strip()
        if answer.casefold() in {"no", "n"}:
            print("Using GLPK. Full Human-GEM GLPK runs may be slower.", flush=True)
            return "GLPK"
        if not answer:
            print("Enter a license file path or No.", flush=True)
            continue
        license_path = Path(answer).expanduser().resolve()
        if not license_path.is_file():
            print(f"License file not found: {license_path}", flush=True)
            continue
        os.environ["GRB_LICENSE_FILE"] = str(license_path)
        if install_gurobi_package() and gurobi_license_works():
            print("Gurobi is available and its license works.", flush=True)
            return "GUROBI"
        print("Gurobi could not start with that license. Check the file or type No.", flush=True)
