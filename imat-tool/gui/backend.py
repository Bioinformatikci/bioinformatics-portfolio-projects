"""The GUI's link to the analysis engine: everything in gui/ imports ``core`` and the paths from here."""
from __future__ import annotations

import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import imat_core as core  # noqa: E402  (stdlib only at import time)
from common import RESULTS  # noqa: E402
from imat_core import mock_allowed  # noqa: E402,F401  (re-exported for the GUI)

RESULTS_ROOT: Path = RESULTS
UPLOADS_ROOT: Path = RESULTS / "uploads"
EXAMPLES_ROOT: Path = Path(os.environ.get("IMAT_GUI_EXAMPLES") or ROOT / "example_results")
DEMO_EXPRESSION: Path = ROOT / "demo_data" / "expression_4_control_4_ad.tsv.gz"
DEMO_METADATA: Path = ROOT / "demo_data" / "metadata_4_control_4_ad.tsv"
DEMO_TARGETS: Path = ROOT / "demo_data" / "targets_4_control_4_ad.tsv"


def probe_gurobi() -> bool:
    """Whether gurobi_status may start a Gurobi environment (IMAT_GUI_NO_GUROBI_PROBE=1 disables)."""
    return os.environ.get("IMAT_GUI_NO_GUROBI_PROBE", "").strip() != "1"


def install_gurobi() -> bool:
    """Install the pinned gurobipy into .venv (one time)."""
    from bootstrap import install_gurobi_package
    return bool(install_gurobi_package())
