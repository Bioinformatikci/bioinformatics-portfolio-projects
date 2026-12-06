"""Shared pytest setup: repo root on sys.path, GLPK only (never Gurobi)."""
from __future__ import annotations

import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
# IMAT_ORIGINAL overrides the location of the original snapshot (default: ../imat_tool_original).
ORIGINAL = Path(os.environ.get("IMAT_ORIGINAL", ROOT.parent / "imat_tool_original")).expanduser()
DATA = Path(__file__).resolve().parent / "data"
DEMO = ROOT / "demo_data"

os.environ["IMAT_SOLVER"] = "GLPK"
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


def pytest_configure(config):
    config.addinivalue_line("markers", "slow: loads Human-GEM or runs iMAT workers (still run by default)")
