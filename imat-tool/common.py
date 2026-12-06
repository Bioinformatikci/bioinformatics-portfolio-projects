"""Small helpers shared by every module (standard library only).

Paths: a normal folder install keeps everything in the tool folder and writes results to
<folder>/results. A frozen install (AppImage, IMAT_FROZEN=1) is read-only: AppRun sets
IMAT_HOME (default ~/imat_tool_results) and every run, upload, NiceGUI file and cache is
written there instead. IMAT_HOME can also be set by hand for a normal install.
"""
from __future__ import annotations

import hashlib
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parent
MODEL = ROOT / "model" / "Human-GEM-1.12.0.xml"
FROZEN = os.environ.get("IMAT_FROZEN") == "1"


def _state_root() -> Path:
    home = os.environ.get("IMAT_HOME")
    if home:
        return Path(home).expanduser().resolve()
    if FROZEN:
        return (Path.home() / "imat_tool_results").resolve()
    return ROOT / "results"


# Results (step2/, expression_only/, target_zeroed/), uploads/ and .cache/ live here.
RESULTS = _state_root()
CACHE = RESULTS / ".cache"

# --------------------------------------------------------------------------- bundled model

MODEL_SHA256 = "53a74c4495ca4af1334ce67b74cc09fc1ab30c7648eef561f478cac2363f13ab"


def verify_model(path: Path) -> None:
    """Verify the bundled Human-GEM 1.12.0 model before analysis."""
    if not path.is_file():
        raise FileNotFoundError(f"Human-GEM model is missing: {path}")
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    if digest.hexdigest() != MODEL_SHA256:
        raise ValueError(f"Human-GEM 1.12.0 SHA-256 mismatch: {path}")


def normalise_gene_id(value: object) -> str:
    """Gene identifier normalisation used by the expression step and the iMAT pipeline."""
    return str(value).strip().removeprefix("G_").split(".", 1)[0]


# --------------------------------------------------------------------------- labels and runs

CONTROL_NAMES = {"control", "controls", "control group", "ctrl", "ctrl group",
                 "healthy", "healthy control", "healthy controls", "normal", "normals",
                 "unaffected", "reference"}


def control_candidates(labels: list[str]) -> list[str]:
    """Group labels that look like a control group (control, ctrl, healthy, normal, ...)."""
    return [label for label in labels
            if label.strip().casefold().replace("_", " ").replace("-", " ") in CONTROL_NAMES]


def run_number(path: Path) -> int:
    """NNN of a run_NNN folder, -1 if the name has no number."""
    try:
        return int(Path(path).name.split("_", 1)[1])
    except (IndexError, ValueError):
        return -1
