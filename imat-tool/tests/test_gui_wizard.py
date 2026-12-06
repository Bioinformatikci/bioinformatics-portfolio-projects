"""GUI flow: the whole wizard (demo data -> MOCK run -> results -> target zeroing -> other pages)."""
import os
import subprocess
import sys
from pathlib import Path


def test_wizard_click_through(tmp_path):
    env = {**os.environ, "IMAT_ALLOW_MOCK": "1", "IMAT_HOME": str(tmp_path), "IMAT_WORKERS": "1"}
    result = subprocess.run([sys.executable, str(Path(__file__).with_name("gui_wizard_driver.py"))], env=env,
                            capture_output=True, text=True, timeout=1500)
    assert "WIZARD OK" in result.stdout, result.stdout[-4000:] + result.stderr[-4000:]
    statuses = [p.read_text() for p in tmp_path.glob("*/run_*/run_info.json")]
    assert len(statuses) == 2 and all('"status": "complete"' in s for s in statuses)
