"""Start the Human-GEM iMAT browser GUI.

    python imat_gui.py                 # free port on 127.0.0.1, opens the browser
    python imat_gui.py --port 8080 --no-browser

"""
from __future__ import annotations

import argparse
import os
import socket
import sys
import threading
from pathlib import Path

ROOT = Path(__file__).resolve().parent

if __name__ == "__main__":
    # First launch: create .venv (Python 3.10), install the pinned packages, then restart
    # this script inside .venv with the same arguments. Later launches only check versions.
    sys.path.insert(0, str(ROOT))
    from bootstrap import ensure_environment
    ensure_environment(entry=Path(__file__).resolve())


def free_port(host: str = "127.0.0.1") -> int:
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as probe:
        probe.bind((host, 0))
        return int(probe.getsockname()[1])


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Human-GEM iMAT browser interface")
    parser.add_argument("--port", type=int, default=None, help="port to listen on (default: a free port)")
    parser.add_argument("--no-browser", action="store_true", help="do not open a browser window")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> None:
    args = parse_args(argv)
    try:
        import nicegui  # noqa: F401
    except ImportError:
        raise SystemExit("NiceGUI is not installed in this environment. Run the terminal tool once "
                         "(patient_specific_imat_run.py) or install requirements.txt into .venv.") from None
    sys.path.insert(0, str(ROOT))
    # NiceGUI keeps optional storage files here instead of creating .nicegui/ in the working directory.
    from common import RESULTS
    os.environ.setdefault("NICEGUI_STORAGE_PATH", str(RESULTS / "uploads" / ".nicegui"))
    from nicegui import ui
    import gui.app  # noqa: F401  (registers the pages)
    from gui import illustration
    # The illustrative (simulated) pathway image is generated once, in the background, if missing.
    threading.Thread(target=illustration.ensure, daemon=True).start()

    port = args.port or free_port()
    print(f"Human-GEM iMAT GUI: http://127.0.0.1:{port}", flush=True)
    ui.run(host="127.0.0.1", port=port, title="Human-GEM iMAT", show=not args.no_browser, reload=False,
           favicon=ROOT / "gui" / "favicon.svg", show_welcome_message=False)


if __name__ in {"__main__", "__mp_main__"}:
    main()
