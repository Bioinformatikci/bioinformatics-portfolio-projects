# Windows packaging — NOT STARTED

Status (2026-11-29): no Windows package exists yet. Nothing here has been tested on Windows.

- `start.bat` — folder-install launcher (creates `.venv`, needs Python 3.10 from python.org).
  **Untested.** Moved here from the repo root so the Linux zip no longer ships it.
  It uses `%~dp0`, so it must sit in the package ROOT (next to `imat_gui.py`) when a
  Windows package is built.

Idea for the package (to be approved before starting): portable CPython 3.10
(python-build-standalone, Windows x86_64) + pinned packages from constraints.txt +
gurobipy, plus a launcher, shipped as a zip; testing needs a real Windows machine or VM.
A finished package would be attached to the repository's GitHub Releases.
