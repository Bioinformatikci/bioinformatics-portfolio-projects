#!/usr/bin/env bash
# Start the Human-GEM iMAT browser GUI. Double-click this file or run ./start.sh
# Extra arguments are passed on, e.g.  ./start.sh --port 8080 --no-browser
# First launch creates a private .venv (Python 3.10 + internet needed once).
IMAT_ROOT="$(cd "$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")" && pwd)"
cd "$IMAT_ROOT" || exit 1
. "$IMAT_ROOT/tools/launcher.sh"
if imat_need_terminal "$@"; then imat_open_terminal "$IMAT_ROOT/start.sh" "$@"; fi
echo "Human-GEM iMAT tool - browser interface. Close this window or press Ctrl+C to stop the server."
imat_launch imat_gui.py "$@"
