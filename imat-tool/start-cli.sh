#!/usr/bin/env bash
# Start the interactive terminal version of the Human-GEM iMAT tool.
# First launch creates a private .venv (Python 3.10 + internet needed once).
IMAT_ROOT="$(cd "$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")" && pwd)"
cd "$IMAT_ROOT" || exit 1
. "$IMAT_ROOT/tools/launcher.sh"
if imat_need_terminal "$@"; then imat_open_terminal "$IMAT_ROOT/start-cli.sh" "$@"; fi
imat_launch patient_specific_imat_run.py "$@"
