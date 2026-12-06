# Shared by start.sh and start-cli.sh (sourced, not run). Bash only.
# Usage: imat_launch <entry script> [arguments...]

imat_is_py310() {
    [ -n "$1" ] && [ -x "$1" ] || return 1
    "$1" -c 'import sys; sys.exit(sys.version_info[:2] != (3, 10))' >/dev/null 2>&1
}

# Prints the path of a Python 3.10 interpreter, or nothing.
imat_find_python() {
    local candidate found
    # 1. The private environment from an earlier launch (fast path).
    if imat_is_py310 "$IMAT_ROOT/.venv/bin/python"; then echo "$IMAT_ROOT/.venv/bin/python"; return; fi
    # 2. Explicit override.
    if [ -n "${IMAT_PYTHON:-}" ] && imat_is_py310 "$IMAT_PYTHON"; then echo "$IMAT_PYTHON"; return; fi
    # 3. python3.10 / python3 on PATH and common install locations.
    for candidate in python3.10 python3 python; do
        found="$(command -v "$candidate" 2>/dev/null)" || continue
        if imat_is_py310 "$found"; then echo "$found"; return; fi
    done
    for candidate in "$HOME/.local/bin/python3.10" /usr/local/bin/python3.10 /usr/bin/python3.10; do
        if imat_is_py310 "$candidate"; then echo "$candidate"; return; fi
    done
    # 4. Interpreters managed by uv or pyenv (run outside this folder so a project .venv is not picked).
    if command -v uv >/dev/null 2>&1; then
        found="$(cd / && VIRTUAL_ENV= uv python find --no-project 3.10 2>/dev/null)"
        if imat_is_py310 "$found"; then echo "$found"; return; fi
    fi
    if command -v pyenv >/dev/null 2>&1; then
        for candidate in "$(pyenv root 2>/dev/null)"/versions/3.10*/bin/python3.10; do
            if imat_is_py310 "$candidate"; then echo "$candidate"; return; fi
        done
    fi
}

imat_python_help() {
    cat >&2 <<'HELP'
ERROR: Python 3.10 was not found. It is needed once to set up the tool.

Install it, then start the tool again:
  Fedora:          sudo dnf install python3.10
  Ubuntu:          sudo add-apt-repository ppa:deadsnakes/ppa
                   sudo apt update && sudo apt install python3.10 python3.10-venv
  Debian / other:  curl -LsSf https://astral.sh/uv/install.sh | sh
                   uv python install 3.10
  pyenv users:     pyenv install 3.10
  micromamba:      micromamba create -n py310 python=3.10
                   then: IMAT_PYTHON=~/micromamba/envs/py310/bin/python ./start.sh

You can always point the launcher at a specific interpreter:
  IMAT_PYTHON=/path/to/python3.10 ./start.sh
HELP
}

# When double-clicked in a file manager there is no terminal; reopen in one so the
# first-run installation (and the server address) is visible.
imat_need_terminal() {
    [ -z "${IMAT_NO_TERMINAL:-}" ] || return 1
    [ -t 0 ] || [ -t 1 ] || [ -p /dev/stdin ] && return 1
    [ -n "${DISPLAY:-}${WAYLAND_DISPLAY:-}" ] || return 1
    local arg
    for arg in "$@"; do [ "$arg" = "--no-browser" ] && return 1; done
    return 0
}

imat_open_terminal() {
    # Every terminal gets the command as separate arguments (no shell re-parsing), so
    # folder paths with spaces or special characters work. The environment is passed
    # with env because some terminals (gnome-terminal, ptyxis) start from a server
    # process that does not inherit ours. x-terminal-emulator comes last: on Debian it
    # can point at a wrapper with its own -e quirks.
    local command=(env IMAT_NO_TERMINAL=1 IMAT_PAUSE=1 "$@")
    local term order="gnome-terminal ptyxis kgx konsole xfce4-terminal mate-terminal alacritty kitty foot wezterm xterm tilix x-terminal-emulator"
    case "${XDG_CURRENT_DESKTOP:-}" in *KDE*) order="konsole $order" ;; esac
    for term in $order; do
        command -v "$term" >/dev/null 2>&1 || continue
        case "$term" in
            gnome-terminal|ptyxis|kgx)       exec "$term" -- "${command[@]}" ;;
            konsole|alacritty|xterm|x-terminal-emulator) exec "$term" -e "${command[@]}" ;;
            xfce4-terminal|mate-terminal)    exec "$term" -x "${command[@]}" ;;
            kitty|foot)                      exec "$term" "${command[@]}" ;;
            wezterm)                         exec wezterm start -- "${command[@]}" ;;
            tilix)                           exec tilix -e "$(printf '%q ' "${command[@]}")" ;;
        esac
    done
    # No terminal emulator found: continue without one and log to a file in the writable
    # results folder (IMAT_HOME in the AppImage, whose own folder is read-only).
    local logs="${IMAT_HOME:-$IMAT_ROOT/results}"
    mkdir -p "$logs"
    echo "No terminal emulator found; output goes to $logs/launcher.log" >&2
    exec >>"$logs/launcher.log" 2>&1
}

imat_pause() {
    if [ -n "${IMAT_PAUSE:-}" ] && [ -t 0 ]; then
        echo
        read -r -p "Press Enter to close this window." _ || true
    fi
}

imat_launch() {
    local entry="$1"; shift
    local python status
    python="$(imat_find_python)"
    if [ -z "$python" ]; then
        imat_python_help
        imat_pause
        return 1
    fi
    "$python" "$IMAT_ROOT/$entry" "$@"
    status=$?
    if [ "$status" -ne 0 ] && [ "$status" -ne 130 ]; then
        echo "The tool stopped with an error (exit code $status). See the messages above." >&2
        imat_pause
    elif [ "$entry" = "patient_specific_imat_run.py" ]; then
        imat_pause
    fi
    return "$status"
}
