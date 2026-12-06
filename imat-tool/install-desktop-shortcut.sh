#!/usr/bin/env bash
# Add (or remove) a "Human-GEM iMAT" entry in the application menu and on the desktop.
#   ./install-desktop-shortcut.sh             install for the current user
#   ./install-desktop-shortcut.sh --uninstall remove it again
# Run it again after moving this folder: the shortcut stores the absolute path.
set -euo pipefail
ROOT="$(cd "$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")" && pwd)"
APPS="${XDG_DATA_HOME:-$HOME/.local/share}/applications"
ICONS="${XDG_DATA_HOME:-$HOME/.local/share}/icons/hicolor"
MENU_ENTRY="$APPS/imat-tool.desktop"
DESKTOP_DIR="$(xdg-user-dir DESKTOP 2>/dev/null || echo "$HOME/Desktop")"
DESKTOP_ENTRY="$DESKTOP_DIR/imat-tool.desktop"

refresh() {
    command -v update-desktop-database >/dev/null 2>&1 && update-desktop-database -q "$APPS" 2>/dev/null || true
    command -v gtk-update-icon-cache >/dev/null 2>&1 && gtk-update-icon-cache -q -t "$ICONS" 2>/dev/null || true
}

if [ "${1:-}" = "--uninstall" ]; then
    rm -f "$MENU_ENTRY" "$DESKTOP_ENTRY" "$ICONS/256x256/apps/imat-tool.png" "$ICONS/scalable/apps/imat-tool.svg"
    refresh
    echo "Removed the Human-GEM iMAT shortcuts. The tool folder itself was not changed."
    exit 0
fi
if [ -n "${1:-}" ]; then
    echo "Usage: $0 [--uninstall]" >&2
    exit 2
fi

chmod +x "$ROOT/start.sh" "$ROOT/start-cli.sh"
mkdir -p "$APPS" "$ICONS/scalable/apps"
cp "$ROOT/gui/favicon.svg" "$ICONS/scalable/apps/imat-tool.svg"
ICON="$ICONS/scalable/apps/imat-tool.svg"
# A PNG icon is more widely supported; make one if an SVG converter is available.
mkdir -p "$ICONS/256x256/apps"
PNG="$ICONS/256x256/apps/imat-tool.png"
if command -v rsvg-convert >/dev/null 2>&1 && rsvg-convert -w 256 -h 256 "$ROOT/gui/favicon.svg" -o "$PNG" 2>/dev/null; then
    ICON="$PNG"
else
    for tool in magick convert; do
        command -v "$tool" >/dev/null 2>&1 && "$tool" -background none -density 768 "$ROOT/gui/favicon.svg" \
            -resize 256x256 "$PNG" 2>/dev/null && { ICON="$PNG"; break; }
    done
fi

# Desktop Entry escaping (no sed, so any character in the folder path is safe):
# string values double backslashes; an Exec argument is quoted with \ " ` $ escaped
# inside the quotes, then string-escaped, and % is written as %%.
desktop_string() { local s="${1//\\/\\\\}"; printf '%s' "$s"; }
exec_argument() {
    local s="$1"
    s="${s//\\/\\\\}"; s="${s//\"/\\\"}"; s="${s//\`/\\\`}"; s="${s//\$/\\\$}"
    s="${s//\\/\\\\}"; s="${s//%/%%}"
    printf '"%s"' "$s"
}
{
    printf '%s\n' "[Desktop Entry]" "Type=Application" "Version=1.0" "Name=Human-GEM iMAT" \
        "GenericName=Metabolic model analysis" \
        "Comment=Patient-specific Human-GEM iMAT analysis in your browser"
    printf 'Exec=env IMAT_PAUSE=1 %s\n' "$(exec_argument "$ROOT/start.sh")"
    printf 'Path=%s\n' "$(desktop_string "$ROOT")"
    printf 'Icon=%s\n' "$(desktop_string "$ICON")"
    printf '%s\n' "Terminal=true" "Categories=Science;Biology;" \
        "Keywords=iMAT;Human-GEM;metabolism;transcriptomics;" "StartupNotify=false"
} > "$MENU_ENTRY"
chmod +x "$MENU_ENTRY"
echo "Application menu entry: $MENU_ENTRY"

if [ -d "$DESKTOP_DIR" ]; then
    cp "$MENU_ENTRY" "$DESKTOP_ENTRY"
    chmod +x "$DESKTOP_ENTRY"
    # GNOME asks to "Allow Launching" unless the file is marked trusted.
    command -v gio >/dev/null 2>&1 && gio set "$DESKTOP_ENTRY" metadata::trusted true 2>/dev/null || true
    echo "Desktop icon:           $DESKTOP_ENTRY"
fi
refresh
command -v desktop-file-validate >/dev/null 2>&1 && desktop-file-validate "$MENU_ENTRY" || true
echo "Done. Start 'Human-GEM iMAT' from the application menu or the desktop icon."
echo "To remove it: $0 --uninstall"
