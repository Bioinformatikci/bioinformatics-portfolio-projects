#!/usr/bin/env bash
# Build dist/imat_tool-<VERSION>-x86_64.AppImage (Linux x86_64) from the committed HEAD.
# The tool folder may be the root of its own repository or a subfolder of a larger one.
#   packaging/linux/appimage/build_appimage.sh
# Source = the sanitized user tree from tools/make_dist.py (same files as the zip, example
# results cleaned), plus a python-build-standalone CPython 3.10 with the pinned packages
# (requirements.txt + constraints.txt) and gurobipy 11.0.3. Downloads are checksum-verified.
set -euo pipefail

log() { printf '\n==> %s\n' "$*"; }
die() { printf 'error: %s\n' "$*" >&2; exit 1; }

ROOT="$(CDPATH= cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../../.." && pwd)"
PACKAGE_DIR="$ROOT/packaging/linux/appimage"
CACHE_DIR="${IMAT_APPIMAGE_CACHE:-$ROOT/.appimage-cache}"
WORK_DIR="${IMAT_APPIMAGE_WORK:-$ROOT/.appimage-work}"
APPDIR="$WORK_DIR/AppDir"
DIST_DIR="$ROOT/dist"

# python-build-standalone 20261009 is the last release with CPython 3.10 (3.10 is end-of-life).
# SHA-256 from that release's SHA256SUMS file.
PYTHON_BUILD_RELEASE="20261009"
PYTHON_VERSION="3.10.22"
PYTHON_ASSET="cpython-${PYTHON_VERSION}+${PYTHON_BUILD_RELEASE}-x86_64-unknown-linux-gnu-install_only.tar.gz"
PYTHON_URL="https://github.com/astral-sh/python-build-standalone/releases/download/${PYTHON_BUILD_RELEASE}/${PYTHON_ASSET}"
PYTHON_SHA256="1780de9ddda04e956d2a4a0ad09b7f5667d92f4f12cd0881ec939de5d542903f"
# appimagetool 1.9.1 (GitHub release asset digest).
APPIMAGETOOL_RELEASE="1.9.1"
APPIMAGETOOL_ASSET="appimagetool-x86_64.AppImage"
APPIMAGETOOL_URL="https://github.com/AppImage/appimagetool/releases/download/${APPIMAGETOOL_RELEASE}/${APPIMAGETOOL_ASSET}"
APPIMAGETOOL_SHA256="ed4ce84f0d9caff66f50bcca6ff6f35aae54ce8135408b3fa33abfc3cb384eb0"
GUROBI_VERSION="11.0.3"
# Fallback libexpat.so.1 for python-libsbml on hosts without it (minimal installs), built for
# glibc 2.27: Ubuntu 18.04 security package. SHA-256 from bionic-security's Packages index.
# Loaded only when the host has no libexpat (see sitecustomize.py).
EXPAT_DEB="libexpat1_2.2.5-3ubuntu0.9_amd64.deb"
EXPAT_URL="http://security.ubuntu.com/ubuntu/pool/main/e/expat/${EXPAT_DEB}"
EXPAT_SHA256="1d011da2ad0deb03ff8d2b61a76cb86956a8763d6cb947c7e1b1a0b3d0abaabe"

[[ "$(uname -s)" == "Linux" && "$(uname -m)" == "x86_64" ]] || die "this builder supports Linux x86_64 only"
for tool in git tar unzip sha256sum curl python3 ar objdump; do
    command -v "$tool" >/dev/null || die "$tool is required"
done

fetch() {
    local url=$1 destination=$2 expected=$3
    if [[ ! -f "$destination" ]]; then
        log "Downloading $(basename -- "$destination")"
        curl --fail --location --retry 3 --output "$destination.tmp" "$url"
        mv "$destination.tmp" "$destination"
    fi
    printf '%s  %s\n' "$expected" "$destination" | sha256sum --check --status \
        || die "checksum mismatch for $destination (delete it and retry)"
}

mkdir -p "$CACHE_DIR" "$WORK_DIR" "$DIST_DIR"
fetch "$PYTHON_URL" "$CACHE_DIR/$PYTHON_ASSET" "$PYTHON_SHA256"
fetch "$APPIMAGETOOL_URL" "$CACHE_DIR/appimagetool-$APPIMAGETOOL_RELEASE-x86_64.AppImage" "$APPIMAGETOOL_SHA256"
fetch "$EXPAT_URL" "$CACHE_DIR/$EXPAT_DEB" "$EXPAT_SHA256"
APPIMAGETOOL="$CACHE_DIR/appimagetool-$APPIMAGETOOL_RELEASE-x86_64.AppImage"
chmod 0755 "$APPIMAGETOOL"

[[ -z "$(git -C "$ROOT" status --porcelain --untracked-files=no -- .)" ]] \
    || echo "Note: uncommitted changes are NOT included; the image is built from HEAD."
PREFIX="$(git -C "$ROOT" rev-parse --show-prefix)"  # "" or "<subfolder>/" inside a larger repository
VERSION="$(git -C "$ROOT" show "HEAD:${PREFIX}VERSION" | tr -d '[:space:]')"
[[ -n "$VERSION" ]] || die "VERSION is empty"

log "Sanitized source tree from HEAD $(git -C "$ROOT" rev-parse --short HEAD) (tools/make_dist.py)"
rm -rf "$WORK_DIR/export" "$WORK_DIR/zip" "$APPDIR"
mkdir -p "$WORK_DIR/export" "$WORK_DIR/zip" "$APPDIR/usr/python"
# Run from the top level: inside a subfolder, git archive would also limit itself to that subfolder.
git -C "$(git -C "$ROOT" rev-parse --show-toplevel)" archive "HEAD:${PREFIX}" | tar --extract --file - --directory "$WORK_DIR/export"
python3 "$WORK_DIR/export/tools/make_dist.py" --out "$WORK_DIR/zip" --version "$VERSION"
unzip -q "$WORK_DIR/zip/imat_tool-$VERSION.zip" -d "$WORK_DIR/zip"
mv "$WORK_DIR/zip/imat_tool-$VERSION" "$APPDIR/usr/app"
# Folder-install launchers do not apply inside the image (tools/launcher.sh is used by AppRun).
rm -f "$APPDIR/usr/app/"{start.sh,start-cli.sh,start.bat,install-desktop-shortcut.sh}

log "Bundled Python $PYTHON_VERSION"
tar --extract --gzip --file "$CACHE_DIR/$PYTHON_ASSET" --strip-components=1 --directory "$APPDIR/usr/python"
PYTHON="$APPDIR/usr/python/bin/python3.10"
[[ -x "$PYTHON" ]] || die "python-build-standalone archive did not contain bin/python3.10"

log "Installing pinned Python packages (+ gurobipy $GUROBI_VERSION)"
export PYTHONNOUSERSITE=1 PIP_DISABLE_PIP_VERSION_CHECK=1
unset PYTHONPATH VIRTUAL_ENV
"$PYTHON" -m pip install --no-warn-script-location -r "$APPDIR/usr/app/requirements.txt" \
    -c "$APPDIR/usr/app/constraints.txt" "gurobipy==$GUROBI_VERSION"
# The image must reproduce the tested versions exactly.
"$PYTHON" -m pip freeze --exclude gurobipy | diff <(grep -v '^#' "$APPDIR/usr/app/constraints.txt") - \
    || die "installed packages differ from constraints.txt"
"$PYTHON" -c "import cobra, troppo, cobamp, nicegui, gurobipy, swiglpk; print('imports OK')"

log "Fallback libexpat.so.1 (used only when the host has none)"
SITE_PACKAGES="$("$PYTHON" -c 'import sysconfig; print(sysconfig.get_paths()["purelib"])')"
EXPAT_DIR="$APPDIR/usr/python/lib/imat_fallback"
rm -rf "$WORK_DIR/expat" && mkdir -p "$WORK_DIR/expat" "$EXPAT_DIR"
(cd "$WORK_DIR/expat" && ar x "$CACHE_DIR/$EXPAT_DEB" && tar --extract --file data.tar.* ./lib/x86_64-linux-gnu/)
install -m 0644 "$(readlink -f "$WORK_DIR/expat/lib/x86_64-linux-gnu/libexpat.so.1")" "$EXPAT_DIR/libexpat.so.1"
EXPAT_GLIBC="$(objdump -T "$EXPAT_DIR/libexpat.so.1" | grep -o 'GLIBC_[0-9.]*' | sort -uV | tail -1)"
[[ "$(printf '%s\n' "$EXPAT_GLIBC" GLIBC_2.27 | sort -V | tail -1)" == GLIBC_2.27 ]] \
    || die "fallback libexpat needs $EXPAT_GLIBC (> GLIBC_2.27)"
install -m 0644 "$PACKAGE_DIR/sitecustomize.py" "$SITE_PACKAGES/sitecustomize.py"
"$PYTHON" -c "import ctypes; ctypes.CDLL('$EXPAT_DIR/libexpat.so.1'); import libsbml; print('libexpat fallback OK')"

log "Pre-generating read-only assets"
(cd "$APPDIR/usr/app" && MPLCONFIGDIR="$WORK_DIR/mpl" "$PYTHON" -c "from gui import illustration; print(illustration.generate())")
"$PYTHON" -m compileall -q "$APPDIR/usr/app" >/dev/null || true

log "AppImage metadata"
install -m 0755 "$PACKAGE_DIR/AppRun" "$APPDIR/AppRun"
install -m 0644 "$PACKAGE_DIR/imat-tool.png" "$APPDIR/imat-tool.png"
ln -sf imat-tool.png "$APPDIR/.DirIcon"
cat > "$APPDIR/imat-tool.desktop" <<'DESKTOP'
[Desktop Entry]
Type=Application
Name=Human-GEM iMAT
Comment=Patient-specific Human-GEM iMAT analysis in your browser
Exec=imat-tool
Icon=imat-tool
Categories=Science;Biology;
Terminal=false
DESKTOP

OUTPUT="$DIST_DIR/imat_tool-${VERSION}-x86_64.AppImage"
rm -f "$OUTPUT"
SOURCE_DATE_EPOCH="$(git -C "$ROOT" show -s --format=%ct HEAD)"
export SOURCE_DATE_EPOCH ARCH=x86_64 APPIMAGE_EXTRACT_AND_RUN=1
log "Creating $(basename -- "$OUTPUT")"
"$APPIMAGETOOL" --no-appstream "$APPDIR" "$OUTPUT"
GLIBC_MAX="$(find "$APPDIR" -name '*.so*' -type f -exec objdump -T {} + 2>/dev/null \
    | grep -o 'GLIBC_[0-9.]*' | sort -uV | tail -1 || true)"
log "Done: $OUTPUT ($(du -h "$OUTPUT" | cut -f1)); highest glibc symbol version needed: ${GLIBC_MAX:-unknown}"
