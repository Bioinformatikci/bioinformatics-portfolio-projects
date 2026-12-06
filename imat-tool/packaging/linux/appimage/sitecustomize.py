"""AppImage only (installed into the bundled Python's site-packages by build_appimage.sh).

python-libsbml (SBML model reading) needs the system library libexpat.so.1, which minimal
Linux installs (servers, containers, WSL) may lack. The host's copy is preferred (newer,
security-patched); only when the host has none is the bundled fallback loaded by path.
A library already loaded under the soname libexpat.so.1 satisfies libsbml's NEEDED entry,
so no LD_LIBRARY_PATH is set (it would leak into the browser and other child processes).
"""
import ctypes
import os
import sys

try:
    ctypes.CDLL("libexpat.so.1")
except OSError:
    _fallback = os.path.join(sys.prefix, "lib", "imat_fallback", "libexpat.so.1")
    try:
        ctypes.CDLL(_fallback)
    except OSError:
        pass  # libsbml's own import error will name the missing library
