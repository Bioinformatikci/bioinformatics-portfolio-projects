# AppImage integration notes

The AppRun sets `IMAT_FROZEN=1` and `IMAT_HOME` (default
`$HOME/imat_tool_results`). Make these small source changes before publishing an
image; the packaged application directory is read-only at run time.

- In `bootstrap.py:ensure_environment`, return immediately when
  `IMAT_FROZEN=1`; do not create, inspect, restart into, or install into
  `.venv`. In `bootstrap.py:install_gurobi_package`, in frozen mode only return
  `gurobi_package_available()` (and report that the bundled package is missing
  if false), never invoke pip. This also covers the call from
  `patient_specific_imat_run.py:main` and `gui.backend:install_gurobi`.
- In `imat_gui.py:main`, do not execute the `ROOT/.venv` restart branch when
  `IMAT_FROZEN=1`. `imat_gui.py`'s module-level call to
  `bootstrap.ensure_environment` is then harmless because that function returns.
- Put all mutable state beneath `IMAT_HOME`: change `imat_core.py:RESULTS` and
  `expression_step.py:RESULTS` to use it; make `gui.backend:RESULTS_ROOT` and
  `gui.backend:UPLOADS_ROOT` use it too. Keep `IMAT_GUI_RESULTS` as the explicit
  test override. Change `imat_gui.py:main`'s `NICEGUI_STORAGE_PATH` to
  `IMAT_HOME/uploads/.nicegui`.
- Keep bundled `demo_data/`, `model/`, `reference/`, and the shipped example
  results read-only under `ROOT`. Add a first-run copy helper in `gui.backend`
  (called before `gui.app:examples`) if example results must be writable; copy
  them to `IMAT_HOME/example_results` and point `EXAMPLES_ROOT` there. Never
  write uploads, results, or regenerated examples under `ROOT`.
- `gui.illustration:PNG`, `gui.illustration:generate`, and
  `gui.illustration:ensure` currently generate an image in `gui/assets/`; move
  that generated cache to `IMAT_HOME` (or use the bundled asset without writing).
- `expression_only_workflow.py:solve_two_parts` already launches workers with
  `sys.executable`; retain that behavior. It makes workers use AppRun's bundled
  Python, not a host interpreter. Likewise retain `imat_core.py:gurobi_status`'s
  `sys.executable` subprocess.

Risks: python-build-standalone is only compatible with hosts at or above its
glibc baseline; the Python stack, scientific wheels, model, and Gurobi make the
image large; many distributions require FUSE to mount AppImages. Where FUSE is
unavailable, launch with `--appimage-extract-and-run`.

Test plan:

1. Build on the oldest supported Linux/glibc baseline with populated, verified
   cache checksums; inspect the AppImage contents and confirm no `.venv` exists.
2. Run `./imat_tool-<version>-x86_64.AppImage --no-browser`, confirm a browser
   session starts, and verify `IMAT_HOME` receives uploads, NiceGUI state, and
   new results while the mounted AppDir stays unchanged.
3. Run `--cli`, choose the demo and GLPK (smoke test) and, with a valid external
   license, Gurobi; confirm `gurobipy 11.0.3` is detected without pip/network.
4. Exercise a two-worker solve and verify worker `sys.executable` points inside
   the mounted AppImage. Check the Example Results page and generated
   illustration after a clean `IMAT_HOME`.
5. Repeat the GUI and CLI smoke tests with
   `--appimage-extract-and-run`, and on each target distribution.

## Manager review of this draft (2026-11-07) — fix before first build
1. Source: build from the SANITIZED tree produced by tools/make_dist.py (no abs paths,
   no checkpoints/shards in example_results), not raw `git archive HEAD`.
2. Run appimagetool with APPIMAGE_EXTRACT_AND_RUN=1 (FUSE may be missing on the builder).
3. Pin a current python-build-standalone 3.10.x release and fill both SHA256 values.
4. Prefer a bundled icon PNG committed to the repo instead of the 1x1 fallback.
5. Verify matplotlib/NiceGUI caches go to writable dirs (~/.cache, IMAT_HOME).

## Implemented (packaging engineer, 2026-11-07)
- Code: common.py, formerly app_paths.py (state root: <folder>/results, or IMAT_HOME); bootstrap FROZEN (no .venv, no pip);
  imat_gui skips the .venv re-exec when frozen, NiceGUI storage under the state root; illustration PNG
  is pre-generated at build time (bundled read-only), fallback cache in IMAT_HOME/.cache.
- Build: sanitized make_dist tree from HEAD, python-build-standalone 3.10.22+20261009 (last 3.10 release,
  sha256 from its SHA256SUMS), appimagetool 1.9.1 (sha256 = GitHub asset digest),
  APPIMAGE_EXTRACT_AND_RUN=1, freeze must equal constraints.txt, committed icon imat-tool.png.
- AppRun opens a terminal when double-clicked (tools/launcher.sh), --cli for the terminal version.
