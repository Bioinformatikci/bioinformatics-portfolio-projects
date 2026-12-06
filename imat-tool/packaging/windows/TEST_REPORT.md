# Windows test report - Human-GEM iMAT tool 1.0.1

Installer: `imat_tool-1.0.1-Setup.exe` (172 MB, per-user, English, unsigned)
SHA-256: `a3c1e387f7e4440b3352aad62184933fde612c4e1fedb8d26ed42d9bb375b497`
Test machine: Windows 11 x64.

## What changed since 1.0.0
- **Fixed:** "CobraSBMLError: Something went wrong reading the SBML model" on PCs whose Windows user
  folder contains non-English letters (e.g. ş, ı, ü, ğ, İ). libsbml opened the model path with the
  Windows ANSI code page and failed; the model is now read by Python and passed to libsbml as text.
  The same misleading message also appeared when Gurobi could not start; the message now names the
  real cause (Gurobi license, missing/empty file, not an SBML file, missing required reactions).
- **New:** the model is selectable. Default: bundled Human-GEM 1.12.0 (checksum-verified, unchanged).
  Optional: any SBML file (e.g. a newer Human-GEM release) on the Solver step ("My own SBML model
  file" -> "Check model") or via `IMAT_MODEL`. The tool derives the model's reaction/gene/subsystem
  index with the rule that reproduces the bundled index exactly (13,070 of 13,070 rows), records the
  model in each run's `run_info.json`, keeps checkpoints of different models apart, and refuses to
  combine a target-zeroing run with a baseline made with another model.

## Versions (bundled Python 3.10.11, copied from the python.org installation)
numpy 1.21.6, pandas 1.3.5, scipy 1.7.3, matplotlib 3.5.2, cobra 0.26.3, cobamp 0.2.1, troppo 0.0.7,
optlang 1.5.2, pydantic 1.10.27, swiglpk 5.0.13, nicegui 3.12.1, gurobipy 11.0.3.
All pins are identical to the Linux release (verified at build time against requirements/constraints).

## Results
| Step | Result |
|---|---|
| Automated tests (MOCK solver) | PASS - 81 passed, 2 skipped (Linux-only parent-death-signal test; "delete an open lock file" is impossible on Windows). Includes the equivalence tests against the original code, so results with the default model are unchanged. |
| New model tests (11) | PASS - committed index reproduced from the SBML; model read from a folder named with ş/ı/ü/ğ/İ; clear errors for missing, empty, non-SBML, non-UTF-8 and broken files; Gurobi failure named as such; custom model end to end; no mixing of models |
| Friend's scenario: installer run into a folder with non-English letters, results folder also non-English, 1+1 analysis | PASS - model loaded, run complete, 3 plots (1.0.0 failed here with CobraSBMLError) |
| GUI: model panel, invalid path message, custom model in a non-English folder (13,070 reactions, 3,067 genes) | PASS - no browser console errors |
| Installer: silent install, start, HTTP 200, uninstall (normal and non-English install folder) | PASS - nothing left behind |
| Windows fixes from 1.0.0 | Job Object kill-on-close (workers die with the parent, tested), process-tree termination, Windows file lock, free-RAM probe. Calculation code unchanged. |
| Real Gurobi 1+1 check (1.0.0 packaged build, 1 worker) | PASS WITH NOTE - see below (not repeated for 1.0.1: model loading changed only in how the file is opened) |

## Real Gurobi 1+1 check (`tests/data`, workers=1, status optimal for both samples)
| Sample | Active reactions (Windows) | Linux reference | iMAT objective (Windows) | Linux reference |
|---|---|---|---|---|
| control_001 | 7365 | 7306 | 4787 | 4787 |
| ad_001 | 6542 | 6526 | 4482 | 4481 |

Close but not identical to the Linux reference. iMAT can have several equally good solutions and the
one chosen depends on the solver build, platform and threading. Reviewed and accepted by the project
owner as an environment difference; not investigated further.

## Not verified
- On another physical PC (the non-English-folder case was reproduced on the test machine).
- A full 4+4 Gurobi run on Windows, and Gurobi with a license file stored in a non-English folder
  (the message then advises copying gurobi.lic to a plain folder such as C:\gurobi).
- A real newer Human-GEM release as the custom model (tested with a modified copy of 1.12.0).
- "Open results folder" opening Explorer; plot appearance beyond HTTP 200 checks.

## Known limitations
- The installer is unsigned: SmartScreen shows "More info -> Run anyway".
- The Gurobi license is personal and not bundled; without it only the very slow GLPK solver works.
- A very long `IMAT_HOME` path (over about 200 characters) makes "Start analysis" fail silently.
- Loading the model takes about 30 s and the page may briefly show "Connection lost".
