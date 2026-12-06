# Human-GEM iMAT tool

[![Verify iMAT tool](https://github.com/Bioinformatikci/bioinformatics-portfolio-projects/actions/workflows/verify-imat-tool.yml/badge.svg)](https://github.com/Bioinformatikci/bioinformatics-portfolio-projects/actions/workflows/verify-imat-tool.yml)

This tool takes a gene-expression table and sample metadata (one control group,
one case group), builds per-sample reaction activity on the Human-GEM 1.12.0
metabolic model with iMAT (TROPPO), and compares the groups: a Fisher test per
reaction, a Python reporter-like subsystem analysis, and plots. Optionally it
sets the expression of chosen genes to `0` in chosen **case** samples, keeps the
control results fixed, and runs a second analysis so you can see what changes.
Input files are never edited. It runs in your browser (a local page, nothing is
uploaded anywhere); a terminal version is included too. R is not needed.

> **Research use only.** This tool is not a diagnostic or clinical product. The
> bundled demo cohorts are **synthetic** and only test the software.

There are two ways to use it. Both run the same code and give the same results.

| | AppImage (download and run) | Windows installer | Source (inspect and change) |
|---|---|---|---|
| What you get | One file with Python 3.10, every package and gurobipy inside | `imat_tool-1.0.1-Setup.exe`, a per-user installer with everything inside | This folder: all Python code, tests and build scripts |
| Needs | Linux x86_64, glibc 2.27+ (Ubuntu 18.04 or newer) | Windows 10 or 11, 64-bit | Linux x86_64, Python 3.10, internet once for packages |
| Get it | [GitHub release `imat-tool-v1.0.1`](https://github.com/Bioinformatikci/bioinformatics-portfolio-projects/releases/tag/imat-tool-v1.0.1) | Same release; see [`packaging/windows/`](packaging/windows/) | `git clone` this repository |

## Quick start with the AppImage (no installation)

1. Download `imat_tool-1.0.1-x86_64.AppImage` and `SHA256SUMS` from the
   [release page](https://github.com/Bioinformatikci/bioinformatics-portfolio-projects/releases/tag/imat-tool-v1.0.1).
2. Optional check: `sha256sum -c SHA256SUMS` should print `OK`.
3. Make it executable once: `chmod +x imat_tool-1.0.1-x86_64.AppImage`
   (or file properties > Permissions > "Allow executing file as program").
4. Double-click it, or run `./imat_tool-1.0.1-x86_64.AppImage`. The tool opens
   in your browser at a local address (`127.0.0.1`); nothing is uploaded.

Options: `--cli` (terminal version), `--no-browser` (print the address only),
`--port N`. Results, uploads and caches go to `~/imat_tool_results` (change it
with `IMAT_HOME=/path`). If it fails with a FUSE error, install `libfuse2`
(`fuse` on some distributions) or run it with `--appimage-extract-and-run`.

## Quick start on Windows

1. Download `imat_tool-1.0.1-Setup.exe` from the [release page](https://github.com/Bioinformatikci/bioinformatics-portfolio-projects/releases/tag/imat-tool-v1.0.1).
2. Double-click it; no administrator rights are needed. Windows SmartScreen may warn because the
   installer is not code-signed: click "More info", then "Run anyway".
3. Keep the default install folder (`%LOCALAPPDATA%\imat_tool`), then start "Human-GEM iMAT" from the
   Start menu. The tool opens in your browser; keep the console window open while you work.

Results go to `C:\Users\<you>\imat_tool_results`. Details, Gurobi license tips and the Windows test
report are in [`packaging/windows/`](packaging/windows/).

## Quick start from source

```bash
git clone https://github.com/Bioinformatikci/bioinformatics-portfolio-projects.git
cd bioinformatics-portfolio-projects/imat-tool
./start.sh            # browser interface
./start-cli.sh        # or the terminal version
```

The first launch creates a private Python environment in `.venv` inside this
folder and installs the tested package versions (a few minutes, internet needed
once). Your system Python is never modified. Keep the terminal window open while
you work; closing it (or pressing Ctrl+C) stops the tool.

Optional: `./install-desktop-shortcut.sh` adds a "Human-GEM iMAT" entry to the
application menu and a desktop icon (`--uninstall` removes them).

To change the code, edit the Python files and start the tool again. Run the
tests with `.venv/bin/python -m pip install pytest` once, then
`.venv/bin/python -m pytest`. The tests use GLPK and a mock solver, so they need
no Gurobi license. To build your own AppImage, see
[`packaging/linux/appimage/`](packaging/linux/appimage/).

The source launchers support Linux (x86_64). Windows users should use the installer above. macOS is not supported yet.

## Requirements

- **Python 3.10** (source version only; exactly 3.10). The AppImage brings its own. The launcher looks
  for `python3.10`, `python3` (if it is 3.10), uv- and pyenv-managed Pythons.
  Install it with:
  - Fedora: `sudo dnf install python3.10`
  - Ubuntu: `sudo add-apt-repository ppa:deadsnakes/ppa && sudo apt install python3.10 python3.10-venv`
  - Any distro: `uv python install 3.10` (https://docs.astral.sh/uv/)
  - Another interpreter: `IMAT_PYTHON=/path/to/python3.10 ./start.sh`
- **Memory:** each iMAT worker loads the full model (~4-5 GB peak). The tool
  runs 2 workers when at least 12 GB of memory is available, otherwise 1. Override with
  `IMAT_WORKERS=1` or `IMAT_WORKERS=2`.
- **Disk:** about 2 GB for `.venv` (source version) plus space for results.
- **Run time:** iMAT solves one optimisation per sample, so time grows linearly
  with the number of samples. A 20-sample demo took about 16 minutes with Gurobi
  and two workers on 8 CPU cores; plan large cohorts accordingly. Solved samples
  are checkpointed, so a stopped run resumes where it stopped.
- Your system Python is never modified. To reset the environment, delete `.venv`.

## Solver: use Gurobi if you can

**GLPK (free) is supported but very slow on the full Human-GEM model; Gurobi is
strongly recommended.** Expect often more than 10 minutes per sample with GLPK.

- Free academic licenses: https://www.gurobi.com/academia/academic-program-and-licenses/
  Create an account with your university e-mail, request a "Named-User Academic"
  license, and run the `grbgetkey <key>` command shown on the license page
  (`grbgetkey` comes with the Gurobi download from gurobi.com; run it on the
  university network or VPN). It writes `gurobi.lic`, usually to your home folder.
- The tool finds a license in `~/gurobi.lic`, `~/.gurobi/gurobi.lic` or via the
  `GRB_LICENSE_FILE` variable automatically. Otherwise, in the GUI **Solver** step
  choose "Gurobi with a license file", enter the path to `gurobi.lic` and press
  **Check license**. The file stays where it is; do not copy it into this folder.
- The Gurobi Python package (`gurobipy` 11.0.3) is already inside the AppImage.
  The source version installs it into `.venv` when you choose Gurobi (GUI Solver
  step or terminal version); internet access is needed for that once. Without a
  license file, gurobipy only solves small problems, far smaller than Human-GEM.

## Input files

The GUI shows these examples and validates files before a run. The bundled demo
can be loaded with one click.

Expression is a tab-separated `.tsv` or `.tsv.gz` file with one gene per row:

```text
gene_id         gene_name  biotype          sample_01  sample_02
ENSG00000000003 TSPAN6     protein_coding   12.4       11.8
ENSG00000000005 TNMD       protein_coding   8.9        9.1
```

`gene_id` and `biotype` are required; `gene_name` is optional. Sample columns
must be numeric. The tool keeps `protein_coding` rows, computes low/high cutoffs,
and maps Ensembl gene IDs to Human-GEM.

Metadata is tab-separated with exactly `sample_id` and `group` columns:

```text
sample_id  group
sample_01  ctrl
sample_02  Parkinson
```

Use exactly one control group and one case group. Common control labels
(`control`, `ctrl`, `healthy`, `normal`, ...) are detected; otherwise you choose
which group is the control. The case label can be any disease name. Sample IDs
must match the expression columns exactly and use letters, digits, `_`, `-`, `.`.

An optional target list is tab-separated with `sample_id` and `gene_id`
(`reason` optional), e.g. `demo_data/sample_gene_targets_example.tsv`. Targets
must be Human-GEM genes in **case** samples; control targets are rejected.

## Outputs

Everything is written under `results/` in this folder (source version) or
`~/imat_tool_results/` (AppImage, or the folder set with `IMAT_HOME`):

- `results/step2/run_NNN/` - processed expression and reaction scores
- `results/expression_only/run_NNN/` - iMAT matrix, Fisher table, reporter-like
  table, three PNG plots
- `results/target_zeroed/run_NNN/` - target audit, zeroing quality check,
  per-sample reaction changes, iMAT matrix, Fisher and reporter-like tables

Each stage has `summary.txt` (for reading) and `analysis_summary.tsv` (for
tables). In the GUI, **Results history** lists all runs, with "Open results
folder" and "Download zip". iMAT checkpoints are reused when you rerun matching
samples. These are reaction activity results, not exported sample-specific GEM
files.

## Demo data

`demo_data/*_4_control_4_ad*` is a **synthetic** cohort of 4 control + 4 "AD"
samples (plus a 10 + 10 version and a target list). The label "ad" is only an
example; your own data can use any disease label. The **Example results** page
shows a finished Gurobi run of this demo. Demo results are for testing the
software, not biological or clinical findings.

## Interpreting the results

- **Sample size limits the statistics.** Each reaction is tested with a Fisher
  test on active/inactive counts. With 4 vs 4 samples the smallest possible
  p-value is 0.0286, so every reaction with p < 0.05 has exactly that value. The
  reporter-like permutation test then cannot tell subsystems apart, and the tool
  reports the corrected pathway p-values as undefined (`NA`), with a warning in
  `summary.txt`, the log and the GUI. This is why the 4 + 4 demo shows reaction
  changes but no pathway results. Use more samples per group for pathway-level
  results; with 3 vs 3 or fewer no reaction can reach p < 0.05 at all.
- **No direction at pathway level.** The Fisher test is two-sided, so a
  subsystem's reporter-like score combines reactions that became more active
  and reactions that became less active in the case group. Use
  `case_minus_control_activity` in `statistics/fisher_all_reactions.tsv` to see
  the direction of each reaction.
- **What "set to 0" means.** If the expression table contains negative values,
  all values are shifted up so the smallest one becomes 0 before scoring. A
  zeroed gene therefore gets the lowest value in the data set, which on a log
  scale (e.g. log2 TPM + 1) is "not expressed", but on other scales may be far
  below any real measurement. Cutoffs come from the unchanged data, so the
  baseline and zeroed runs use the same thresholds.

## Reaction filter (BH option)

By default (recommended) reactions with Fisher raw p < 0.05 go into the
reporter-like analysis - this is the original method. An advanced option uses
BH-adjusted p < 0.05 instead. **Not recommended:** with small cohorts Fisher
p-values cannot become small enough, so BH usually leaves zero reactions and the
reporter-like step has nothing to analyse. The reporter-like step reports its
own permutation-based corrected p-values.

## Reporter-like analysis

The reporter-like stage is a Python translation of the earlier R calculation:
the Fisher threshold, subsystem aggregation, and 1,000 permutations (seed
20261010) are the same. Python and R use different random permutations, so
corrected p-values can differ slightly near a significance threshold. On the
supplied synthetic 20-sample reference result, all 105 subsystem scores matched
numerically, corrected p-values had Pearson correlation 0.9995, and the top 10
subsystems matched. The number with corrected p < 0.05 was 9 in Python versus 10
in R; one borderline subsystem crossed the threshold.

## Terminal version

```bash
./start-cli.sh                      # or: python3.10 patient_specific_imat_run.py
```

It asks the same questions as the GUI: expression file (Enter = demo), metadata,
control label, solver (it checks Gurobi; otherwise enter a `gurobi.lic` path or
type **No** for GLPK), BH filter (default no), then optionally a target list.

GUI options: `./start.sh --port 8080` (fixed port), `./start.sh --no-browser`
(only print the address).

## Troubleshooting

- **Browser did not open:** copy the address printed in the terminal
  (`Human-GEM iMAT GUI: http://127.0.0.1:PORT`) into your browser.
- **Port in use** (with `--port`): choose another port or omit `--port`; by
  default a free port is picked.
- **Double-click does nothing:** run `./start.sh` in a terminal to see messages;
  make it executable with `chmod +x start.sh start-cli.sh`.
- **"Python 3.10 is required" / not found:** install it (see Requirements).
- **Package installation failed:** check the internet connection, delete `.venv`,
  start again. After moving the folder, deleting `.venv` is also the safest fix.
- **Out of memory / the computer freezes:** close other programs or run with one
  worker: `IMAT_WORKERS=1 ./start.sh`.
- **Gurobi license errors:** "license expired" or "not valid on this host" means
  a new academic key is needed (`grbgetkey`, on the university network or VPN).
  Check that the path points to the `.lic` file itself, not a folder. If Gurobi
  still fails you can choose GLPK (slow).

## Licences and versions

- Human-GEM 1.12.0 (SysBioChalmers), CC BY 4.0: `third_party_licenses/`. Its
  SHA-256 is checked before every iMAT run.
- Python packages are installed from PyPI under their own licences. The exact
  tested versions are in `requirements.txt` and `constraints.txt` (e.g. cobra
  0.26.3 needs pydantic 1; the constraints file keeps installs reproducible).
- This tool: GNU General Public License v3.0 (`LICENSE`). You may use, study,
  change and share it under those terms.
- Gurobi is commercial software with free academic licenses. The AppImage
  contains the `gurobipy` package from PyPI but no license; you need your own
  `gurobi.lic` to solve Human-GEM with Gurobi.
