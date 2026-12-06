# Core API contract (GUI and CLI both use this)

Module: `imat_core.py` (repo root, flat like the other modules). It must import only
the standard library at module import time; heavy modules (pandas, cobra, ...) are
imported inside functions so the GUI starts fast and `bootstrap` can run first.

## Run context
```python
@dataclass
class RunContext:
    log: Callable[[str], None] = print          # one human-readable line per call
    progress: Callable[[str, int, int], None] | None = None   # (stage, done, total)
    cancel: threading.Event | None = None       # set() -> stop ASAP, raise Cancelled
    results_root: Path = RESULTS                # default <repo>/results

class Cancelled(RuntimeError): ...
class InputError(ValueError): ...             # user-fixable input problem, message is shown verbatim
```
Stages passed to `progress`: `"prepare"`, `"score"`, `"imat"`, `"statistics"`,
`"plots"`, `"zeroing"`. For `"imat"`, done/total = samples solved / samples.
Worker lines `"<sample>: TROPPO iMAT n/N (source)"` are parsed into progress calls
(aggregate across both workers). All worker output is forwarded to `ctx.log`.
On cancel: terminate worker processes, keep checkpoints, raise `Cancelled`.

## Functions
```python
inspect_expression(path) -> dict
    # fast validation, writes nothing: {"samples": [...], "genes": int,
    #  "protein_coding": int, "preview": list[dict] (first 5 rows, first 6 columns)}
    # raises InputError with a clear message on any format problem

inspect_metadata(path, samples: list[str] | None = None) -> dict
    # {"labels": [...], "counts": {label: n}, "control_candidates": [...],
    #  "suggested_control": str | None, "problems": [str, ...]}
    # if samples given, report mismatches with expression columns in "problems"

inspect_targets(path, step2: dict, metadata_path, control_label) -> dict
    # {"pairs": int, "samples": [...], "problems": [...]}  (no writing)

gurobi_status(license_path: Path | None = None, probe: bool = True) -> dict
    # {"package": bool, "license_works": bool | None, "message": str}
    # probe=False -> never starts a Gurobi Env (used in tests/dev)

prepare_expression(path, ctx) -> dict        # = expression_step.process_expression info
run_expression_only(step2, metadata_path, solver, control_label, ctx, reaction_filter="raw", workers=None) -> dict  # info dict incl. "output"
run_target_zeroing(step2, metadata_path, baseline_info, targets_path, ctx, reaction_filter=None, workers=None) -> dict  # metrics + "output"; None = same as baseline

list_runs(results_root=None) -> list[dict]
    # newest first: {"kind": "expression_only"|"target_zeroed", "path", "created",
    #  "complete": bool, "summary_text": str|None, "analysis": dict|None,
    #  "figures": [Path], "case_label", "control_label", "solver"}
load_run(path) -> same dict as list_runs entries, plus "tables": {name: Path}
```
`list_runs`/`load_run` entries also carry `"status"` (`"running"`, `"complete"`,
`"cancelled"`, `"failed"`, `"interrupted"`, `"unreadable"`), `"updated"`, `"reaction_filter"`
and, from `run_info.json`, `"step2"`, `"metadata_path"`, `"targets_path"`, `"baseline"`.

## Run bookkeeping and safety
- `<run>/run_info.json` is written at start (`status="running"`, `pid`, `host`) and refreshed
  every 30 s (`updated`); it ends as `complete`, `cancelled` or `failed`. A `running` run
  whose pid is no longer alive on the same host is reported as **`interrupted`** (e.g. PC
  shut down). A run folder that cannot be read is listed as `unreadable` and never breaks
  `list_runs`.
- One analysis at a time per results folder: `run_expression_only`/`run_target_zeroing` hold
  an OS lock on `<results_root>/.imat_run.lock` (fcntl on POSIX, msvcrt on Windows, pid file
  otherwise). If a live process holds it they raise `InputError("Another analysis is already
  running in this results folder (pid N). ...")`. A lock left by a dead process is reused.
- iMAT workers die with their parent: Linux `PR_SET_PDEATHSIG(SIGTERM)` (fires when the
  thread that started them exits), plus an `atexit` hook (and a SIGTERM handler when the
  core runs in the main thread) that terminates every active worker.
- `workers`: 1 or 2 worker processes; `None` = env `IMAT_WORKERS`, else 2 when at least
  ~12 GB RAM is known to be available (Linux `/proc/meminfo` MemAvailable), otherwise 1.

## Checkpoint reuse
For each sample the solver looks for a checkpoint whose input fingerprint (reaction
scores + cutoffs), reaction count **and solver** all match, in this order:
1. the run's own `checkpoints/` folder;
2. the explicit reuse folder (target zeroing: the baseline run's `checkpoints/`);
3. checkpoints of earlier runs of the same kind in the same results folder, newest
   (highest run number) first.
The first match is copied into the run's own folder (`source="reused"`). MOCK checkpoints
are never used by GLPK/GUROBI runs and vice versa; legacy checkpoints without a solver
field count as GUROBI.
`solver` is `"GUROBI"`, `"GLPK"`, or `"MOCK"`. `"MOCK"` is only accepted when env
`IMAT_ALLOW_MOCK=1`; it replaces only the TROPPO solve with a fast deterministic
fake (seeded by sample fingerprint) and labels every output `solver=MOCK`. It exists
for tests and GUI development; the GUI never offers it unless `IMAT_ALLOW_MOCK=1`.

## Generic case label
Internally groups are `"control"` and `"case"` (never `"ad"`). Output columns:
`case_present, case_absent, control_present, control_absent, odds_ratio, p_value,
p_adjusted_bh, case_minus_control_activity`. Summaries, plots and the GUI show the
user's own labels (e.g. "Parkinson"). `sample_groups.tsv` keeps the user's labels.

## Unchanged
Numbers must be identical to the original code for: step2 outputs, reaction scores,
iMAT input vectors, Fisher (values), reporter-like (values), zeroing audit/QC.

## Reaction filter for reporter-like (user decision 2026-11-06)
`reaction_filter="raw"` (DEFAULT, recommended): altered reactions = Fisher raw
p < 0.05 -> reporter-like. This is exactly the original behaviour.
`reaction_filter="bh"` (optional, NOT recommended): altered reactions = Fisher
BH-adjusted p < 0.05 -> reporter-like (same reporter math, only the input set differs;
with small cohorts it often leaves zero reactions -> say so clearly).
Headline summaries (summary.txt, analysis_summary.tsv, CLI, GUI cards) report the
raw-based numbers and do NOT show BH counts unless reaction_filter="bh". The BH
column may stay in fisher_all_reactions.tsv for transparency. Record the chosen
filter in analysis_summary.tsv and the reporter manifest.

## Workers
`workers=None` -> env IMAT_WORKERS -> auto (2 if MemAvailable >= 12 GB else 1).
Each worker loads Human-GEM (~4-5 GB peak with Gurobi). Splitting never changes results.
