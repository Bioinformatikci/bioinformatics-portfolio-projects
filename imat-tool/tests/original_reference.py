"""Run the ORIGINAL (pre-refactor) modules and pickle their outputs for comparison.

Executed in a separate interpreter by tests/test_equivalence.py:
    python -B tests/original_reference.py ORIGINAL_ROOT OUT_DIR INPUTS_JSON
Every write goes to OUT_DIR; the original folder is only read (-B: no __pycache__).
"""
from __future__ import annotations

import json
import os
import pickle
import sys
from pathlib import Path

original, out = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve()
inputs = json.loads(Path(sys.argv[3]).read_text(encoding="utf-8"))
os.environ["IMAT_SOLVER"] = "GLPK"  # never Gurobi
sys.dont_write_bytecode = True
sys.path.insert(0, str(original))
os.chdir(original)

import pandas as pd  # noqa: E402

import expression_step  # noqa: E402
import expression_only_workflow  # noqa: E402
import pipeline_common  # noqa: E402
import target_zeroing_workflow  # noqa: E402

for module in (expression_step, expression_only_workflow, pipeline_common, target_zeroing_workflow):
    module.RESULTS = out / "results"

results = {"step2": {}, "scores": {}}
for name, path in inputs["expressions"].items():
    folder, info = expression_step.process_expression(Path(path))
    results["step2"][name] = {key: str(value) for key, value in info.items()}

if inputs.get("score"):
    model = pipeline_common.load_model()
    for name, info in results["step2"].items():
        mapped = pd.read_csv(info["mapped_file"], sep="\t", index_col=0)
        results["scores"][name] = pipeline_common.score_reactions(mapped, model)
    del model

# Fisher + BH + reporter-like on a fixed synthetic 0/1 matrix (original "ad" schema).
matrix = pd.read_pickle(inputs["matrix"])
groups = pd.read_pickle(inputs["groups"]).replace({"group": {"case": "ad"}})
stats_dir = out / "statistics_run"
stats_dir.mkdir(parents=True)
fisher, reporter = expression_only_workflow.write_statistics(stats_dir, matrix, groups)
results["fisher"], results["reporter"] = fisher, reporter

# Zeroing on the 4v4 demo.
zero = inputs["zeroing"]
mapped = pd.read_csv(results["step2"][zero["expression"]]["mapped_file"], sep="\t", index_col=0)
source = expression_only_workflow.read_metadata(Path(zero["metadata"]), mapped.columns.astype(str).tolist())
zgroups = expression_only_workflow.internal_groups(source)
targets = target_zeroing_workflow.read_targets(Path(zero["targets"]), mapped, zgroups)
after, audit = pipeline_common.zero_ad_targets(mapped, zgroups, targets, "user_low")
qc = pipeline_common.validate_zeroing(mapped, after, zgroups, targets)
results["zeroing"] = {"targets": targets, "after": after, "audit": audit, "qc": qc}

with (out / "original.pkl").open("wb") as stream:
    pickle.dump(results, stream)
print("original reference done", flush=True)
