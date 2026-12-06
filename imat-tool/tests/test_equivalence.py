"""New code vs the ORIGINAL snapshot, without any iMAT solve.

The original modules run in a separate interpreter (tests/original_reference.py)
that writes only into a pytest temporary folder.
"""
from __future__ import annotations

import json
import os
import pickle
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest

from conftest import DATA, DEMO, ORIGINAL, ROOT

EXPRESSIONS = {"one_v_one": DATA / "expression_1_control_1_ad.tsv.gz",
               "demo_4v4": DEMO / "expression_4_control_4_ad.tsv.gz"}
RENAME = {"ad_present": "case_present", "ad_absent": "case_absent"}


def synthetic_matrix() -> tuple[pd.DataFrame, pd.DataFrame]:
    """Fixed 0/1 matrix over all Human-GEM reactions; 6 case vs 6 control, some strong contrasts."""
    reactions = pd.read_csv(ROOT / "reference" / "model_index.tsv.gz", sep="\t").reaction_id
    rng = np.random.RandomState(7)
    samples = [f"control_{i:02d}" for i in range(6)] + [f"case_{i:02d}" for i in range(6)]
    base = rng.uniform(0.1, 0.9, size=len(reactions))
    case_p, control_p = base.copy(), base.copy()
    strong = rng.uniform(size=len(reactions)) < 0.15
    case_p[strong], control_p[strong] = 0.95, 0.05
    probabilities = np.column_stack([np.repeat(control_p[:, None], 6, axis=1),
                                     np.repeat(case_p[:, None], 6, axis=1)])
    values = (rng.uniform(size=probabilities.shape) < probabilities).astype(np.int8)
    matrix = pd.DataFrame(values, index=pd.Index(reactions, name="reaction_id"), columns=samples)
    groups = pd.DataFrame({"sample_id": samples, "group": ["control"] * 6 + ["case"] * 6})
    return matrix, groups


@pytest.fixture(scope="session")
def reference(tmp_path_factory):
    """Run original + new code once per session. Human-GEM is loaded once per side, then released."""
    if not ORIGINAL.is_dir():
        pytest.skip("Original snapshot ../imat_tool_original is not available.")
    base = tmp_path_factory.mktemp("equivalence")
    matrix, groups = synthetic_matrix()
    matrix.to_pickle(base / "matrix.pkl")
    groups.to_pickle(base / "groups.pkl")
    inputs = {"expressions": {name: str(path) for name, path in EXPRESSIONS.items()},
              "score": True, "matrix": str(base / "matrix.pkl"), "groups": str(base / "groups.pkl"),
              "zeroing": {"expression": "demo_4v4", "metadata": str(DEMO / "metadata_4_control_4_ad.tsv"),
                          "targets": str(DEMO / "sample_gene_targets_example.tsv")}}
    (base / "inputs.json").write_text(json.dumps(inputs), encoding="utf-8")
    original_out = base / "original"
    original_out.mkdir()
    env = dict(os.environ, IMAT_SOLVER="GLPK", PYTHONDONTWRITEBYTECODE="1")
    env.pop("IMAT_ALLOW_MOCK", None)
    completed = subprocess.run(
        [sys.executable, "-B", str(ROOT / "tests" / "original_reference.py"), str(ORIGINAL),
         str(original_out), str(base / "inputs.json")],
        cwd=ORIGINAL, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=1800)
    assert completed.returncode == 0, completed.stdout[-4000:]
    with (original_out / "original.pkl").open("rb") as stream:
        old = pickle.load(stream)

    import expression_step
    import pipeline_common
    new = {"step2": {}, "scores": {}}
    for name, path in EXPRESSIONS.items():
        _, info = expression_step.process_expression(path, base / "new_results")
        new["step2"][name] = info
    model = pipeline_common.load_model("GLPK")
    for name, info in new["step2"].items():
        mapped = pd.read_csv(info["mapped_file"], sep="\t", index_col=0)
        new["scores"][name] = pipeline_common.score_reactions(mapped, model)
    del model
    import gc
    gc.collect()
    return {"old": old, "new": new, "base": base, "matrix": matrix, "groups": groups}


@pytest.mark.slow
@pytest.mark.parametrize("name", list(EXPRESSIONS))
@pytest.mark.parametrize("key", ["protein_file", "cutoff_file", "mapped_file"])
def test_step2_files_identical(reference, name, key):
    old = open(reference["old"]["step2"][name][key], "rb").read()
    new = open(reference["new"]["step2"][name][key], "rb").read()
    assert old == new


@pytest.mark.slow
@pytest.mark.parametrize("name", list(EXPRESSIONS))
def test_step2_info_identical(reference, name):
    old, new = reference["old"]["step2"][name], reference["new"]["step2"][name]
    for key in ("samples", "protein_genes", "mapped_genes", "low", "high", "shift"):
        assert str(new[key]) == old[key], key


@pytest.mark.slow
@pytest.mark.parametrize("name", list(EXPRESSIONS))
def test_reaction_scores_identical(reference, name):
    old, new = reference["old"]["scores"][name], reference["new"]["scores"][name]
    assert old.index.equals(new.index) and old.columns.equals(new.columns)
    pd.testing.assert_frame_equal(old, new, check_exact=True)
    a, b = old.to_numpy(dtype=float), new.to_numpy(dtype=float)
    assert np.array_equal(np.isnan(a), np.isnan(b))
    assert np.array_equal(a[~np.isnan(a)], b[~np.isnan(b)])


@pytest.mark.slow
def test_imat_input_vectors_identical(reference):
    """The per-sample iMAT input (reindexed scores + cutoffs) has the same fingerprint."""
    from pipeline_common import score_fingerprint
    name = "demo_4v4"
    cutoffs = (reference["new"]["step2"][name]["low"], reference["new"]["step2"][name]["high"])
    old, new = reference["old"]["scores"][name], reference["new"]["scores"][name]
    for sample in new.columns:
        assert (score_fingerprint(old[sample].to_numpy(dtype=float), cutoffs)
                == score_fingerprint(new[sample].to_numpy(dtype=float), cutoffs))


def _new_statistics(reference):
    from expression_only_workflow import write_statistics
    from imat_core import RunContext
    out = reference["base"] / "new_statistics"
    if not (out / "reporter" / "reporter_like_all_pathways.tsv").is_file():
        out.mkdir(exist_ok=True)
        write_statistics(out, reference["matrix"], reference["groups"], RunContext(log=lambda line: None))
    return out


@pytest.mark.slow
def test_fisher_bh_identical(reference):
    out = _new_statistics(reference)
    new = pd.read_csv(out / "statistics" / "fisher_all_reactions.tsv", sep="\t")
    old = reference["old"]["fisher"].drop(columns=["ad_minus_control_activity"]).rename(columns=RENAME)
    assert new.columns.tolist() == ["reaction_id", "case_present", "case_absent", "control_present",
                                    "control_absent", "odds_ratio", "p_value", "p_adjusted_bh",
                                    "case_minus_control_activity"]
    old_written = pd.read_csv(reference["base"] / "original" / "statistics_run" / "statistics" /
                              "fisher_all_reactions.tsv", sep="\t")
    old_written = old_written.drop(columns=["ad_minus_control_activity"]).rename(columns=RENAME)
    pd.testing.assert_frame_equal(old_written, new, check_exact=True)
    assert old["p_value"].lt(0.05).sum() > 100  # the synthetic matrix has real contrasts


@pytest.mark.slow
def test_reporter_like_identical(reference):
    out = _new_statistics(reference)
    old_dir = reference["base"] / "original" / "statistics_run" / "reporter"
    for name in ("reporter_like.tsv", "reporter_like_all_pathways.tsv", "differentially_altered_paths.tsv",
                 "fisher_reactions_p_lt_0_05.tsv", "unmatched_reactions.tsv"):
        assert (old_dir / name).read_bytes() == (out / "reporter" / name).read_bytes(), name
    old_manifest = pd.read_csv(old_dir / "reporter_like_run_manifest.tsv", sep="\t")
    new_manifest = pd.read_csv(out / "reporter" / "reporter_like_run_manifest.tsv", sep="\t")
    assert new_manifest.pop("reaction_filter").tolist() == ["raw"]
    pd.testing.assert_frame_equal(old_manifest, new_manifest, check_exact=True)
    reporter = pd.read_csv(out / "reporter" / "reporter_like_all_pathways.tsv", sep="\t")
    assert reporter.reporter_p_corrected.notna().any()
    old_source = pd.read_csv(old_dir.parent / "statistics" / "fisher_for_reporter.tsv", sep="\t").rename(columns=RENAME)
    new_source = pd.read_csv(out / "statistics" / "fisher_for_reporter.tsv", sep="\t")
    pd.testing.assert_frame_equal(old_source, new_source, check_exact=True)


@pytest.mark.slow
def test_zeroing_identical(reference):
    from expression_only_workflow import internal_groups, read_metadata
    from pipeline_common import validate_zeroing, zero_case_targets
    from target_zeroing_workflow import read_targets
    old = reference["old"]["zeroing"]
    mapped = pd.read_csv(reference["new"]["step2"]["demo_4v4"]["mapped_file"], sep="\t", index_col=0)
    source = read_metadata(DEMO / "metadata_4_control_4_ad.tsv", mapped.columns.astype(str).tolist())
    groups = internal_groups(source)
    assert set(groups.group) == {"case", "control"}
    targets = read_targets(DEMO / "sample_gene_targets_example.tsv", mapped, groups)
    after, audit = zero_case_targets(mapped, groups, targets, "user_low")
    qc = validate_zeroing(mapped, after, groups, targets)
    pd.testing.assert_frame_equal(old["targets"], targets, check_exact=True)
    pd.testing.assert_frame_equal(old["after"], after, check_exact=True)
    pd.testing.assert_frame_equal(old["audit"], audit, check_exact=True)
    pd.testing.assert_frame_equal(old["qc"], qc, check_exact=True)
    assert bool(qc.at[0, "passed"]) and int(qc.at[0, "changed_cells"]) == 2



BASELINES = [ORIGINAL / "results" / "expression_only" / "run_003",
             ORIGINAL / "results" / "target_zeroed" / "run_001"]


@pytest.mark.parametrize("run_dir", BASELINES, ids=lambda path: f"{path.parent.name}/{path.name}")
def test_statistics_match_original_gurobi_baseline(run_dir, tmp_path):
    """Recompute Fisher + reporter-like from the saved original (Gurobi) matrix; read-only there."""
    if not (run_dir / "summary.txt").is_file():
        pytest.skip(f"Original baseline not available: {run_dir}")
    from expression_only_workflow import write_statistics
    from imat_core import RunContext
    matrix = pd.read_csv(run_dir / "reaction_activity_matrix.tsv", sep="\t", index_col=0)
    old_groups = pd.read_csv(run_dir / "worker_sample_groups.tsv", sep="\t") \
        if (run_dir / "worker_sample_groups.tsv").is_file() else None
    source = pd.read_csv(run_dir / "sample_groups.tsv", sep="\t")
    control = pd.read_csv(run_dir / "analysis_summary.tsv", sep="\t").control_group.iloc[0]
    labels = source.set_index("sample_id").group.loc[list(matrix.columns)].to_numpy()
    groups = pd.DataFrame({"sample_id": list(matrix.columns),
                           "group": np.where(labels == control, "control", "case")})
    if old_groups is not None and set(old_groups.group) == {"ad", "control"} and len(old_groups) == len(groups):
        assert old_groups.replace({"group": {"ad": "case"}}).set_index("sample_id").group.to_dict() \
            == groups.set_index("sample_id").group.to_dict()
    write_statistics(tmp_path, matrix, groups, RunContext(log=lambda line: None))
    old_fisher = pd.read_csv(run_dir / "statistics" / "fisher_all_reactions.tsv", sep="\t")
    old_fisher = old_fisher.drop(columns=["ad_minus_control_activity"]).rename(columns=RENAME)
    new_fisher = pd.read_csv(tmp_path / "statistics" / "fisher_all_reactions.tsv", sep="\t")
    pd.testing.assert_frame_equal(old_fisher, new_fisher, check_exact=True)
    old_source = pd.read_csv(run_dir / "statistics" / "fisher_for_reporter.tsv", sep="\t").rename(columns=RENAME)
    pd.testing.assert_frame_equal(old_source, pd.read_csv(tmp_path / "statistics" / "fisher_for_reporter.tsv",
                                                          sep="\t"), check_exact=True)
    for name in ("reporter_like.tsv", "reporter_like_all_pathways.tsv", "differentially_altered_paths.tsv",
                 "fisher_reactions_p_lt_0_05.tsv", "unmatched_reactions.tsv"):
        assert (run_dir / "reporter" / name).read_bytes() == (tmp_path / "reporter" / name).read_bytes(), name
