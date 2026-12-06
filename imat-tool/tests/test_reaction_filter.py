"""reaction_filter="raw" (default) vs "bh" for the reporter-like input; worker count."""
from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from imat_core import InputError, RunContext


def contrast_matrix(per_group: int, seed: int = 3) -> tuple[pd.DataFrame, pd.DataFrame]:
    reactions = pd.read_csv(__import__("conftest").ROOT / "reference" / "model_index.tsv.gz", sep="\t").reaction_id
    rng = np.random.RandomState(seed)
    strong = rng.uniform(size=len(reactions)) < 0.1
    case_p = np.where(strong, 0.97, 0.5)
    control_p = np.where(strong, 0.03, 0.5)
    values = np.column_stack([rng.uniform(size=(len(reactions), per_group)) < control_p[:, None],
                              rng.uniform(size=(len(reactions), per_group)) < case_p[:, None]]).astype(np.int8)
    samples = [f"c{i}" for i in range(per_group)] + [f"p{i}" for i in range(per_group)]
    matrix = pd.DataFrame(values, index=pd.Index(reactions, name="reaction_id"), columns=samples)
    groups = pd.DataFrame({"sample_id": samples, "group": ["control"] * per_group + ["case"] * per_group})
    return matrix, groups


@pytest.fixture(scope="module")
def ten_v_ten():
    return contrast_matrix(10)


def run_stats(tmp_path, matrix, groups, reaction_filter):
    from expression_only_workflow import write_statistics
    logs = []
    fisher, reporter = write_statistics(tmp_path, matrix, groups, RunContext(log=logs.append), reaction_filter)
    return fisher, reporter, logs


def test_bh_selects_exactly_bh_significant_reactions(tmp_path, ten_v_ten):
    matrix, groups = ten_v_ten
    fisher, reporter, logs = run_stats(tmp_path, matrix, groups, "bh")
    expected = set(fisher.loc[fisher.p_adjusted_bh.lt(0.05), "reaction_id"])
    assert 0 < len(expected) < int(fisher.p_value.lt(0.05).sum())
    source = pd.read_csv(tmp_path / "statistics" / "fisher_for_reporter.tsv", sep="\t")
    assert set(source.reaction_id) == expected
    used = pd.read_csv(tmp_path / "reporter" / "fisher_reactions_p_lt_0_05.tsv", sep="\t")
    assert set(used.reaction_id) == expected
    manifest = pd.read_csv(tmp_path / "reporter" / "reporter_like_run_manifest.tsv", sep="\t")
    assert manifest.reaction_filter.tolist() == ["bh"]
    assert manifest.fisher_threshold.tolist() == ["p_adjusted_bh < 0.05"]
    assert any(f"BH-adjusted p < 0.05): {len(expected)}" in line for line in logs)
    # Same reporter math: equals the raw path run on the hand-filtered Fisher table.
    from reporter_like import FISHER_COLUMNS
    from pipeline_common import SEED
    from reporter_like import run_reporter_like
    by_hand = tmp_path / "by_hand"
    by_hand.mkdir()
    fisher.loc[fisher.p_adjusted_bh.lt(0.05), FISHER_COLUMNS].to_csv(by_hand / "f.tsv", sep="\t", index=False)
    run_reporter_like(by_hand / "f.tsv", tmp_path / "reaction_subsystem.tsv", by_hand, SEED)
    assert (by_hand / "reporter_like.tsv").read_bytes() == (tmp_path / "reporter" / "reporter_like.tsv").read_bytes()


def test_raw_is_default_and_uses_all_raw_significant(tmp_path, ten_v_ten):
    from expression_only_workflow import write_statistics
    matrix, groups = ten_v_ten
    fisher, _ = write_statistics(tmp_path, matrix, groups, RunContext(log=lambda line: None))
    used = pd.read_csv(tmp_path / "reporter" / "fisher_reactions_p_lt_0_05.tsv", sep="\t")
    assert set(used.reaction_id) == set(fisher.loc[fisher.p_value.lt(0.05), "reaction_id"])
    source = pd.read_csv(tmp_path / "statistics" / "fisher_for_reporter.tsv", sep="\t")
    assert len(source) == len(fisher)


def test_bh_with_no_reactions_finishes_cleanly(tmp_path):
    from plots import plot_reporter
    matrix, groups = contrast_matrix(2)
    fisher, reporter, logs = run_stats(tmp_path, matrix, groups, "bh")
    assert fisher.p_adjusted_bh.ge(0.05).all()
    assert reporter.empty
    assert pd.read_csv(tmp_path / "reporter" / "reporter_like_all_pathways.tsv", sep="\t").empty
    assert any("the reporter-like table will be empty" in line for line in logs)
    plot_reporter(reporter, tmp_path / "reporter.png")
    assert (tmp_path / "reporter.png").stat().st_size > 1000


def test_headlines_hide_bh_unless_selected():
    from expression_only_workflow import headline_counts, headline_lines, info_counts
    fisher = pd.DataFrame({"p_value": [0.01, 0.02, 0.5], "p_adjusted_bh": [0.03, 0.06, 0.9]})
    reporter = pd.DataFrame({"reporter_p_corrected": [0.01, 0.2], "reporter_p_adjusted_bh": [0.02, 0.2]})
    raw = headline_counts(fisher, reporter, "raw")
    assert raw == {"reaction_filter": "raw", "fisher_raw_p_lt_0_05": 2, "reporter_corrected_p_lt_0_05": 1,
                   "reporter_corrected_p_undefined": 0}
    assert "BH" not in headline_lines(raw, "PD", "healthy")
    assert info_counts(raw) == {"reaction_filter": "raw", "fisher_raw": 2, "reporter_corrected": 1}
    bh = headline_counts(fisher, reporter, "bh")
    assert bh["fisher_bh_p_lt_0_05"] == 1 and "reporter_bh_p_lt_0_05" not in bh
    assert "BH-adjusted p < 0.05 = 1" in headline_lines(bh, "PD", "healthy")
    assert info_counts(bh)["fisher_bh"] == 1


def test_invalid_reaction_filter():
    from expression_only_workflow import check_reaction_filter
    assert check_reaction_filter(None) == "raw" and check_reaction_filter("BH") == "bh"
    with pytest.raises(InputError):
        check_reaction_filter("fdr")


def test_resolve_workers(monkeypatch):
    import expression_only_workflow as workflow
    monkeypatch.delenv("IMAT_WORKERS", raising=False)
    monkeypatch.setattr(workflow, "available_memory", lambda: 16 * 1024 ** 3)
    assert workflow.resolve_workers() == 2
    monkeypatch.setattr(workflow, "available_memory", lambda: 6 * 1024 ** 3)
    assert workflow.resolve_workers() == 1
    monkeypatch.setattr(workflow, "available_memory", lambda: None)
    assert workflow.resolve_workers() == 1  # unknown memory -> safe single worker
    monkeypatch.setenv("IMAT_WORKERS", "1")
    assert workflow.resolve_workers() == 1
    assert workflow.resolve_workers(2) == 2
    monkeypatch.setenv("IMAT_WORKERS", "x")
    with pytest.raises(InputError):
        workflow.resolve_workers()
    with pytest.raises(InputError):
        workflow.resolve_workers(3)


def test_split_samples():
    from expression_only_workflow import split_samples
    assert split_samples(list("abcde")) == [["a", "b"], ["c", "d", "e"]]
    assert split_samples(list("abcde"), 1) == [list("abcde")]
    assert split_samples(["a"], 2) == [["a"]]


def test_identical_fisher_p_values_give_undefined_reporter_p(tmp_path):
    """4 vs 4: every p < 0.05 is the Fisher floor 0.0286, so permutation cannot test any subsystem."""
    from reporter_like import run_reporter_like, undefined_pathway_count
    from expression_only_workflow import headline_counts, headline_lines
    floor = 2 / 70
    fisher = pd.DataFrame({"reaction_id": [f"R{i}" for i in range(8)], "case_present": 4, "case_absent": 0,
                           "control_present": 0, "control_absent": 4, "odds_ratio": np.inf,
                           "p_value": [floor] * 6 + [1.0, 0.5]})
    annotation = pd.DataFrame({"reaction_id": [f"R{i}" for i in range(8)],
                               "SUBSYSTEM": ["A", "A", "A", "B", "B", "C", "C", "C"]})
    fisher.to_csv(tmp_path / "fisher.tsv", sep="\t", index=False)
    annotation.to_csv(tmp_path / "annotation.tsv", sep="\t", index=False)
    run_reporter_like(tmp_path / "fisher.tsv", tmp_path / "annotation.tsv", tmp_path / "out", 1)
    reporter = pd.read_csv(tmp_path / "out" / "reporter_like.tsv", sep="\t")
    assert len(reporter) == 3
    assert reporter.p_path_corrected.isna().all() and reporter.pvalue_path_corrected.isna().all()
    assert undefined_pathway_count(reporter) == 3
    renamed = reporter.rename(columns={"pvalue_path_corrected": "reporter_p_corrected"})
    counts = headline_counts(fisher, renamed, "raw")
    assert counts["reporter_corrected_p_lt_0_05"] == 0 and counts["reporter_corrected_p_undefined"] == 3
    assert "undefined corrected p: 3" in headline_lines(counts, "ad", "control")


def test_distinct_fisher_p_values_keep_defined_reporter_p(tmp_path):
    from reporter_like import run_reporter_like
    fisher = pd.DataFrame({"reaction_id": [f"R{i}" for i in range(6)], "case_present": 1, "case_absent": 1,
                           "control_present": 1, "control_absent": 1, "odds_ratio": 1.0,
                           "p_value": [0.001, 0.01, 0.02, 0.03, 0.04, 0.045]})
    annotation = pd.DataFrame({"reaction_id": [f"R{i}" for i in range(6)], "SUBSYSTEM": ["A", "A", "B", "B", "C", "C"]})
    fisher.to_csv(tmp_path / "fisher.tsv", sep="\t", index=False)
    annotation.to_csv(tmp_path / "annotation.tsv", sep="\t", index=False)
    run_reporter_like(tmp_path / "fisher.tsv", tmp_path / "annotation.tsv", tmp_path / "out", 1)
    reporter = pd.read_csv(tmp_path / "out" / "reporter_like.tsv", sep="\t")
    assert reporter.p_path_corrected.notna().all()
