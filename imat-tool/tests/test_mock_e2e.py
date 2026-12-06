"""End-to-end run through imat_core with the MOCK solver (only TROPPO's solve is faked).

Uses the 4 control + 4 AD demo relabelled as healthy / Parkinson.
"""
from __future__ import annotations

import os
import threading
from pathlib import Path

import pandas as pd
import pytest

import imat_core
from conftest import DEMO

pytestmark = pytest.mark.slow
CASE, CONTROL = "Parkinson", "healthy"


def worker_processes(run_dir: Path) -> list[int]:
    """PIDs of live iMAT worker processes for run_dir (Linux /proc)."""
    pids = []
    for entry in Path("/proc").iterdir():
        if not entry.name.isdigit():
            continue
        try:
            command = (entry / "cmdline").read_bytes().split(b"\0")
            state = (entry / "stat").read_text().split()[2]
        except OSError:
            continue
        if b"--worker" in command and str(run_dir).encode() in command and state != "Z":
            pids.append(int(entry.name))
    return pids


@pytest.fixture(scope="module")
def mock_env():
    previous = {key: os.environ.get(key) for key in ("IMAT_ALLOW_MOCK", "IMAT_SOLVER", "IMAT_WORKERS")}
    os.environ["IMAT_ALLOW_MOCK"] = "1"
    os.environ["IMAT_WORKERS"] = "2"  # MOCK workers are small; exercise the two-worker path
    os.environ["IMAT_SOLVER"] = "GLPK"
    yield
    for key, value in previous.items():
        if value is None:
            os.environ.pop(key, None)
        else:
            os.environ[key] = value


@pytest.fixture(scope="module")
def run(tmp_path_factory, mock_env):
    base = tmp_path_factory.mktemp("mock_e2e")
    metadata = pd.read_csv(DEMO / "metadata_4_control_4_ad.tsv", sep="\t")
    metadata["group"] = metadata.group.map({"control": CONTROL, "ad": CASE})
    metadata_path = base / "metadata.tsv"
    metadata.to_csv(metadata_path, sep="\t", index=False)
    events, logs = [], []
    ctx = imat_core.RunContext(log=logs.append, progress=lambda *event: events.append(event),
                               results_root=base / "results")
    step2 = imat_core.prepare_expression(DEMO / "expression_4_control_4_ad.tsv.gz", ctx)
    info = imat_core.run_expression_only(step2, metadata_path, "MOCK", CONTROL, ctx)
    zero_events = len(events)
    zeroed = imat_core.run_target_zeroing(step2, metadata_path, info,
                                          DEMO / "sample_gene_targets_example.tsv", ctx)
    return {"base": base, "step2": step2, "metadata": metadata_path, "info": info, "zeroed": zeroed,
            "events": events, "zero_events": zero_events, "logs": logs, "ctx": ctx}


def test_expression_only_outputs(run):
    out = Path(run["info"]["output"])
    assert out.parent == run["base"] / "results" / "expression_only"
    for name in ("reaction_activity_matrix.tsv", "sample_summary.tsv", "sample_groups.tsv",
                 "analysis_summary.tsv", "summary.txt", "statistics/fisher_all_reactions.tsv",
                 "statistics/fisher_for_reporter.tsv", "reporter/reporter_like_all_pathways.tsv",
                 "run_info.json"):
        assert (out / name).is_file(), name
    assert not (out / "input_sample_groups.tsv").exists()
    assert len(list((out / "vectors").glob("*.tsv.gz"))) == 8
    figures = sorted(path.name for path in (out / "figures").glob("*.png"))
    assert figures == ["active_reactions.png", "fisher_reactions.png", "reporter_pathways.png"]
    assert all((out / "figures" / name).stat().st_size > 1000 for name in figures)
    matrix = pd.read_csv(out / "reaction_activity_matrix.tsv", sep="\t", index_col=0)
    assert matrix.shape == (13070, 8) and matrix.isin([0, 1]).all().all()
    assert 0.3 < matrix.to_numpy().mean() < 0.5


def test_generic_columns_and_labels(run):
    out = Path(run["info"]["output"])
    fisher = pd.read_csv(out / "statistics" / "fisher_all_reactions.tsv", sep="\t")
    assert fisher.columns.tolist() == ["reaction_id", "case_present", "case_absent", "control_present",
                                       "control_absent", "odds_ratio", "p_value", "p_adjusted_bh",
                                       "case_minus_control_activity"]
    assert fisher.p_value.lt(0.05).sum() > 0  # MOCK keeps group-dependent reactions
    groups = pd.read_csv(out / "sample_groups.tsv", sep="\t")
    assert set(groups.group) == {CASE, CONTROL}
    summary = pd.read_csv(out / "sample_summary.tsv", sep="\t")
    assert set(summary.group) == {CASE, CONTROL} and summary.solver.eq("MOCK").all()
    text = (out / "summary.txt").read_text()
    assert f"Control group: {CONTROL} (4); case group: {CASE} (4)" in text
    assert "Solver: MOCK" in text and "BH" not in text
    assert "Reporter-like input: reactions with raw p < 0.05" in text
    analysis = pd.read_csv(out / "analysis_summary.tsv", sep="\t")
    assert analysis.reaction_filter.tolist() == ["raw"]
    assert not [column for column in analysis.columns if "bh" in column]
    assert run["info"]["reaction_filter"] == "raw" and "fisher_bh" not in run["info"]
    assert run["info"]["workers"] == 2
    for name in ("statistics/fisher_all_reactions.tsv", "statistics/fisher_for_reporter.tsv",
                 "sample_summary.tsv", "analysis_summary.tsv", "worker_sample_groups.tsv"):
        frame = pd.read_csv(out / name, sep="\t")
        assert not any(column.startswith("ad_") for column in frame.columns), name
    internal = pd.read_csv(out / "worker_sample_groups.tsv", sep="\t")
    assert set(internal.group) == {"case", "control"}


def test_progress_reached_imat_total(run):
    events = run["events"][:run["zero_events"]]
    imat = [event for event in events if event[0] == "imat"]
    assert imat[0] == ("imat", 0, 8) and imat[-1] == ("imat", 8, 8)
    assert [done for _, done, _ in imat] == list(range(9))
    stages = [event[0] for event in events]
    for stage in ("prepare", "score", "imat", "statistics", "plots"):
        assert stage in stages
    assert ("plots", 3, 3) in events
    assert any("TROPPO iMAT" in line and line.startswith("[part ") for line in run["logs"])


def test_target_zeroing(run):
    out = Path(run["zeroed"]["output"])
    baseline = Path(run["info"]["output"])
    assert out.parent == run["base"] / "results" / "target_zeroed"
    assert run["zeroed"]["target_pairs"] == 2 and run["zeroed"]["solver"] == "MOCK"
    before = pd.read_csv(baseline / "reaction_activity_matrix.tsv", sep="\t", index_col=0)
    after = pd.read_csv(out / "reaction_activity_matrix.tsv", sep="\t", index_col=0)
    controls = [f"control_{i:03d}" for i in range(1, 5)]
    pd.testing.assert_frame_equal(before[controls], after[controls])
    qc = pd.read_csv(out / "zeroing_qc.tsv", sep="\t")
    assert bool(qc.passed.iloc[0]) and int(qc.control_cells_changed.iloc[0]) == 0
    changes = pd.read_csv(out / "sample_reaction_changes.tsv", sep="\t")
    assert changes.loc[changes.group.eq(CONTROL), ["reactions_gained", "reactions_lost"]].to_numpy().sum() == 0
    text = (out / "summary.txt").read_text()
    assert f"Case group: {CASE}; control group: {CONTROL}" in text
    assert f"{CASE} versus {CONTROL} Fisher tests" in text and "BH" not in text
    assert run["zeroed"]["reaction_filter"] == "raw"  # inherited from the baseline
    figures = sorted(path.name for path in (out / "figures").glob("*.png"))
    assert figures == ["active_reactions_before_after.png", "fisher_reactions.png", "reaction_changes.png",
                       "reporter_pathways.png"]
    assert all((out / "figures" / name).stat().st_size > 1000 for name in figures)
    assert "figures/: active_reactions_before_after.png" in text
    zero_events = run["events"][run["zero_events"]:]
    assert ("plots", 4, 4) in zero_events
    assert ("zeroing", 1, 1) in zero_events and ("imat", 4, 4) in zero_events


def test_list_and_load_runs(run):
    runs = imat_core.list_runs(run["base"] / "results")
    assert [entry["kind"] for entry in runs] == ["target_zeroed", "expression_only"]
    for entry in runs:
        assert entry["complete"] and entry["solver"] == "MOCK"
        assert entry["case_label"] == CASE and entry["control_label"] == CONTROL
        assert entry["analysis"]["case_group"] == CASE and CASE in entry["summary_text"]
    assert [path.name for path in runs[1]["figures"]] == ["active_reactions.png", "fisher_reactions.png",
                                                         "reporter_pathways.png"]
    assert [path.name for path in runs[0]["figures"]] == ["active_reactions_before_after.png", "reaction_changes.png",
                                                         "fisher_reactions.png", "reporter_pathways.png"]
    loaded = imat_core.load_run(runs[1]["path"])
    assert loaded["tables"]["fisher"].is_file() and loaded["step2"]["mapped_file"]
    with pytest.raises(imat_core.InputError):
        imat_core.load_run(run["base"] / "missing")


def test_cancel_terminates_workers(run):
    cancel = threading.Event()
    seen = []

    def progress(stage, done, total):
        seen.append((stage, done, total))
        if stage == "imat" and done >= 1:
            cancel.set()

    ctx = imat_core.RunContext(log=lambda line: None, progress=progress, cancel=cancel,
                               results_root=run["base"] / "cancel_results")
    with pytest.raises(imat_core.Cancelled):
        imat_core.run_expression_only(run["step2"], run["metadata"], "MOCK", CONTROL, ctx)
    out = run["base"] / "cancel_results" / "expression_only" / "run_001"
    assert worker_processes(out) == []
    assert not list((out / "checkpoints").glob("*.tmp"))
    assert any(stage == "imat" and done >= 1 for stage, done, _ in seen)
    assert not (out / "summary.txt").exists()
    entry = imat_core.load_run(out)
    assert entry["complete"] is False and entry["status"] == "cancelled"


def test_cancel_before_start(run):
    cancel = threading.Event()
    cancel.set()
    ctx = imat_core.RunContext(log=lambda line: None, cancel=cancel, results_root=run["base"] / "never")
    with pytest.raises(imat_core.Cancelled):
        imat_core.prepare_expression(DEMO / "expression_4_control_4_ad.tsv.gz", ctx)
    assert not (run["base"] / "never").exists()


def _non_png_hashes(*folders: Path) -> dict[str, str]:
    import hashlib
    return {str(path): hashlib.sha256(path.read_bytes()).hexdigest()
            for folder in folders for path in sorted(folder.rglob("*"))
            if path.is_file() and path.suffix != ".png"}


def test_regenerate_figures_from_saved_tables(run):
    runs = [Path(run["info"]["output"]), Path(run["zeroed"]["output"])]
    before = _non_png_hashes(*runs)
    originals = {path: path.read_bytes() for folder in runs for path in (folder / "figures").glob("*.png")}
    for folder in runs:
        for figure in (folder / "figures").glob("*.png"):
            figure.unlink()
    events = []
    ctx = imat_core.RunContext(log=lambda line: None, progress=lambda *event: events.append(event))
    redrawn = [imat_core.regenerate_figures(folder, ctx) for folder in runs]
    assert [path.name for path in redrawn[0]] == ["active_reactions.png", "fisher_reactions.png",
                                                  "reporter_pathways.png"]
    assert [path.name for path in redrawn[1]] == ["active_reactions_before_after.png", "reaction_changes.png",
                                                  "fisher_reactions.png", "reporter_pathways.png"]
    assert _non_png_hashes(*runs) == before  # no table, summary or run_info changed
    for path, content in originals.items():  # same tables -> same pictures as drawn during the run
        assert path.read_bytes() == content, path.name
    assert ("plots", 3, 3) in events and ("plots", 4, 4) in events


def test_regenerate_figures_cli_errors(tmp_path):
    import subprocess
    import sys
    from conftest import ROOT
    missing = tmp_path / "expression_only" / "run_001"
    missing.mkdir(parents=True)
    result = subprocess.run([sys.executable, "-B", "-m", "imat_core", "regenerate-figures", str(missing)],
                            cwd=ROOT, capture_output=True, text=True)
    assert result.returncode == 2
    assert "Group labels are unknown" in result.stderr
