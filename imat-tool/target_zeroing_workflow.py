"""Run a second iMAT stage after user-selected case sample/gene values become zero."""
from __future__ import annotations

import gc
import os
from pathlib import Path

import numpy as np
import pandas as pd

from expression_only_workflow import internal_groups, read_metadata, solve_two_parts, write_statistics
from expression_step import RESULTS
from pipeline_common import load_model, normalise_gene_id, score_reactions, validate_zeroing, zero_ad_targets


def next_run_dir() -> Path:
    parent = RESULTS / "target_zeroed"
    parent.mkdir(parents=True, exist_ok=True)
    for number in range(1, 10000):
        path = parent / f"run_{number:03d}"
        if not path.exists():
            path.mkdir()
            return path
    raise RuntimeError("Too many target-zeroing runs.")


def read_targets(path: Path, expression: pd.DataFrame, groups: pd.DataFrame) -> pd.DataFrame:
    if not path.is_file():
        raise FileNotFoundError(f"Sample-gene list not found: {path}")
    targets = pd.read_csv(path, sep="\t", dtype=str)
    if not {"sample_id", "gene_id"}.issubset(targets.columns):
        raise ValueError("Target TSV needs sample_id and gene_id columns; reason is optional.")
    if targets.empty or targets[["sample_id", "gene_id"]].isna().any().any():
        raise ValueError("Target TSV needs at least one complete sample_id/gene_id row.")
    targets = targets.copy()
    targets["sample_id"] = targets.sample_id.str.strip()
    targets["gene_id"] = targets.gene_id.map(normalise_gene_id)
    if targets.sample_id.eq("").any() or targets.gene_id.eq("").any():
        raise ValueError("Target sample_id and gene_id values cannot be empty.")
    if targets.duplicated(["sample_id", "gene_id"]).any():
        raise ValueError("Target TSV has duplicate sample_id/gene_id pairs.")
    case_samples = set(groups.loc[groups.group.eq("ad"), "sample_id"].astype(str))
    invalid_samples = sorted(set(targets.sample_id) - case_samples)
    if invalid_samples:
        raise ValueError("Targets must belong to case samples, never controls: " + ", ".join(invalid_samples[:5]))
    missing_genes = sorted(set(targets.gene_id) - set(expression.index))
    if missing_genes:
        raise ValueError("Target genes are absent from Human-GEM mapped expression: " + ", ".join(missing_genes[:5]))
    return targets


def run_target_zeroing(step2: dict[str, object], metadata_path: Path, baseline: dict[str, object],
                       target_path: Path) -> tuple[Path, dict[str, object]]:
    mapped = pd.read_csv(step2["mapped_file"], sep="\t", index_col=0)
    source_groups = read_metadata(metadata_path, mapped.columns.astype(str).tolist(), str(baseline["control_label"]))
    case_label = source_groups.attrs["case_label"]
    groups = internal_groups(source_groups)
    targets = read_targets(target_path, mapped, groups)
    zeroed, audit = zero_ad_targets(mapped, groups, targets, "user_low")
    qc = validate_zeroing(mapped, zeroed, groups, targets)
    baseline_dir = Path(baseline["output"])
    baseline_matrix = pd.read_csv(baseline_dir / "reaction_activity_matrix.tsv", sep="\t", index_col=0)
    baseline_summary = pd.read_csv(baseline_dir / "sample_summary.tsv", sep="\t")
    if baseline_matrix.columns.tolist() != groups.sample_id.tolist() or baseline_matrix.shape[0] != 13070:
        raise RuntimeError("Expression-only matrix does not match the current samples.")
    if not baseline_summary.troppo_status.eq("optimal").all():
        raise RuntimeError("Expression-only sample solutions are incomplete.")
    if baseline_summary.solver.nunique() != 1 or baseline_summary.solver.iloc[0] != baseline["solver"]:
        raise RuntimeError("Expression-only solver does not match the selected solver.")

    output = next_run_dir()
    for directory in ("vectors", "statistics", "reporter"):
        (output / directory).mkdir()
    source_groups.to_csv(output / "input_sample_groups.tsv", sep="\t", index=False)
    source_groups.to_csv(output / "sample_groups.tsv", sep="\t", index=False)
    targets.to_csv(output / "targets_used.tsv", sep="\t", index=False)
    audit.to_csv(output / "zeroing_audit.tsv", sep="\t", index=False)
    qc.to_csv(output / "zeroing_qc.tsv", sep="\t", index=False)
    zeroed.to_csv(output / "human_gem_expression_after_zeroing.tsv", sep="\t", index_label="gene_id")
    pd.read_csv(step2["cutoff_file"], sep="\t").to_csv(output / "expression_cutoffs.tsv", sep="\t", index=False)
    print(f"Set {len(targets)} listed case sample-gene values to 0; control expression is unchanged.", flush=True)
    print(f"Zeroing quality control: {'passed' if bool(qc.at[0, 'passed']) else 'failed'}.", flush=True)

    os.environ["IMAT_SOLVER"] = str(baseline["solver"])
    model = load_model()
    print("Scoring the zeroed expression with COBAMP...", flush=True)
    case_samples = groups.loc[groups.group.eq("ad"), "sample_id"].astype(str).tolist()
    case_groups = groups.loc[groups.group.eq("ad")].reset_index(drop=True)
    case_groups.to_csv(output / "worker_sample_groups.tsv", sep="\t", index=False)
    scores = score_reactions(zeroed[case_samples], model)
    scores.to_csv(output / "reaction_scores.tsv", sep="\t", index_label="reaction_id")
    del model, scores
    gc.collect()

    print(f"Solving iMAT for {len(case_samples)} case samples; reusing {len(groups) - len(case_samples)} control vectors.", flush=True)
    case_matrix, case_summary = solve_two_parts(output, case_groups, str(baseline["solver"]),
                                                 baseline_dir / "checkpoints")
    matrix = baseline_matrix.copy()
    matrix.loc[:, case_samples] = case_matrix.loc[:, case_samples]
    if not matrix.loc[:, groups.loc[groups.group.eq("control"), "sample_id"]].equals(
            baseline_matrix.loc[:, groups.loc[groups.group.eq("control"), "sample_id"]]):
        raise RuntimeError("Control reaction vectors changed.")
    if not matrix.isin([0, 1]).all().all():
        raise RuntimeError("Zeroed-stage reaction matrix is not binary.")
    control_samples = groups.loc[groups.group.eq("control"), "sample_id"].tolist()
    summary = (pd.concat([baseline_summary.loc[baseline_summary.sample_id.isin(control_samples)], case_summary], ignore_index=True)
               .set_index("sample_id").reindex(matrix.columns).rename_axis("sample_id").reset_index())
    if summary.troppo_status.isna().any() or not summary.troppo_status.eq("optimal").all():
        raise RuntimeError("A merged sample solution is missing or non-optimal.")
    summary.loc[summary.sample_id.isin(control_samples), "source"] = "unchanged_baseline"
    if not summary.active_reactions.eq(matrix.sum(axis=0).to_numpy()).all():
        raise RuntimeError("Sample summary does not match the reaction matrix.")
    matrix.to_csv(output / "reaction_activity_matrix.tsv", sep="\t")
    summary["group"] = summary.sample_id.map(source_groups.set_index("sample_id").group)
    summary.to_csv(output / "sample_summary.tsv", sep="\t", index=False)
    for sample in matrix.columns:
        matrix[[sample]].rename(columns={sample: "active"}).to_csv(
            output / "vectors" / f"{sample}.tsv.gz", sep="\t", index_label="reaction_id", compression="gzip")

    changes = pd.DataFrame({
        "sample_id": matrix.columns,
        "group": source_groups.set_index("sample_id").loc[matrix.columns, "group"].to_numpy(),
        "active_before": baseline_matrix.sum(axis=0).to_numpy(),
        "active_after": matrix.sum(axis=0).to_numpy(),
        "reactions_gained": ((baseline_matrix == 0) & (matrix == 1)).sum(axis=0).to_numpy(),
        "reactions_lost": ((baseline_matrix == 1) & (matrix == 0)).sum(axis=0).to_numpy(),
    })
    changes.to_csv(output / "sample_reaction_changes.tsv", sep="\t", index=False)
    if changes.loc[changes.group.eq(baseline["control_label"]), ["reactions_gained", "reactions_lost"]].to_numpy().any():
        raise RuntimeError("Control reaction activity changed.")

    fisher, reporter = write_statistics(output, matrix, groups)
    case_changed = int((matrix[case_samples] != baseline_matrix[case_samples]).any(axis=1).sum())
    metrics = {
        "case_group": case_label, "control_group": baseline["control_label"], "solver": baseline["solver"],
        "samples": len(groups), "control_samples": int(groups.group.eq("control").sum()),
        "case_samples": len(case_samples), "target_pairs": len(targets),
        "changed_expression_cells": int(qc.at[0, "changed_cells"]),
        "control_expression_cells_changed": int(qc.at[0, "control_cells_changed"]),
        "control_reaction_cells_changed": 0,
        "case_reactions_changed_in_any_sample": case_changed,
        "fisher_raw_p_lt_0_05": int(fisher.p_value.lt(0.05).sum()),
        "fisher_bh_p_lt_0_05": int(fisher.p_adjusted_bh.lt(0.05).sum()),
        "reporter_corrected_p_lt_0_05": int(reporter.reporter_p_corrected.lt(0.05).sum()),
        "reporter_bh_p_lt_0_05": int(reporter.reporter_p_adjusted_bh.lt(0.05).sum()),
    }
    pd.DataFrame([metrics]).to_csv(output / "analysis_summary.tsv", sep="\t", index=False)
    summary_text = (
        "Target-zeroed iMAT analysis summary\n"
        f"Case group: {case_label}; control group: {baseline['control_label']}; controls: {metrics['control_samples']}; cases: {metrics['case_samples']}\n"
        f"Solver: {metrics['solver']}; baseline: {baseline_dir.relative_to(RESULTS)}\n"
        f"Target pairs: {metrics['target_pairs']}; expression cells changed to 0: {metrics['changed_expression_cells']}\n"
        "Control expression cells changed: 0; control reaction cells changed: 0\n"
        f"Reactions changed in at least one case: {case_changed}\n"
        f"Fisher reactions: raw p < 0.05 = {metrics['fisher_raw_p_lt_0_05']}; BH p < 0.05 = {metrics['fisher_bh_p_lt_0_05']}\n"
        f"Reporter-like pathways: corrected p < 0.05 = {metrics['reporter_corrected_p_lt_0_05']}; "
        f"BH p < 0.05 = {metrics['reporter_bh_p_lt_0_05']}\n"
        "Files:\n"
        "  targets_used.tsv: validated sample-gene pairs\n"
        "  zeroing_audit.tsv / zeroing_qc.tsv: changes and control checks\n"
        "  human_gem_expression_after_zeroing.tsv: model-mapped expression after changes\n"
        "  vectors/: one reaction vector per sample\n"
        "  reaction_activity_matrix.tsv / sample_summary.tsv: iMAT results\n"
        "  sample_reaction_changes.tsv: activity gains/losses per sample\n"
        "  statistics/fisher_all_reactions.tsv: case versus control Fisher tests\n"
        "  reporter/reporter_like_all_pathways.tsv: pathway results\n"
        "  analysis_summary.tsv: machine-readable counts\n"
    )
    (output / "summary.txt").write_text(summary_text, encoding="utf-8")
    print("Target-zeroed analysis finished. Summary and results:", flush=True)
    print(summary_text, end="", flush=True)
    print(f"Result location: {output}", flush=True)
    return output, metrics
