"""Run a second iMAT stage after user-selected case sample/gene values become zero."""
from __future__ import annotations

import gc
from pathlib import Path

import pandas as pd

from expression_only_workflow import (check_reaction_filter, headline_counts, headline_lines, info_counts,
                                      internal_groups, make_run_folders, read_metadata, reporter_input_count,
                                      resolve_workers, score_with_progress, solve_two_parts, step2_record,
                                      write_statistics, write_vectors)
from expression_step import next_run_dir
from imat_core import InputError, RunContext, ensure_context, tracked, write_run_info
from plots import draw_zeroed_figures
from common import normalise_gene_id
from pipeline_common import load_model, validate_zeroing, zero_case_targets


def check_targets(path: Path, expression: pd.DataFrame,
                  groups: pd.DataFrame) -> tuple[pd.DataFrame | None, list[str]]:
    """Validate a target TSV; return (normalised targets or None, problems in check order)."""
    path = Path(path)
    if not path.is_file():
        raise InputError(f"Sample-gene list not found: {path}")
    try:
        targets = pd.read_csv(path, sep="\t", dtype=str)
    except (OSError, UnicodeDecodeError, pd.errors.ParserError, pd.errors.EmptyDataError) as exc:
        raise InputError(f"Sample-gene list could not be read as a tab-separated table: {exc}") from exc
    if not {"sample_id", "gene_id"}.issubset(targets.columns):
        raise InputError("Target TSV needs sample_id and gene_id columns; reason is optional.")
    if targets.empty or targets[["sample_id", "gene_id"]].isna().any().any():
        return None, ["Target TSV needs at least one complete sample_id/gene_id row."]
    targets = targets.copy()
    targets["sample_id"] = targets.sample_id.str.strip()
    targets["gene_id"] = targets.gene_id.map(normalise_gene_id)
    if targets.sample_id.eq("").any() or targets.gene_id.eq("").any():
        return None, ["Target sample_id and gene_id values cannot be empty."]
    problems = []
    duplicated = targets.loc[targets.duplicated(["sample_id", "gene_id"]), ["sample_id", "gene_id"]]
    if not duplicated.empty:
        pairs = [f"{row.sample_id}:{row.gene_id}" for row in duplicated.drop_duplicates().itertuples(index=False)]
        problems.append("Target TSV has duplicate sample_id/gene_id pairs: " + ", ".join(pairs[:5]))
    case_samples = set(groups.loc[groups.group.eq("case"), "sample_id"].astype(str))
    control_samples = set(groups.loc[groups.group.eq("control"), "sample_id"].astype(str))
    invalid_samples = sorted(set(targets.sample_id) - case_samples)
    if invalid_samples:
        controls = [sample for sample in invalid_samples if sample in control_samples]
        unknown = [sample for sample in invalid_samples if sample not in control_samples]
        message = "Targets must belong to case samples, never controls: " + ", ".join(invalid_samples[:5])
        detail = []
        if controls:
            detail.append(f"{len(controls)} control sample(s)")
        if unknown:
            detail.append(f"{len(unknown)} sample(s) not in the metadata")
        problems.append(message + " (" + "; ".join(detail) + ")")
    missing_genes = sorted(set(targets.gene_id) - set(expression.index))
    if missing_genes:
        problems.append("Target genes are absent from Human-GEM mapped expression: " + ", ".join(missing_genes[:5]))
    return targets, problems


def read_targets(path: Path, expression: pd.DataFrame, groups: pd.DataFrame) -> pd.DataFrame:
    targets, problems = check_targets(path, expression, groups)
    if problems:
        raise InputError(problems[0])
    return targets


def run_target_zeroing(step2: dict[str, object], metadata_path: Path, baseline: dict[str, object],
                       target_path: Path, ctx: RunContext | None = None,
                       reaction_filter: str | None = None,
                       workers: int | None = None) -> tuple[Path, dict[str, object]]:
    """reaction_filter=None uses the baseline run's filter (raw when it is unknown)."""
    ctx = ensure_context(ctx)
    reaction_filter = check_reaction_filter(reaction_filter if reaction_filter is not None
                                            else baseline.get("reaction_filter"))
    workers = resolve_workers(workers)
    mapped = pd.read_csv(step2["mapped_file"], sep="\t", index_col=0)
    source_groups = read_metadata(Path(metadata_path), mapped.columns.astype(str).tolist(), str(baseline["control_label"]))
    case_label = source_groups.attrs["case_label"]
    groups = internal_groups(source_groups)
    targets = read_targets(Path(target_path), mapped, groups)
    ctx.report("zeroing", 0, 1)
    zeroed, audit = zero_case_targets(mapped, groups, targets, "user_low")
    qc = validate_zeroing(mapped, zeroed, groups, targets)
    ctx.report("zeroing", 1, 1)
    baseline_dir = Path(baseline["output"])
    baseline_matrix = pd.read_csv(baseline_dir / "reaction_activity_matrix.tsv", sep="\t", index_col=0)
    baseline_summary = pd.read_csv(baseline_dir / "sample_summary.tsv", sep="\t", dtype={"sample_id": str})
    if baseline_matrix.columns.tolist() != groups.sample_id.tolist() or baseline_matrix.shape[0] != 13070:
        raise RuntimeError("Expression-only matrix does not match the current samples.")
    if not baseline_summary.troppo_status.eq("optimal").all():
        raise RuntimeError("Expression-only sample solutions are incomplete.")
    if baseline_summary.solver.nunique() != 1 or baseline_summary.solver.iloc[0] != baseline["solver"]:
        raise RuntimeError("Expression-only solver does not match the selected solver.")

    ctx.check_cancel()
    output = next_run_dir(ctx.results_root, "target_zeroed")
    write_run_info(output, kind="target_zeroed", status="running", solver=str(baseline["solver"]),
                   case_label=case_label, control_label=str(baseline["control_label"]),
                   reaction_filter=reaction_filter,
                   metadata_path=str(Path(metadata_path).resolve()), step2=step2_record(step2),
                   targets_path=str(Path(target_path).resolve()), baseline=str(baseline_dir))
    return output, tracked(output, lambda: _target_zeroing(
        output, step2, baseline, baseline_dir, baseline_matrix, baseline_summary, source_groups, groups, case_label,
        targets, audit, qc, zeroed, ctx, reaction_filter, workers))


def _target_zeroing(output: Path, step2: dict[str, object], baseline: dict[str, object], baseline_dir: Path,
                    baseline_matrix: pd.DataFrame, baseline_summary: pd.DataFrame,
                    source_groups: pd.DataFrame, groups: pd.DataFrame, case_label: str,
                    targets: pd.DataFrame, audit: pd.DataFrame, qc: pd.DataFrame, zeroed: pd.DataFrame,
                    ctx: RunContext, reaction_filter: str = "raw",
                    workers: int | None = None) -> dict[str, object]:
    control_label = str(baseline["control_label"])
    solver = str(baseline["solver"])
    make_run_folders(output)
    source_groups.to_csv(output / "sample_groups.tsv", sep="\t", index=False)
    targets.to_csv(output / "targets_used.tsv", sep="\t", index=False)
    audit.to_csv(output / "zeroing_audit.tsv", sep="\t", index=False)
    qc.to_csv(output / "zeroing_qc.tsv", sep="\t", index=False)
    zeroed.to_csv(output / "human_gem_expression_after_zeroing.tsv", sep="\t", index_label="gene_id")
    pd.read_csv(step2["cutoff_file"], sep="\t").to_csv(output / "expression_cutoffs.tsv", sep="\t", index=False)
    ctx.log(f"Set {len(targets)} listed {case_label} sample-gene values to 0; {control_label} expression is unchanged.")
    ctx.log("Zeroing quality control: passed.")  # validate_zeroing raises when it fails

    ctx.log(f"Loading verified Human-GEM model with {solver}...")
    model = load_model(solver)
    ctx.check_cancel()
    ctx.log("Scoring the zeroed expression with COBAMP...")
    case_samples = groups.loc[groups.group.eq("case"), "sample_id"].astype(str).tolist()
    case_groups = groups.loc[groups.group.eq("case")].reset_index(drop=True)
    case_groups.to_csv(output / "worker_sample_groups.tsv", sep="\t", index=False)
    scores = score_with_progress(zeroed[case_samples], model, ctx)
    scores.to_csv(output / "reaction_scores.tsv", sep="\t", index_label="reaction_id")
    del model, scores
    gc.collect()

    ctx.log(f"Solving iMAT for {len(case_samples)} {case_label} samples; "
            f"reusing {len(groups) - len(case_samples)} {control_label} vectors.")
    case_matrix, case_summary = solve_two_parts(output, case_groups, solver, baseline_dir / "checkpoints", ctx,
                                                workers)
    matrix = baseline_matrix.copy()
    matrix.loc[:, case_samples] = case_matrix.loc[:, case_samples]
    control_samples = groups.loc[groups.group.eq("control"), "sample_id"].tolist()
    if not matrix.loc[:, control_samples].equals(baseline_matrix.loc[:, control_samples]):
        raise RuntimeError("Control reaction vectors changed.")
    if not matrix.isin([0, 1]).all().all():
        raise RuntimeError("Zeroed-stage reaction matrix is not binary.")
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
    write_vectors(output, matrix)

    changes = pd.DataFrame({
        "sample_id": matrix.columns,
        "group": source_groups.set_index("sample_id").loc[matrix.columns, "group"].to_numpy(),
        "active_before": baseline_matrix.sum(axis=0).to_numpy(),
        "active_after": matrix.sum(axis=0).to_numpy(),
        "reactions_gained": ((baseline_matrix == 0) & (matrix == 1)).sum(axis=0).to_numpy(),
        "reactions_lost": ((baseline_matrix == 1) & (matrix == 0)).sum(axis=0).to_numpy(),
    })
    changes.to_csv(output / "sample_reaction_changes.tsv", sep="\t", index=False)
    if changes.loc[changes.group.eq(control_label), ["reactions_gained", "reactions_lost"]].to_numpy().any():
        raise RuntimeError("Control reaction activity changed.")

    fisher, reporter = write_statistics(output, matrix, groups, ctx, reaction_filter)
    case_changed = int((matrix[case_samples] != baseline_matrix[case_samples]).any(axis=1).sum())

    ctx.check_cancel()
    ctx.log("Creating four target-zeroed plots...")
    draw_zeroed_figures(output / "figures", changes, groups, fisher, reporter, reporter_input_count(output),
                        case_label, control_label, reaction_filter,
                        lambda done, total: ctx.report("plots", done, total))
    metrics = {
        "case_group": case_label, "control_group": control_label, "solver": solver,
        "samples": len(groups), "control_samples": int(groups.group.eq("control").sum()),
        "case_samples": len(case_samples), "target_pairs": len(targets),
        "changed_expression_cells": int(qc.at[0, "changed_cells"]),
        "control_expression_cells_changed": int(qc.at[0, "control_cells_changed"]),
        "control_reaction_cells_changed": 0,
        "case_reactions_changed_in_any_sample": case_changed,
        **headline_counts(fisher, reporter, reaction_filter),
    }
    pd.DataFrame([metrics]).to_csv(output / "analysis_summary.tsv", sep="\t", index=False)
    summary_text = (
        "Target-zeroed iMAT analysis summary\n"
        f"Case group: {case_label}; control group: {control_label}; controls: {metrics['control_samples']}; cases: {metrics['case_samples']}\n"
        f"Solver: {metrics['solver']}; baseline: {baseline_dir}\n"
        f"Target pairs: {metrics['target_pairs']}; expression cells changed to 0: {metrics['changed_expression_cells']}\n"
        "Control expression cells changed: 0; control reaction cells changed: 0\n"
        f"Reactions changed in at least one {case_label} sample: {case_changed}\n"
        + headline_lines(metrics, case_label, control_label) +
        "Files:\n"
        "  targets_used.tsv: validated sample-gene pairs\n"
        "  zeroing_audit.tsv / zeroing_qc.tsv: changes and control checks\n"
        "  human_gem_expression_after_zeroing.tsv: model-mapped expression after changes\n"
        "  vectors/: one reaction vector per sample\n"
        "  reaction_activity_matrix.tsv / sample_summary.tsv: iMAT results\n"
        "  sample_reaction_changes.tsv: activity gains/losses per sample\n"
        f"  statistics/fisher_all_reactions.tsv: {case_label} versus {control_label} Fisher tests\n"
        "  reporter/reporter_like_all_pathways.tsv: pathway results\n"
        "  figures/: active_reactions_before_after.png, reaction_changes.png, fisher_reactions.png, "
        "reporter_pathways.png\n"
        "  analysis_summary.tsv: machine-readable counts\n"
    )
    (output / "summary.txt").write_text(summary_text, encoding="utf-8")
    ctx.log("Target-zeroed analysis finished. Summary and results:")
    for line in summary_text.rstrip("\n").splitlines():
        ctx.log(line)
    ctx.log(f"Result location: {output}")
    return dict(metrics, **info_counts(metrics), workers=workers)
