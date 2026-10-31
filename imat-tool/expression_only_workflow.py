"""Run the expression-only iMAT, statistics, and plots for one cohort."""
from __future__ import annotations

import argparse
import gc
import os
import re
import subprocess
import sys
import threading
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from expression_step import INDEX, MODEL, RESULTS, ROOT, TOY_METADATA
from control_labels import control_candidates
from pipeline_common import SEED, _bh, load_model, run_fisher, score_reactions, solve_imat_matrix
from reporter_like import run_reporter_like


def read_metadata(path: Path, samples: list[str], control_label: str | None = None) -> pd.DataFrame:
    if not path.is_file():
        raise FileNotFoundError(f"Sample metadata not found: {path}")
    groups = pd.read_csv(path, sep="\t")
    if groups.columns.tolist() != ["sample_id", "group"]:
        raise ValueError("Metadata must have exactly these columns: sample_id, group")
    if groups.sample_id.isna().any() or groups.sample_id.duplicated().any():
        raise ValueError("Metadata sample_id values must be unique and nonempty.")
    if not groups.sample_id.map(lambda value: isinstance(value, str) and
                                re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", value) is not None).all():
        raise ValueError("Sample IDs must be safe file names using letters, digits, _, - or .")
    if groups.group.isna().any() or not groups.group.map(lambda value: isinstance(value, str) and bool(value.strip())).all():
        raise ValueError("Metadata group values must be nonempty labels.")
    if set(groups.sample_id) != set(samples) or len(groups) != len(samples):
        raise ValueError("Metadata sample IDs must match the expression columns exactly.")
    labels = groups.group.drop_duplicates().tolist()
    if control_label is None:
        candidates = control_candidates(labels)
        if len(candidates) != 1:
            raise ValueError("Control group could not be identified uniquely; specify its label.")
        control_label = candidates[0]
    case_labels = set(labels) - {control_label}
    if control_label not in labels or len(case_labels) != 1:
        raise ValueError("Metadata needs one control label and exactly one other case label.")
    ordered = groups.set_index("sample_id").loc[samples].reset_index()
    ordered.attrs["case_label"] = next(iter(case_labels))
    ordered.attrs["control_label"] = control_label
    return ordered


def internal_groups(groups: pd.DataFrame) -> pd.DataFrame:
    """Keep the user's disease label in metadata; use ad for the Fisher schema."""
    result = groups.copy()
    control_label = groups.attrs["control_label"]
    control_mask = result.group.eq(control_label)
    result.loc[~control_mask, "group"] = "ad"
    result.loc[control_mask, "group"] = "control"
    return result


def next_run_dir() -> Path:
    parent = RESULTS / "expression_only"
    parent.mkdir(parents=True, exist_ok=True)
    for number in range(1, 10000):
        path = parent / f"run_{number:03d}"
        if not path.exists():
            path.mkdir()
            return path
    raise RuntimeError("Too many expression-only runs.")


def split_samples(samples: list[str]) -> list[list[str]]:
    """Keep sample order and use one or two workers according to IMAT_WORKERS."""
    if not samples:
        raise ValueError("At least one sample is required.")
    raw_workers = os.environ.get("IMAT_WORKERS", "2").strip()
    if raw_workers not in {"1", "2"}:
        raise ValueError("IMAT_WORKERS must be 1 or 2.")
    if len(samples) == 1 or raw_workers == "1":
        return [samples]
    middle = len(samples) // 2
    return [samples[:middle], samples[middle:]]


def previous_checkpoints(current: Path) -> Path | None:
    for path in sorted(current.parent.glob("run_*/checkpoints"), reverse=True):
        if path.parent != current and any(path.glob("*.json")):
            return path
    return None


def worker(output: Path, part: int, solver: str, reuse: Path | None) -> None:
    os.environ["IMAT_SOLVER"] = solver
    worker_groups = output / "worker_sample_groups.tsv"
    groups = pd.read_csv(worker_groups if worker_groups.exists() else output / "sample_groups.tsv", sep="\t")
    samples = split_samples(groups.sample_id.astype(str).tolist())[part]
    shard_groups = groups.set_index("sample_id").loc[samples].reset_index()
    cutoffs = pd.read_csv(output / "expression_cutoffs.tsv", sep="\t").set_index("metric").value
    scores = pd.read_csv(output / "reaction_scores.tsv", sep="\t", index_col=0,
                         usecols=["reaction_id", *samples])[samples]
    print(f"Starting part {part + 1}: {len(samples)} samples ({samples[0]} ... {samples[-1]})", flush=True)
    model = load_model()
    matrix, summary = solve_imat_matrix(
        scores, shard_groups, model, (float(cutoffs["low_cutoff"]), float(cutoffs["high_cutoff"])),
        output / "checkpoints", reuse,
    )
    shard_dir = output / "shards"
    matrix.to_csv(shard_dir / f"part_{part}_matrix.tsv", sep="\t")
    summary.to_csv(shard_dir / f"part_{part}_summary.tsv", sep="\t", index=False)
    print(f"Part {part + 1} finished: {len(samples)} sample vectors", flush=True)


def solve_two_parts(output: Path, groups: pd.DataFrame, solver: str,
                    reuse_from: Path | None = None) -> tuple[pd.DataFrame, pd.DataFrame]:
    parts = split_samples(groups.sample_id.astype(str).tolist())
    (output / "shards").mkdir()
    reuse = previous_checkpoints(output) or reuse_from
    print(f"Starting {len(parts)} concurrent worker(s): " + " + ".join(str(len(part)) for part in parts), flush=True)
    if reuse is not None:
        print(f"Matching prior checkpoints may be reused from {reuse}", flush=True)

    processes = []
    readers = []

    def forward(stream, number: int) -> None:
        for line in stream:
            print(f"[part {number + 1}] {line.rstrip()}", flush=True)

    try:
        for number in range(len(parts)):
            command = [sys.executable, "-B", str(Path(__file__).resolve()), "--worker",
                       str(output), str(number), solver]
            if reuse is not None:
                command.append(str(reuse))
            process = subprocess.Popen(command, cwd=ROOT, stdout=subprocess.PIPE,
                                       stderr=subprocess.STDOUT, text=True, bufsize=1)
            processes.append(process)
            reader = threading.Thread(target=forward, args=(process.stdout, number), daemon=True)
            reader.start()
            readers.append(reader)
        codes = [process.wait() for process in processes]
        for reader in readers:
            reader.join()
        if any(code != 0 for code in codes):
            raise RuntimeError(f"iMAT worker exit codes: {codes}. Checkpoints were retained in {output}.")
    except BaseException:
        for process in processes:
            if process.poll() is None:
                process.terminate()
        raise

    matrices = [pd.read_csv(output / "shards" / f"part_{number}_matrix.tsv", sep="\t", index_col=0)
                for number in range(len(parts))]
    summaries = [pd.read_csv(output / "shards" / f"part_{number}_summary.tsv", sep="\t")
                 for number in range(len(parts))]
    reaction_ids = matrices[0].index
    if any(not matrix.index.equals(reaction_ids) for matrix in matrices):
        raise RuntimeError("Worker reaction orders differ.")
    if any(matrix.columns.tolist() != part for matrix, part in zip(matrices, parts)):
        raise RuntimeError("Worker sample assignment differs from the planned split.")
    matrix = pd.concat(matrices, axis=1).loc[:, groups.sample_id.astype(str).tolist()]
    summary = (pd.concat(summaries, ignore_index=True).set_index("sample_id")
               .reindex(matrix.columns).rename_axis("sample_id").reset_index())
    if (summary.sample_id.duplicated().any() or not summary.troppo_status.eq("optimal").all()
            or not summary.solver.eq(solver).all()
            or not summary.active_reactions.eq(matrix.sum(axis=0).to_numpy()).all()):
        raise RuntimeError("Merged iMAT summaries do not match the reaction matrix.")
    matrix.index.name = "reaction_id"
    return matrix, summary


def reaction_subsystems(path: Path) -> None:
    index = pd.read_csv(INDEX, sep="\t", compression="gzip")
    annotation = index.assign(SUBSYSTEM=index.subsystems.str.split(";"))[["reaction_id", "SUBSYSTEM"]].explode("SUBSYSTEM")
    if len(annotation) != 13071:
        raise ValueError("Unexpected Human-GEM reaction-subsystem index.")
    annotation.to_csv(path, sep="\t", index=False)


SYNTHETIC_NOTE = "Synthetic practice data: software demonstration, not a biological finding."


def save_plot(fig: plt.Figure, path: Path, note: str = "") -> None:
    fig.tight_layout()
    if note:
        fig.subplots_adjust(top=0.88)
        fig.text(0.5, 0.965, note, ha="center", va="center", fontsize=9,
                 fontweight="bold", color="#a33b1f")
    fig.savefig(path, dpi=150, facecolor="white")
    plt.close(fig)


def plot_activity(summary: pd.DataFrame, path: Path, control_label: str, case_label: str, note: str = "") -> None:
    fig, ax = plt.subplots(figsize=(8, 5))
    for position, (group, color) in enumerate((("control", "#2f7181"), ("ad", "#d6784c")), 1):
        values = summary.loc[summary.group.eq(group), "active_reactions"].to_numpy()
        ax.boxplot(values, positions=[position], widths=0.45, showfliers=False)
        ax.scatter(np.full(len(values), position), values, color=color, alpha=0.75, s=22, label=group)
    ax.set_xticks([1, 2], [control_label, case_label])
    ax.set_ylabel("Active reactions per sample")
    ax.set_title("Expression-only iMAT reaction activity")
    ax.grid(axis="y", alpha=0.25)
    ax.text(0.01, -0.18, "Interpret these contrasts in the context of the supplied cohort.",
            transform=ax.transAxes, fontsize=8)
    save_plot(fig, path, note)


def plot_fisher(fisher: pd.DataFrame, path: Path, note: str = "") -> None:
    top = fisher.nsmallest(15, "p_value").iloc[::-1]
    fig, ax = plt.subplots(figsize=(9, 6))
    ax.barh(top.reaction_id.astype(str), -np.log10(top.p_value.clip(lower=1e-300)), color="#2f7181")
    ax.axvline(-np.log10(0.05), color="#d6784c", linestyle="--", label="Raw p = 0.05")
    ax.set_xlabel("-log10(Fisher raw p-value)")
    ax.set_title("Top reaction-level Fisher contrasts")
    ax.legend(frameon=False)
    ax.text(0.01, -0.12, "Two-sided case versus control Fisher test.",
            transform=ax.transAxes, fontsize=8)
    save_plot(fig, path, note)


def plot_reporter(reporter: pd.DataFrame, path: Path, note: str = "") -> None:
    valid = reporter.dropna(subset=["reporter_p_corrected"]).nsmallest(12, "reporter_p_corrected").iloc[::-1]
    fig, ax = plt.subplots(figsize=(10, 6))
    if valid.empty:
        ax.axis("off")
        ax.text(0.5, 0.5, "No reporter-like pathway could be scored", ha="center", va="center")
    else:
        names = [name if len(name) <= 58 else name[:55] + "..." for name in valid.subsystem.astype(str)]
        ax.barh(names, -np.log10(valid.reporter_p_corrected.clip(lower=1e-300)), color="#d6784c")
        ax.axvline(-np.log10(0.05), color="#173349", linestyle="--", label="Corrected p = 0.05")
        ax.set_xlabel("-log10(reporter-like corrected p-value)")
        ax.legend(frameon=False)
    ax.set_title("Reporter-like subsystem results")
    ax.text(0.01, -0.12, "Reporter-like Python method; 1,000 permutations.",
            transform=ax.transAxes, fontsize=8)
    save_plot(fig, path, note)


def write_statistics(output: Path, matrix: pd.DataFrame, groups: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Write Fisher and Python reporter-like outputs for either stage."""
    (output / "statistics").mkdir(exist_ok=True)
    (output / "reporter").mkdir(exist_ok=True)
    print("Running reaction-level Fisher tests...", flush=True)
    fisher = run_fisher(matrix, groups)
    ad = groups.loc[groups.group.eq("ad"), "sample_id"].tolist()
    control = groups.loc[groups.group.eq("control"), "sample_id"].tolist()
    fisher["ad_minus_control_activity"] = (
        matrix[ad].mean(axis=1) - matrix[control].mean(axis=1)
    ).reindex(fisher.reaction_id).to_numpy()
    fisher["case_minus_control_activity"] = fisher["ad_minus_control_activity"]
    fisher.to_csv(output / "statistics" / "fisher_all_reactions.tsv", sep="\t", index=False)
    source_columns = ["reaction_id", "ad_present", "ad_absent", "control_present",
                      "control_absent", "odds_ratio", "p_value"]
    reporter_source = output / "statistics" / "fisher_for_reporter.tsv"
    fisher[source_columns].to_csv(reporter_source, sep="\t", index=False)
    annotation = output / "reaction_subsystem.tsv"
    reaction_subsystems(annotation)

    print("Running the reporter-like Python method (1,000 permutations)...", flush=True)
    run_reporter_like(reporter_source, annotation, output / "reporter", SEED)
    archived = pd.read_csv(output / "reporter" / "reporter_like.tsv", sep="\t")
    reporter = archived.rename(columns={
        "SUBSYSTEM": "subsystem", "freq": "reaction_count", "zsum": "z_sum",
        "p_path": "reporter_score", "uncorrected_pvalue_path": "reporter_p_uncorrected",
        "mean_correction": "permutation_mean", "sd_correction": "permutation_sd",
        "p_path_corrected": "reporter_score_corrected", "pvalue_path_corrected": "reporter_p_corrected",
    })
    for column in reporter.columns.difference(["subsystem"]):
        reporter[column] = pd.to_numeric(reporter[column], errors="coerce")
    reporter["reporter_p_adjusted_bh"] = np.nan
    finite = reporter.reporter_p_corrected.notna()
    if finite.any():
        reporter.loc[finite, "reporter_p_adjusted_bh"] = _bh(
            reporter.loc[finite, "reporter_p_corrected"].to_numpy(dtype=float))
    reporter.to_csv(output / "reporter" / "reporter_like_all_pathways.tsv", sep="\t", index=False)
    return fisher, reporter


def run_expression_only(step2: dict[str, object], metadata_path: Path, solver: str,
                        control_label: str | None = None) -> tuple[Path, dict[str, object]]:
    """Use current pipeline functions for the baseline expression-only branch."""
    if solver not in {"GUROBI", "GLPK"}:
        raise ValueError("Solver must be GUROBI or GLPK.")
    if not MODEL.is_file():
        raise FileNotFoundError(f"Human-GEM SBML model is missing: {MODEL}")
    mapped = pd.read_csv(step2["mapped_file"], sep="\t", index_col=0)
    cutoffs = pd.read_csv(step2["cutoff_file"], sep="\t").set_index("metric").value
    low, high = float(cutoffs["low_cutoff"]), float(cutoffs["high_cutoff"])
    source_groups = read_metadata(metadata_path, mapped.columns.astype(str).tolist(), control_label)
    case_label = source_groups.attrs["case_label"]
    control_label = source_groups.attrs["control_label"]
    groups = internal_groups(source_groups)
    os.environ["IMAT_SOLVER"] = solver
    output = next_run_dir()
    (output / "vectors").mkdir()
    (output / "statistics").mkdir()
    (output / "reporter").mkdir()
    (output / "figures").mkdir()
    source_groups.to_csv(output / "sample_groups.tsv", sep="\t", index=False)
    groups.to_csv(output / "worker_sample_groups.tsv", sep="\t", index=False)
    source_groups.to_csv(output / "input_sample_groups.tsv", sep="\t", index=False)
    pd.DataFrame({"metric": ["low_cutoff", "high_cutoff"], "value": [low, high]}).to_csv(
        output / "expression_cutoffs.tsv", sep="\t", index=False)
    print(f"Loading verified Human-GEM model with {solver}...", flush=True)
    model = load_model()
    print("Scoring gene-reaction rules with COBAMP...", flush=True)
    scores = score_reactions(mapped, model)
    scores.to_csv(output / "reaction_scores.tsv", sep="\t", index_label="reaction_id")
    del model, scores
    gc.collect()
    print(f"Solving iMAT for {len(groups)} samples...", flush=True)
    matrix, summary = solve_two_parts(output, groups, solver)
    if matrix.shape != (13070, len(groups)) or not matrix.isin([0, 1]).all().all():
        raise RuntimeError("iMAT reaction matrix dimensions or values are invalid.")
    for sample in matrix.columns:
        vector = matrix[[sample]].rename(columns={sample: "active"})
        vector.to_csv(output / "vectors" / f"{sample}.tsv.gz", sep="\t", index_label="reaction_id", compression="gzip")
    matrix.to_csv(output / "reaction_activity_matrix.tsv", sep="\t")
    display_summary = summary.copy()
    display_summary["group"] = display_summary.sample_id.map(source_groups.set_index("sample_id").group)
    display_summary.to_csv(output / "sample_summary.tsv", sep="\t", index=False)
    print(f"Saved {len(groups)} sample vectors and the {matrix.shape[0]} x {matrix.shape[1]} matrix.", flush=True)

    fisher, reporter = write_statistics(output, matrix, groups)

    print("Creating three expression-only plots...", flush=True)
    note = SYNTHETIC_NOTE if metadata_path.resolve() == TOY_METADATA.resolve() else ""
    plot_activity(summary, output / "figures" / "active_reactions.png", control_label, case_label, note)
    plot_fisher(fisher, output / "figures" / "fisher_reactions.png", note)
    plot_reporter(reporter, output / "figures" / "reporter_pathways.png", note)
    counts = {
        "control_group": control_label, "case_group": case_label, "solver": solver,
        "control_samples": int(groups.group.eq("control").sum()),
        "case_samples": int(groups.group.eq("ad").sum()),
        "reactions": len(matrix),
        "fisher_raw_p_lt_0_05": int(fisher.p_value.lt(0.05).sum()),
        "fisher_bh_p_lt_0_05": int(fisher.p_adjusted_bh.lt(0.05).sum()),
        "reporter_corrected_p_lt_0_05": int(reporter.reporter_p_corrected.lt(0.05).sum()),
        "reporter_bh_p_lt_0_05": int(reporter.reporter_p_adjusted_bh.lt(0.05).sum()),
    }
    pd.DataFrame([counts]).to_csv(output / "analysis_summary.tsv", sep="\t", index=False)
    (output / "summary.txt").write_text(
        "Expression-only iMAT analysis summary\n"
        f"Control group: {control_label} ({counts['control_samples']}); case group: {case_label} ({counts['case_samples']})\n"
        f"Solver: {solver}; reactions: {len(matrix)}\n"
        f"Fisher reactions: raw p < 0.05 = {counts['fisher_raw_p_lt_0_05']}; BH p < 0.05 = {counts['fisher_bh_p_lt_0_05']}\n"
        f"Reporter-like pathways: corrected p < 0.05 = {counts['reporter_corrected_p_lt_0_05']}; "
        f"BH p < 0.05 = {counts['reporter_bh_p_lt_0_05']}\n"
        "Files: vectors/ (one per sample); reaction_activity_matrix.tsv; sample_summary.tsv; "
        "statistics/fisher_all_reactions.tsv; reporter/reporter_like_all_pathways.tsv; "
        "figures/ (three plots); analysis_summary.tsv.\n",
        encoding="utf-8",
    )
    return output, {
        "samples": len(groups), "reactions": len(matrix), "solver": solver,
        "case_label": case_label, "control_label": control_label, "output": output,
        "fisher_raw": int(fisher.p_value.lt(0.05).sum()),
        "reporter_corrected": int(reporter.reporter_p_corrected.lt(0.05).sum()),
        "vectors": output / "vectors", "matrix": output / "reaction_activity_matrix.tsv",
        "fisher": output / "statistics" / "fisher_all_reactions.tsv",
        "reporter": output / "reporter" / "reporter_like_all_pathways.tsv",
        "plots": output / "figures",
        "summary": output / "summary.txt",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--worker", nargs=3, metavar=("RUN_DIR", "PART", "SOLVER"))
    parser.add_argument("reuse", nargs="?")
    args = parser.parse_args()
    if args.worker is None:
        parser.error("This module is an internal worker; start imat_run.py instead.")
    folder, part_number, selected_solver = args.worker
    worker(Path(folder), int(part_number), selected_solver, Path(args.reuse) if args.reuse else None)
