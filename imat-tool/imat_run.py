"""Interactive terminal entry point for expression-only and optional target-zeroed iMAT."""
from __future__ import annotations

import os
from pathlib import Path

from bootstrap import ensure_environment


def table(headers: tuple[str, ...], rows: tuple[tuple[str, ...], ...]) -> str:
    widths = [max(len(headers[i]), *(len(row[i]) for row in rows)) for i in range(len(headers))]

    def line(values: tuple[str, ...]) -> str:
        return "  ".join(value.ljust(widths[i]) for i, value in enumerate(values))

    return "\n".join((line(headers), line(tuple("-" * width for width in widths)), *(line(row) for row in rows)))


def heading(title: str) -> None:
    print(f"\n{title}\n{'-' * len(title)}")


def show_introduction() -> None:
    print("=" * 64)
    print("iMAT workflow tool | Step 1: understand and check your inputs")
    print("=" * 64)
    print(
        "This tool turns gene expression into reaction activity "
        "with a genome-scale metabolic model. It uses COBAMP to "
        "score gene-reaction rules, TROPPO iMAT to solve each sample, and the "
        "results to create tables and plots."
    )
    print("The tool asks for inputs, prepares expression, runs expression-only iMAT,")
    print("then calculates Fisher/reporter-like results and creates plots.")
    print("If you supply a sample-gene list, it then sets those case values to 0 and reruns iMAT.")
    print("Your input files are never changed.")

    heading("What you will need for a full run")
    print("1. A gene-expression matrix (tab-separated TSV; genes in rows, samples in columns).")
    print("2. Sample metadata (tab-separated TSV; one control group and one case group).")
    print("3. The bundled Human-GEM 1.12.0 SBML model (already included here).")
    print("4. Python 3.10; missing Python packages are installed on first launch.")
    print("5. Optional sample-gene lists for expression values to set to 0 (low).")
    print("Gurobi is recommended and was used to verify this tool. GLPK is an experimental fallback.")
    print("The supplied demo cohort is synthetic; its results are not biological findings.")

    heading("Example: metadata.tsv")
    print(table(
        ("sample_id", "group"),
        (("control_001", "control"), ("control_002", "control"),
         ("ad_001", "ad"), ("ad_002", "ad")),
    ))
    print("Each sample_id must be unique and match an expression column exactly.")
    print("The case label can be ad or another disease name; controls stay unchanged.")

    heading("Example: expression.tsv")
    print(table(
        ("gene_id", "gene_name", "biotype", "control_001", "control_002", "ad_001", "ad_002"),
        (("ENSG00000000003", "TSPAN6", "protein_coding", "12.4", "11.8", "14.2", "13.7"),
         ("ENSG00000000005", "TNMD", "protein_coding", "8.9", "9.1", "9.4", "10.2"),
         ("ENSG00000139618", "BRCA2", "protein_coding", "5.1", "5.4", "6.0", "5.7")),
    ))
    print("Use Ensembl gene IDs and numeric expression values. The current code keeps")
    print("protein_coding rows; gene_name is descriptive. These few rows are format examples only.")

    heading("Example: optional low_targets.tsv")
    print(table(
        ("sample_id", "gene_id", "reason"),
        (("ad_001", "ENSG00000000003", "splicing"),
         ("ad_002", "ENSG00000139618", "pathogenicity")),
    ))
    print("Each row identifies one case sample expression value to set to 0.")
    print("The reason column is optional. Control samples cannot be targets.")


def ask_yes_no(question: str) -> bool:
    while True:
        answer = input(f"{question} [yes/no]: ").strip().lower()
        if answer in {"y", "yes"}:
            return True
        if answer in {"n", "no"}:
            return False
        print("Please answer yes or no.")


def run_step_2() -> tuple[dict[str, object], Path, bool] | None:
    from expression_step import ensure_toy_inputs, process_expression, TOY_EXPRESSION

    heading("Step 2: prepare expression for Human-GEM")
    toy_expression, toy_metadata = ensure_toy_inputs()
    print("A fixed practice cohort is ready: 10 control and 10 AD-labelled samples.")
    print(f"Practice expression: {toy_expression}")
    print(f"Practice metadata:   {toy_metadata}")
    raw = input(
        f"Enter your expression matrix file location "
        f"(example: {TOY_EXPRESSION}; press Enter to use the practice file): "
    ).strip()
    source = Path(raw).expanduser().resolve() if raw else toy_expression
    try:
        _, info = process_expression(source)
    except (FileNotFoundError, ValueError, OSError) as exc:
        print(f"Step 2 could not finish: {exc}")
        return None
    print(f"\nProtein-coding filter: {info['protein_genes']} genes across {info['samples']} samples.")
    print(f"Expression cutoffs: low = {info['low']:.4f}, high = {info['high']:.4f}.")
    print(f"Human-GEM mapping: {info['mapped_genes']} genes matched.")
    print("Output files:")
    print(f"  Protein-coding expression: {info['protein_file']}")
    print(f"  Low/high cutoffs:          {info['cutoff_file']}")
    print(f"  Human-GEM mapped values:   {info['mapped_file']}")
    print("Step 2 finished. No iMAT calculation has started yet.")
    return info, toy_metadata, source == toy_expression


def print_baseline_summary(info: dict[str, object]) -> None:
    print("\nExpression-only results:")
    print(f"  Solver: {info['solver']}; control group: {info['control_label']}; case group: {info['case_label']}; samples: {info['samples']}; reactions: {info['reactions']}")
    print(f"  Fisher raw p < 0.05: {info['fisher_raw']} reactions")
    print(f"  Reporter-like corrected p < 0.05: {info['reporter_corrected']} pathways")
    print(f"  Vectors: {info['vectors']}")
    print(f"  Matrix: {info['matrix']}")
    print(f"  Fisher: {info['fisher']}")
    print(f"  Reporter-like: {info['reporter']}")
    print(f"  Plots: {info['plots']}")
    print(f"  Summary: {info['summary']}")


def run_expression_only_steps(step2: dict[str, object], toy_metadata: Path, using_toy: bool) -> None:
    from control_labels import control_candidates
    import pandas as pd

    heading("Step 3: choose a solver and run expression-only iMAT")
    if using_toy:
        metadata_path = toy_metadata
        print(f"Using the matching practice metadata: {metadata_path}")
    else:
        raw = input("Enter sample metadata TSV location (sample_id and group columns): ").strip()
        if not raw:
            print("A metadata file is required for Fisher analysis. Stopping here.")
            return
        metadata_path = Path(raw).expanduser().resolve()
    try:
        labels = pd.read_csv(metadata_path, sep="\t", usecols=["group"], dtype=str).group.dropna().drop_duplicates().tolist()
    except (FileNotFoundError, ValueError, OSError) as exc:
        print(f"Could not read metadata groups: {exc}")
        return
    candidates = control_candidates(labels)
    if len(candidates) == 1:
        control_label = candidates[0]
        print(f"Detected control group: {control_label}")
    else:
        print("Available group labels: " + ", ".join(labels))
        while True:
            answer = input("Which group label represents the unchanged controls? ").strip()
            matches = [label for label in labels if label.casefold() == answer.casefold()]
            if len(matches) == 1:
                control_label = matches[0]
                break
            print("Enter one group label exactly as shown above.")
    from bootstrap import choose_solver
    solver = choose_solver()
    print(f"Selected solver: {solver}")
    if ask_yes_no("Use two concurrent iMAT workers? Choose no on a lower-memory computer"):
        os.environ["IMAT_WORKERS"] = "2"
        print("Using two workers for shorter run time.")
    else:
        os.environ["IMAT_WORKERS"] = "1"
        print("Using one worker to reduce peak memory; the run will take longer.")
    if not ask_yes_no("Start expression-only iMAT, Fisher, reporter-like analysis, and plots now?"):
        print("Stopped after expression preparation. No iMAT calculation was started.")
        return
    from expression_only_workflow import run_expression_only
    try:
        _, info = run_expression_only(step2, metadata_path, solver, control_label)
    except (FileNotFoundError, ValueError, RuntimeError, OSError) as exc:
        print(f"Expression-only workflow stopped: {exc}")
        return
    print_baseline_summary(info)
    heading("Step 4: optional sample-gene zeroing")
    if not ask_yes_no("Do you have a sample-gene list to set case expression values to 0 (low)?"):
        print("Completed: expression preparation, expression-only iMAT, Fisher, reporter-like analysis, and three plots.")
        print(f"Summary: {info['summary']}")
        print(f"Results: {info['output']}")
        print("Thank you.")
        return
    raw = input("Enter the location of your sample-gene TSV (sample_id, gene_id; optional reason): ").strip()
    if not raw:
        print("No target file was given. Expression-only results remain available above. Thank you.")
        return
    from target_zeroing_workflow import run_target_zeroing
    try:
        output, metrics = run_target_zeroing(step2, metadata_path, info, Path(raw).expanduser().resolve())
    except (FileNotFoundError, ValueError, RuntimeError, OSError) as exc:
        print(f"Target-zeroed workflow stopped: {exc}")
        print(f"Expression-only results remain available: {info['output']}")
        return
    print("Completed for you: expression preparation, expression-only iMAT and plots,")
    print("target zeroing with unchanged controls, case iMAT, Fisher, and reporter-like analysis.")
    print(f"Summary: {output / 'summary.txt'}")
    print(f"Results: {output}")
    print("Thank you.")


def main() -> None:
    show_introduction()
    if not ask_yes_no("Would you like to start the expression-only workflow?"):
        print("\nThe tool stopped before processing any expression data.")
        return
    prepared = run_step_2()
    if prepared is not None:
        run_expression_only_steps(*prepared)


if __name__ == "__main__":
    try:
        ensure_environment()
        main()
    except (EOFError, KeyboardInterrupt):
        print("\nThe tool stopped. Input files were not changed.")
