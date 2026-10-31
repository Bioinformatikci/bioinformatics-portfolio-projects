"""Prepare expression values and map genes to the bundled Human-GEM model."""
from __future__ import annotations

import csv
import gzip
from pathlib import Path

import numpy as np
import pandas as pd

from model_validation import verify_model


ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "results"
TOY = ROOT / "demo_data"
TOY_EXPRESSION = TOY / "expression_10_control_10_ad.tsv.gz"
TOY_METADATA = TOY / "metadata_10_control_10_ad.tsv"
MODEL = ROOT / "model" / "Human-GEM-1.12.0.xml"
INDEX = ROOT / "reference" / "model_index.tsv.gz"


def normalise_gene_id(value: object) -> str:
    """Use the same identifier normalization as the existing iMAT pipeline."""
    return str(value).strip().removeprefix("G_").split(".", 1)[0]


def quartiles(values: np.ndarray) -> tuple[float, float]:
    """Use the same low/high cutoff calculation as the existing pipeline."""
    values = np.asarray(values, dtype=float).ravel()
    median = float(np.median(values))
    return float(np.median(values[values < median])), float(np.median(values[values > median]))


def model_gene_ids() -> list[str]:
    """Read genes from the committed index derived from verified Human-GEM."""
    if not INDEX.is_file():
        raise FileNotFoundError(f"Human-GEM gene index not found: {INDEX}")
    genes: dict[str, None] = {}
    with gzip.open(INDEX, "rt", encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        if reader.fieldnames != ["reaction_id", "subsystems", "gene_ids"]:
            raise ValueError("Unexpected Human-GEM index header.")
        for row in reader:
            for raw_gene in row["gene_ids"].split(";"):
                if raw_gene:
                    genes[normalise_gene_id(raw_gene)] = None
    if len(genes) != 3067:
        raise ValueError(f"Unexpected Human-GEM gene count: {len(genes)}")
    return list(genes)


def ensure_toy_inputs() -> tuple[Path, Path]:
    """Use the bundled fixed synthetic 10-control/10-case practice cohort."""
    if not TOY_EXPRESSION.is_file() or not TOY_METADATA.is_file():
        raise FileNotFoundError(f"Bundled practice inputs are missing from {TOY}")
    return TOY_EXPRESSION, TOY_METADATA


def next_run_dir() -> Path:
    parent = RESULTS / "step2"
    parent.mkdir(parents=True, exist_ok=True)
    for number in range(1, 10000):
        path = parent / f"run_{number:03d}"
        if not path.exists():
            path.mkdir()
            return path
    raise RuntimeError("Too many Step 2 runs in results/step2.")


def process_expression(path: Path) -> tuple[Path, dict[str, object]]:
    """Write separate protein-coding, cutoff and model-mapped files."""
    if not path.is_file():
        raise FileNotFoundError(f"Expression matrix not found: {path}")
    if MODEL.is_file():
        verify_model(MODEL)
    frame = pd.read_csv(path, sep="\t", compression="infer")
    required = {"gene_id", "biotype"}
    missing = required.difference(frame.columns)
    if missing:
        raise ValueError(f"Expression matrix is missing columns: {', '.join(sorted(missing))}")
    samples = [column for column in frame.columns if column not in {"gene_id", "gene_name", "biotype"}]
    if not samples or len(samples) != len(set(samples)):
        raise ValueError("Expression matrix needs unique sample columns.")
    filtered = frame.loc[frame.biotype.eq("protein_coding"), ["gene_id", *samples]].copy()
    if filtered.empty:
        raise ValueError("No protein_coding rows were found.")
    filtered["gene_id"] = filtered.gene_id.map(normalise_gene_id)
    if filtered.gene_id.eq("").any():
        raise ValueError("A protein_coding row has an empty gene_id.")
    values = filtered.set_index("gene_id")[samples].apply(pd.to_numeric, errors="raise")
    if not np.isfinite(values.to_numpy(dtype=float)).all():
        raise ValueError("Expression values must be finite numbers without missing cells.")
    shift = max(0.0, -float(values.to_numpy(dtype=float).min()))
    clean = (values + shift).groupby(level=0).mean()
    low, high = quartiles(clean.mean(axis=1).to_numpy())
    if not np.isfinite([low, high]).all() or low >= high:
        raise ValueError("Expression values did not produce valid low/high cutoffs.")

    model_genes = model_gene_ids()
    mapped = clean.reindex([gene for gene in model_genes if gene in clean.index])
    if mapped.empty:
        raise ValueError("No expression genes mapped to Human-GEM.")

    output = next_run_dir()
    protein_file = output / "protein_coding_expression.tsv"
    cutoff_file = output / "expression_cutoffs.tsv"
    mapped_file = output / "human_gem_mapped_expression.tsv"
    clean.to_csv(protein_file, sep="\t", index_label="gene_id")
    pd.DataFrame({"metric": ["low_cutoff", "high_cutoff"], "value": [low, high]}).to_csv(
        cutoff_file, sep="\t", index=False)
    mapped.to_csv(mapped_file, sep="\t", index_label="gene_id")
    return output, {
        "protein_file": protein_file, "cutoff_file": cutoff_file, "mapped_file": mapped_file,
        "samples": len(samples), "protein_genes": len(clean), "mapped_genes": len(mapped),
        "low": low, "high": high, "shift": shift,
    }
