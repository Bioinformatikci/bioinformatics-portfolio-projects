"""Prepare expression values and map genes to the bundled Human-GEM model."""
from __future__ import annotations

import csv
import gzip
from pathlib import Path

import numpy as np
import pandas as pd

from common import MODEL, RESULTS, normalise_gene_id, verify_model  # noqa: F401  (MODEL, RESULTS re-exported)

ROOT = Path(__file__).resolve().parent
TOY = ROOT / "demo_data"
TOY_EXPRESSION = TOY / "expression_10_control_10_ad.tsv.gz"
TOY_METADATA = TOY / "metadata_10_control_10_ad.tsv"
INDEX = ROOT / "reference" / "model_index.tsv.gz"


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


def next_run_dir(results_root: Path | None = None, kind: str = "step2") -> Path:
    """Create and return the next free <results_root>/<kind>/run_NNN folder."""
    parent = Path(results_root if results_root is not None else RESULTS) / kind
    parent.mkdir(parents=True, exist_ok=True)
    for number in range(1, 10000):
        path = parent / f"run_{number:03d}"
        try:
            path.mkdir()
            return path
        except FileExistsError:
            continue
    raise RuntimeError(f"Too many {kind} runs in {parent}.")


def _header(path: Path) -> list[str]:
    """Read the raw header line so duplicate sample names are not silently renamed by pandas."""
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", newline="") as stream:
        return next(csv.reader(stream, delimiter="\t"), [])


def validate_expression(path: Path) -> dict[str, object]:
    """Read and check an expression matrix; nothing is written.

    Returns the raw frame, sample names, cleaned protein-coding values, cutoffs and shift.
    Raises InputError (a ValueError) for any user-fixable format problem.
    """
    from imat_core import InputError
    path = Path(path)
    if not path.is_file():
        raise InputError(f"Expression matrix not found: {path}")
    try:
        header = _header(path)
        frame = pd.read_csv(path, sep="\t", compression="infer")
    except (OSError, UnicodeDecodeError, pd.errors.ParserError, pd.errors.EmptyDataError) as exc:
        raise InputError(f"Expression matrix could not be read as a tab-separated table: {exc}") from exc
    required = {"gene_id", "biotype"}
    missing = required.difference(frame.columns)
    if missing:
        raise InputError(f"Expression matrix is missing columns: {', '.join(sorted(missing))}")
    samples = [column for column in frame.columns if column not in {"gene_id", "gene_name", "biotype"}]
    raw_samples = [column for column in header if column not in {"gene_id", "gene_name", "biotype"}]
    duplicates = sorted({name for name in raw_samples if raw_samples.count(name) > 1})
    if duplicates:
        raise InputError("Expression matrix has duplicate sample columns: " + ", ".join(duplicates[:5]))
    if not samples or len(samples) != len(set(samples)):
        raise InputError("Expression matrix needs unique sample columns.")
    filtered = frame.loc[frame.biotype.eq("protein_coding"), ["gene_id", *samples]].copy()
    if filtered.empty:
        raise InputError("No protein_coding rows were found.")
    filtered["gene_id"] = filtered.gene_id.map(normalise_gene_id)
    if filtered.gene_id.eq("").any():
        raise InputError("A protein_coding row has an empty gene_id.")
    indexed = filtered.set_index("gene_id")[samples]
    try:
        values = indexed.apply(pd.to_numeric, errors="raise")
    except (ValueError, TypeError) as exc:
        for sample in samples:
            bad = pd.to_numeric(indexed[sample], errors="coerce").isna() & indexed[sample].notna()
            if bad.any():
                gene = bad.index[bad.to_numpy()][0]
                value = indexed[sample][bad.to_numpy()].iloc[0]
                raise InputError(f"Expression value is not numeric: sample {sample}, gene {gene}, "
                                 f"value {value!r}.") from exc
        raise InputError(f"Expression values must be numeric: {exc}") from exc
    if not np.isfinite(values.to_numpy(dtype=float)).all():
        raise InputError("Expression values must be finite numbers without missing cells.")
    shift = max(0.0, -float(values.to_numpy(dtype=float).min()))
    clean = (values + shift).groupby(level=0).mean()
    low, high = quartiles(clean.mean(axis=1).to_numpy())
    if not np.isfinite([low, high]).all() or low >= high:
        raise InputError("Expression values did not produce valid low/high cutoffs.")
    model_genes = model_gene_ids()
    mapped = clean.reindex([gene for gene in model_genes if gene in clean.index])
    if mapped.empty:
        raise InputError("No expression genes mapped to Human-GEM.")
    return {"frame": frame, "samples": [str(sample) for sample in samples], "clean": clean,
            "mapped": mapped, "low": low, "high": high, "shift": shift}


def process_expression(path: Path, results_root: Path | None = None) -> tuple[Path, dict[str, object]]:
    """Write separate protein-coding, cutoff and model-mapped files."""
    if MODEL.is_file():
        verify_model(MODEL)
    checked = validate_expression(path)
    clean, mapped = checked["clean"], checked["mapped"]
    low, high, shift = checked["low"], checked["high"], checked["shift"]
    samples = checked["samples"]

    output = next_run_dir(results_root)
    protein_file = output / "protein_coding_expression.tsv"
    cutoff_file = output / "expression_cutoffs.tsv"
    mapped_file = output / "human_gem_mapped_expression.tsv"
    clean.to_csv(protein_file, sep="\t", index_label="gene_id")
    pd.DataFrame({"metric": ["low_cutoff", "high_cutoff"], "value": [low, high]}).to_csv(
        cutoff_file, sep="\t", index=False)
    mapped.to_csv(mapped_file, sep="\t", index_label="gene_id")
    return output, {
        "protein_file": protein_file, "cutoff_file": cutoff_file, "mapped_file": mapped_file,
        "samples": len(samples), "sample_ids": samples,
        "protein_genes": len(clean), "mapped_genes": len(mapped),
        "low": low, "high": high, "shift": shift,
    }
