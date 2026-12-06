"""Python translation of the archived reporter-like subsystem calculation."""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm


FISHER_COLUMNS = ["reaction_id", "case_present", "case_absent", "control_present",
                  "control_absent", "odds_ratio", "p_value"]
REPORTER_COLUMNS = ["SUBSYSTEM", "freq", "zsum", "p_path", "uncorrected_pvalue_path",
                    "mean_correction", "sd_correction", "p_path_corrected", "pvalue_path_corrected"]
PERMUTATIONS = 1000
REACTION_FILTERS = {"raw": "p_value < 0.05", "bh": "p_adjusted_bh < 0.05"}
# Relative permutation SD below which the corrected score is undefined (see run_reporter_like).
DEGENERATE_SD_TOLERANCE = 1e-9


def undefined_pathway_count(reporter: pd.DataFrame, column: str = "p_path_corrected") -> int:
    """Scored subsystems whose permutation-corrected value is undefined (NaN)."""
    if reporter.empty or column not in reporter.columns:
        return 0
    return int(pd.to_numeric(reporter[column], errors="coerce").isna().sum())


def run_reporter_like(fisher_path: Path, annotation_path: Path, output: Path, seed: int,
                      reaction_filter: str = "raw") -> None:
    """Reporter-like subsystem scores from the Fisher rows in fisher_path.

    The caller selects the input reactions: for reaction_filter="bh" it passes only
    the rows with BH-adjusted p < 0.05 (their raw p-values are then scored exactly
    as in the raw path). The calculation itself does not depend on the filter.
    """
    if reaction_filter not in REACTION_FILTERS:
        raise ValueError("reaction_filter must be 'raw' or 'bh'.")
    fisher = pd.read_csv(fisher_path, sep="\t")
    annotation = pd.read_csv(annotation_path, sep="\t")
    if fisher.columns.tolist() != FISHER_COLUMNS:
        raise ValueError("Unexpected Fisher columns for reporter-like analysis.")
    if annotation.columns.tolist() != ["reaction_id", "SUBSYSTEM"]:
        raise ValueError("Unexpected reaction annotation columns.")
    output.mkdir(parents=True, exist_ok=True)
    if fisher.empty:  # e.g. no reaction passed the BH filter: header-only table has object dtypes
        fisher = fisher.astype({"p_value": float})

    significant = fisher.loc[np.isfinite(fisher.p_value) & fisher.p_value.lt(0.05),
                             ["reaction_id", "p_value"]].rename(columns={"p_value": "pvalue"})
    expanded = significant.merge(annotation, on="reaction_id", how="left", sort=False,
                                 validate="one_to_many")
    missing = expanded.SUBSYSTEM.isna() | expanded.SUBSYSTEM.eq("")
    unmatched = expanded.loc[missing]
    expanded = expanded.loc[~missing]

    if expanded.empty:
        reporter = pd.DataFrame(columns=REPORTER_COLUMNS)
        counts = pd.DataFrame(columns=["SUBSYSTEM", "Freq"])
    else:
        pathways, codes = np.unique(expanded.SUBSYSTEM.astype(str).to_numpy(), return_inverse=True)
        counts_array = np.bincount(codes, minlength=len(pathways))
        root_counts = np.sqrt(counts_array)
        pvalues = expanded.pvalue.to_numpy(dtype=float)
        scores = norm.ppf(1 - pvalues)
        scores[~np.isfinite(scores)] = 10.0
        zsum = np.bincount(codes, weights=scores, minlength=len(pathways))
        observed = zsum / root_counts

        rng = np.random.RandomState(seed)
        permuted = np.empty((PERMUTATIONS, len(pathways)), dtype=float)
        for index in range(PERMUTATIONS):
            shuffled = scores[rng.permutation(len(scores))]
            permuted[index] = np.bincount(codes, weights=shuffled,
                                          minlength=len(pathways)) / root_counts
        mean = permuted.mean(axis=0)
        sd = permuted.std(axis=0, ddof=1)
        # When every input reaction has the same score (e.g. 4 vs 4 samples, where the smallest
        # possible two-sided Fisher p is 0.0286 and every p < 0.05 equals it), permutation cannot
        # change any subsystem score: sd is zero up to rounding noise and (observed - mean) / sd
        # is a meaningless ratio of two rounding errors. Such subsystems get NaN, not a p-value.
        degenerate = ~(sd > DEGENERATE_SD_TOLERANCE * np.maximum(1.0, np.abs(mean)))
        with np.errstate(divide="ignore", invalid="ignore"):
            corrected = (observed - mean) / sd
        corrected[degenerate] = np.nan
        reporter = pd.DataFrame({
            "SUBSYSTEM": pathways, "freq": counts_array, "zsum": zsum,
            "p_path": observed, "uncorrected_pvalue_path": norm.cdf(-observed),
            "mean_correction": mean, "sd_correction": sd,
            "p_path_corrected": corrected, "pvalue_path_corrected": norm.cdf(-corrected),
        }).sort_values(["pvalue_path_corrected", "SUBSYSTEM"], kind="stable")
        counts = pd.DataFrame({"SUBSYSTEM": pathways, "Freq": counts_array})

    significant.to_csv(output / "fisher_reactions_p_lt_0_05.tsv", sep="\t", index=False)
    counts.to_csv(output / "differentially_altered_paths.tsv", sep="\t", index=False)
    reporter.to_csv(output / "reporter_like.tsv", sep="\t", index=False, na_rep="NA")
    unmatched.to_csv(output / "unmatched_reactions.tsv", sep="\t", index=False)
    pd.DataFrame([{"fisher_threshold": REACTION_FILTERS[reaction_filter], "permutations": PERMUTATIONS,
                   "random_seed": seed, "hypergeometric_generated": False,
                   "reaction_filter": reaction_filter}]).to_csv(
        output / "reporter_like_run_manifest.tsv", sep="\t", index=False)
