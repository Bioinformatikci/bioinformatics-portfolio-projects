"""Python translation of the archived reporter-like subsystem calculation."""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm


FISHER_COLUMNS = ["reaction_id", "ad_present", "ad_absent", "control_present",
                  "control_absent", "odds_ratio", "p_value"]
REPORTER_COLUMNS = ["SUBSYSTEM", "freq", "zsum", "p_path", "uncorrected_pvalue_path",
                    "mean_correction", "sd_correction", "p_path_corrected", "pvalue_path_corrected"]
PERMUTATIONS = 1000


def run_reporter_like(fisher_path: Path, annotation_path: Path, output: Path, seed: int) -> None:
    fisher = pd.read_csv(fisher_path, sep="\t")
    annotation = pd.read_csv(annotation_path, sep="\t")
    if fisher.columns.tolist() != FISHER_COLUMNS:
        raise ValueError("Unexpected Fisher columns for reporter-like analysis.")
    if annotation.columns.tolist() != ["reaction_id", "SUBSYSTEM"]:
        raise ValueError("Unexpected reaction annotation columns.")
    output.mkdir(parents=True, exist_ok=True)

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
        with np.errstate(divide="ignore", invalid="ignore"):
            corrected = (observed - mean) / sd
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
    pd.DataFrame([{"fisher_threshold": "p_value < 0.05", "permutations": PERMUTATIONS,
                   "random_seed": seed, "hypergeometric_generated": False}]).to_csv(
        output / "reporter_like_run_manifest.tsv", sep="\t", index=False)
