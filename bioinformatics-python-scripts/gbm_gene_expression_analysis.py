"""GBM vs normal tissue expression summary: fold changes, Welch t-tests and BH correction.

Input: HW_GBM.csv with a GeneName column, then the GBM sample columns, then the normal
tissue sample columns. Probes of the same gene are averaged per sample first.
"""
import numpy as np
import pandas as pd
from scipy import stats

INPUT = "HW_GBM.csv"
N_GBM_SAMPLES = 5  # the first 5 sample columns are GBM; all remaining sample columns are normal tissue


def bh_adjust(p_values):
    """Benjamini-Hochberg adjusted p-values."""
    p = np.asarray(p_values, dtype=float)
    order = np.argsort(p)
    ranked = p[order] * len(p) / np.arange(1, len(p) + 1)
    adjusted = np.minimum.accumulate(ranked[::-1])[::-1]
    result = np.empty_like(adjusted)
    result[order] = np.minimum(adjusted, 1.0)
    return result


def main():
    raw = pd.read_csv(INPUT)
    genes = raw.groupby("GeneName").mean(numeric_only=True)
    if genes.shape[1] <= N_GBM_SAMPLES:
        raise ValueError(f"{INPUT} needs more than {N_GBM_SAMPLES} sample columns.")
    gbm = genes.iloc[:, :N_GBM_SAMPLES]
    normal = genes.iloc[:, N_GBM_SAMPLES:]

    results = genes.copy()
    results["Fold_Change"] = gbm.mean(axis=1) / normal.mean(axis=1)
    results["Fold_Change_Log2"] = np.log2(results["Fold_Change"])
    _, p_values = stats.ttest_ind(gbm, normal, axis=1, equal_var=False)
    results["p_value"] = p_values
    results["p_adjusted_bh"] = bh_adjust(results["p_value"].fillna(1.0))
    results.to_csv("gbm_expression_results.csv")

    results.loc[results["Fold_Change_Log2"] >= 1, ["Fold_Change_Log2"]].to_csv("FC_increase.csv")
    results.loc[results["Fold_Change_Log2"] <= -1, ["Fold_Change_Log2"]].to_csv("FC_decrease.csv")
    results[results["p_value"] <= 0.05].to_csv("p_005.csv")
    results[results["p_value"] <= 0.01].to_csv("P_001.csv")
    results[results["p_adjusted_bh"] <= 0.05].to_csv("bh_005.csv")


if __name__ == "__main__":
    main()
