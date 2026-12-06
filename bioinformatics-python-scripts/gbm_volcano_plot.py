"""Volcano plot from gbm_expression_results.csv (written by gbm_gene_expression_analysis.py)."""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def main():
    results = pd.read_csv("gbm_expression_results.csv", index_col=0)
    significant = results.get("p_adjusted_bh", results["p_value"]) <= 0.05
    log_p = -np.log10(results["p_value"])
    plt.figure(figsize=(10, 8))
    plt.scatter(results.loc[~significant, "Fold_Change_Log2"], log_p[~significant], c="grey", alpha=0.5, s=15,
                label="not significant")
    plt.scatter(results.loc[significant, "Fold_Change_Log2"], log_p[significant], c="red", alpha=0.7, s=20,
                label="BH-adjusted p <= 0.05")
    for x in (-1, 1):
        plt.axvline(x, color="black", linestyle="--", linewidth=0.8)
    plt.xlabel("log2 fold change (GBM / normal tissue)")
    plt.ylabel("-log10 p-value")
    plt.title("GBM volcano plot")
    plt.legend()
    plt.savefig("gbm_volcano_plot.png", dpi=150)
    plt.show()


if __name__ == "__main__":
    main()
