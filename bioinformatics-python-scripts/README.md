# Bioinformatics Python Scripts

This folder contains Python scripts written while practicing bioinformatics programming, sequence analysis, and introductory omics analysis tasks.

## Contents

| Script | Purpose |
| --- | --- |
| `gbm_gene_expression_analysis.py` | Reads a GBM expression table, averages probes per gene, calculates fold changes, runs Welch's t-tests with Benjamini-Hochberg correction, and writes filtered result tables. |
| `gbm_volcano_plot.py` | Creates a volcano plot from the GBM results, highlighting genes with BH-adjusted p <= 0.05. |
| `genome_assembly_shortest_superstring.py` | Reads FASTA fragments and builds a greedy shortest-superstring assembly. |
| `lcsm_shared_motif_search.py` | Searches for the longest shared motif across FASTA sequences. |
| `sliding_motif_tracker.py` | Searches for a motif chain within FASTA sequences and writes hit positions. |
| `variant_population_analysis.py` | Summarizes variant frequencies by population and creates a Venn diagram. |

## Tools

- Python
- pandas
- NumPy
- SciPy
- matplotlib
- matplotlib-venn

## Expected Inputs And Outputs

| Script | Expected input | Generated output |
| --- | --- | --- |
| `gbm_gene_expression_analysis.py` | `HW_GBM.csv` | `gbm_expression_results.csv`, `FC_increase.csv`, `FC_decrease.csv`, `p_005.csv`, `P_001.csv`, `bh_005.csv` |
| `gbm_volcano_plot.py` | `gbm_expression_results.csv` | `gbm_volcano_plot.png` |
| `genome_assembly_shortest_superstring.py` | `gen.fasta` | Shortest superstring printed to standard output |
| `lcsm_shared_motif_search.py` | FASTA file given as the first argument (default `sequences.fasta`) | Longest shared motif printed to standard output |
| `sliding_motif_tracker.py` | `gen.fasta`, `motifs.fasta` | `motif_chain_hits.txt` |
| `variant_population_analysis.py` | `variants.tsv` | `stats_and_counts.txt`, `filtered.tsv`, `venn_diagram.png` |

The input files are not all included here, so the scripts should be read as analysis examples unless the required data files are added locally.

## Running

Run each script from the folder where its expected input files are available. Example:

```bash
python genome_assembly_shortest_superstring.py
```

Recommended Python packages for the full folder are `pandas`, `numpy`, `scipy`, `matplotlib`, and `matplotlib-venn`.

## Notes

`HW_GBM.csv` is expected to have a `GeneName` column followed by 5 GBM sample columns and then the normal tissue sample columns (change `N_GBM_SAMPLES` in the script for other layouts). Probes of the same gene are averaged before testing.

These scripts are educational and exploratory. A future improvement would be to standardize command-line arguments and add small synthetic example input files for every script.

The code in this folder was authored by Burak Keskin. Codex was used only to help organize the repository and write documentation.
