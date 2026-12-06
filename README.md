# Bioinformatics Portfolio Projects

Selected proof-of-work projects in sequence analysis, transcriptomics, alternative splicing, metabolic modeling, and interactive visualization.

Start with the first three projects. The table lists each project's status and an output to inspect.

## Repository Overview

| Project | Status | Focus | Main tools | Inspect |
| --- | --- | --- | --- | --- |
| [`imat-tool/`](imat-tool/) | Complete | Browser and terminal tool for per-sample Human-GEM iMAT, Fisher and reporter-like analysis, and optional gene zeroing; Linux AppImage and Windows installer downloads | Python, NiceGUI, COBAMP, TROPPO, Human-GEM, Gurobi | [Download](https://github.com/Bioinformatikci/bioinformatics-portfolio-projects/releases/tag/imat-tool-v1.0.1) · [Example results](imat-tool/example_results/) |
| [`splicing-pathogenicity-imat-demo/`](splicing-pathogenicity-imat-demo/) | Complete | Three-stage Human-GEM iMAT workflow on a synthetic 200-sample cohort, with computed matrices, figures, and an HTML results report | Python, COBAMP, TROPPO, Human-GEM, Gurobi, R | [Live report](https://bioinformatikci.github.io/insights-from-biodata/projects/synthetic-imat/index.html) |
| [`geo-psoriasis-expression-analysis/`](geo-psoriasis-expression-analysis/) | Complete | GEO psoriasis expression analysis with differential testing and result plots | R, GEOquery, Biobase | [Report](geo-psoriasis-expression-analysis/reports/original_analysis_report.pdf) |
| [`protein-domain-annotation-mini-organism/`](protein-domain-annotation-mini-organism/) | Complete | ORF-level protein annotation with BLAST, Pfam, and marker-gene placement | Python, Biopython, pandas, matplotlib | [Report](protein-domain-annotation-mini-organism/reports/protein_domain_annotation_report.pdf) |
| [`sequence-alignment-and-scoring-matrices/`](sequence-alignment-and-scoring-matrices/) | Complete | PAM scoring matrices and sequence alignment methods | Python, NumPy, pandas, matplotlib, Jupyter | [Report](sequence-alignment-and-scoring-matrices/sequence_alignment_report.pdf) |
| [`bioinformatics-python-scripts/`](bioinformatics-python-scripts/) | Complete | Small reproducible bioinformatics utilities and analysis scripts | Python, pandas, SciPy, matplotlib | [README](bioinformatics-python-scripts/README.md) |
| [`interactive-shiny-dashboards/`](interactive-shiny-dashboards/) | Complete | Interactive data exploration applications | R, Shiny, ggplot2, DT | [README](interactive-shiny-dashboards/README.md) |
| [`rna-seq-alternative-splicing-rmats/`](rna-seq-alternative-splicing-rmats/) | Notes-only | RNA-seq alternative splicing workflow notes | STAR, rMATS, rmats2sashimiplot, shell | [README](rna-seq-alternative-splicing-rmats/README.md) |

For a full RNA-seq example, see [`rna-seq-workflow`](https://github.com/Bioinformatikci/rna-seq-workflow). For a worked splicing analysis, see [`rmats-ad-skipped-exon-analysis`](https://github.com/Bioinformatikci/rmats-ad-skipped-exon-analysis).

## Highlighted Work

- [Human-GEM iMAT tool](imat-tool/): run per-sample Human-GEM iMAT in your browser or terminal. [Download the Linux AppImage](https://github.com/Bioinformatikci/bioinformatics-portfolio-projects/releases/tag/imat-tool-v1.0.1) and run it without installing anything, or install the Windows version from the same release, or use the source code to inspect and change the tool. The bundled [example results](imat-tool/example_results/) come from a synthetic demo and are not biological or clinical findings.

- Sequence alignment notebook with PAM-style matrix calculations and a rendered HTML version for quick review.
- Protein-domain annotation project with ORF annotations, Pfam architecture plots, and marker-gene phylogenetic placement.
- GEO psoriasis expression analysis with reproducible R code, summary tables, and diagnostic plots.
- Python scripts for FASTA parsing, motif search, simple genome assembly logic, GBM expression summaries, volcano plotting, and variant population summaries.
- R/Shiny applications for interactive Palmer Penguins and obesity transcriptome data exploration.
- RNA-seq alternative splicing workflow notes using STAR, rMATS, and rmats2sashimiplot.
- [Synthetic splicing and pathogenicity iMAT workflow](splicing-pathogenicity-imat-demo/): inspect the [vector figures](splicing-pathogenicity-imat-demo/showcase/figures/active_reactions.svg), [computed reaction matrices and statistics](splicing-pathogenicity-imat-demo/showcase/results/), [supplied synthetic inputs](splicing-pathogenicity-imat-demo/synthetic_single_cohort/), and [live visual report](https://bioinformatikci.github.io/insights-from-biodata/projects/synthetic-imat/index.html). The project README documents the verified Human-GEM release, analysis steps, solver requirements, and reproduction limits. Synthetic differences are not biological or clinical findings.

![Computed iMAT reaction activity in a synthetic cohort](splicing-pathogenicity-imat-demo/showcase/figures/active_reactions.svg)

## Topics Covered

- Sequence alignment and substitution scoring matrices
- Protein domain annotation and homology-based functional interpretation
- Public GEO expression-set analysis
- FASTA parsing and motif search
- Differential expression-style summary analysis
- Variant frequency summaries and visualization
- Alternative splicing workflow design with rMATS
- Interactive R/Shiny visualization

## Notes On Authorship

The repository contains Burak Keskin's portfolio work. The synthetic iMAT demonstration includes analysis code, artificial inputs, and presentation materials developed with Codex assistance, and `imat-tool/` was developed with Codex and Claude assistance. Their READMEs identify the calculated outputs, source model, reproducibility requirements, and interpretation limits.

## Repository Status

This is a portfolio-oriented repository. Some scripts are compact analysis examples or workflow notes rather than fully packaged software. Where external datasets are required, the relevant project README explains the expected input files.

Large raw sequencing files, model archives, and temporary analysis outputs are excluded from version control. The exception is `imat-tool/`, which bundles the Human-GEM 1.12.0 SBML model so the tool runs as cloned; its single-file Linux AppImage is attached to a GitHub release instead of being committed. The synthetic iMAT project includes curated compressed reaction matrices and result tables so the figures can be audited without rerunning the solver. Small coursework datasets needed by the Shiny examples are included so those apps can be reviewed locally.

## License

The repository is licensed under the [MIT License](LICENSE), except [`imat-tool/`](imat-tool/), which is licensed under the [GNU General Public License v3.0](imat-tool/LICENSE). The bundled Human-GEM 1.12.0 model is used under [CC BY 4.0](imat-tool/third_party_licenses/Human-GEM-CC-BY-4.0.md).

## Suggested Use

Start with the project-level README files inside each folder. They explain what each project contains, which tools are involved, and whether the files are intended to be run directly or reviewed as coursework/workflow examples.
