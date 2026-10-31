# iMAT tool for Human-GEM

[![Verify iMAT tool](https://github.com/Bioinformatikci/bioinformatics-portfolio-projects/actions/workflows/verify-imat-tool.yml/badge.svg)](https://github.com/Bioinformatikci/bioinformatics-portfolio-projects/actions/workflows/verify-imat-tool.yml)

An interactive terminal tool that turns a gene-expression table into per-sample
Human-GEM reaction activity with iMAT, then compares a case group against a
control group. It produces reaction-level Fisher tests, a Python reporter-like
pathway analysis, and plots. You can optionally set chosen genes to `0` in
chosen case samples and rerun the analysis to see what changes; control results
stay fixed.

> **Research use only.** This tool is not a diagnostic or clinical product and
> gives no medical interpretation. The bundled 10-control/10-AD cohort is
> **synthetic practice data**: its results test the software and are not
> biological findings.

## Quick start

You need **Python 3.10** and, for full runs, a **Gurobi license**.

```bash
git clone https://github.com/Bioinformatikci/bioinformatics-portfolio-projects.git
cd bioinformatics-portfolio-projects/imat-tool
python3.10 imat_run.py
```

Answer `yes`, then press Enter at the expression prompt to run the bundled demo.
The first launch creates a private `.venv`, installs pinned packages (internet
needed), and restarts inside it. Your system Python is not modified. R is not
needed.

## Requirements

| Item | Details |
|---|---|
| Python | 3.10 only |
| Memory | **20 GB RAM for two workers, 12 GB RAM for one worker** (recommended minimum) |
| Run time | About 16 minutes for the 20-sample demo with two workers (8 CPU cores) |
| Solver | Gurobi recommended; GLPK is an experimental fallback |
| Tested on | Linux. Windows (`py -3.10 imat_run.py`) and macOS are untested |

The tool asks whether to use one or two workers. One worker lowers peak memory
but can take about twice as long. Checkpoints are saved under `results/`, so
samples with unchanged input are reused instead of solved again.

**Solver.** The tool checks for a working Gurobi license and selects it
automatically. Otherwise it asks for a `gurobi.lic` path, or type `No` to use
GLPK. The license stays where it is; do not copy it into this folder. A full
Human-GEM run has only been verified with Gurobi.

## Input files

All inputs are tab-separated. Your input files are never edited.

**Expression** (`.tsv` or `.tsv.gz`): one gene per row. `gene_id` (Ensembl) and
`biotype` are required, `gene_name` is optional, and every other column is a
numeric sample.

```text
gene_id          gene_name  biotype         sample_01  sample_02
ENSG00000000003  TSPAN6     protein_coding  12.4       11.8
ENSG00000000005  TNMD       protein_coding  8.9        9.1
```

**Metadata**: exactly `sample_id` and `group`, with one control and one case
group. Common control labels (`control`, `ctrl`, `healthy`, `normal`) are
detected; otherwise the tool asks. Sample IDs must match the expression columns
and use only letters, digits, `_`, `-`, or `.`.

```text
sample_id  group
sample_01  ctrl
sample_02  Parkinson
```

**Optional target list**: `sample_id` and `gene_id`, with an optional `reason`.
Each row sets one gene to `0` in one case sample. Genes must map to Human-GEM,
and control samples are rejected. Example:
`demo_data/sample_gene_targets_example.tsv`.

## Workflow and outputs

1. **Prepare expression** — keep protein-coding genes, compute low/high cutoffs,
   and map to Human-GEM. Writes `results/step2/run_NNN/`.
2. **Expression-only iMAT** — solve every sample, then run Fisher, reporter-like
   analysis, and three plots. Writes `results/expression_only/run_NNN/`.
3. **Target zeroing (optional)** — apply your list, re-solve case samples, reuse
   control vectors, and repeat the statistics. Writes
   `results/target_zeroed/run_NNN/`, including a zeroing audit and per-sample
   reaction gains and losses.

Each stage writes `summary.txt` and `analysis_summary.tsv`. Outputs are reaction
activity results, not exported sample-specific GEM files.

## Demo results

[`demo_results/`](demo_results/) holds curated outputs from a complete run of
the bundled inputs with Gurobi. Numbers below are **synthetic**.

| Measure | Expression-only | Target-zeroed |
|---|---:|---:|
| Samples (control + case) | 10 + 10 | 10 + 10 |
| Reactions | 13,070 | 13,070 |
| Fisher raw p < 0.05 | 2,695 | 2,667 |
| Fisher BH p < 0.05 | 2,204 | 2,187 |
| Reporter-like corrected p < 0.05 | 9 | 9 |
| Reporter-like BH p < 0.05 | 4 | 3 |

The four practice targets changed 1,238 reactions across the two edited case
samples. Control expression and reaction activity did not change.

![Reporter-like pathways for the synthetic demo](demo_results/expression_only/figures/reporter_pathways.png)

## Method notes

- Gene-reaction rules are scored with COBAMP (minimum for AND, maximum for OR)
  and each sample is solved with TROPPO iMAT.
- Fisher tests treat samples as independent units. Reporter-like analysis uses
  reactions with raw p < 0.05 and 1,000 permutations.
- iMAT problems can have alternative optimal solutions, so reaction sets may
  differ across solver versions or platforms.
- The reporter-like method is a Python translation of an R script. On the demo's
  Fisher table, all 105 subsystem scores matched, corrected p-values had Pearson
  correlation 0.9995, and the top 10 subsystems matched. Random permutations
  differ between Python and R: 9 versus 10 subsystems passed corrected p < 0.05,
  with one borderline subsystem crossing the threshold.

## Repository layout

| Path | Contents |
|---|---|
| `imat_run.py` | Interactive entry point |
| `demo_data/` | Fixed synthetic inputs |
| `demo_results/` | Curated outputs from the demo |
| `model/`, `reference/` | Human-GEM 1.12.0 and a compact index (SHA-256 checked before use) |
| `tests/` | Fast input, model, and analysis-logic tests |
| `requirements.txt`, `constraints.txt` | Direct and full pinned dependencies |
| `results/` | Local runs; excluded from Git |

Run the tests after the first launch has created `.venv`:

```bash
.venv/bin/python -m unittest discover -s tests -v
```

The tests and GitHub Actions need no solver, so they do not run a full iMAT solve.

## References

- Robinson JL et al. An atlas of human metabolism. *Sci Signal.* 2020;13(624):eaaz1482.
  ([Human-GEM](https://github.com/SysBioChalmers/Human-GEM))
- Shlomi T et al. Network-based prediction of human tissue-specific metabolism.
  *Nat Biotechnol.* 2008;26(9):1003-1010. (iMAT)
- Patil KR, Nielsen J. Uncovering transcriptional regulation of metabolism by
  using metabolic network topology. *Proc Natl Acad Sci USA.* 2005;102(8):2685-2689.
  (reporter metabolites concept)
- [Troppo](https://github.com/BioSystemsUM/troppo) and
  [COBAMP](https://github.com/BioSystemsUM/cobamp)

## License

The code in this folder is released under [GPL-3.0](LICENSE); this overrides the
repository-level license for `imat-tool/`. The bundled Human-GEM 1.12.0 model
is © SysBioChalmers under CC BY 4.0 and is included unmodified; see
[`third_party_licenses/`](third_party_licenses/). Gurobi is proprietary software
that requires its own license and is not included.
