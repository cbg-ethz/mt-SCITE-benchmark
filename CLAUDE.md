# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

Benchmark suite for comparing mitochondrial mutation tree inference methods: **mt-SCITE**, **SCITE**, and **Merlin**. The project simulates single-cell mitochondrial sequencing data, runs inference with each method, learns error rates via k-fold cross-validation, and compares results.

## Common Commands

**Run tests:**
```bash
cd tests && pytest test_functions.py
conda run -n merlin-env python tests/test_filter_mutation_prob.py
```

**Run Snakemake workflow (locally):**
```bash
cd workflow && snakemake --cores <N>
```

**Run on SLURM cluster:**
```bash
cd workflow && sbatch snakemake_submission.sh
```

**Run a single Snakemake rule (e.g., simulate_data):**
```bash
cd workflow && snakemake --cores 1 ../results/simulated_data/10_120_0.005_500_100_0.01/tree_1.gml
```

## Architecture

### Simulation (`src/simulation/`)
- `functions.py` — Core simulation logic: Beta-reparameterized mutation frequency trees (`simulate_mutation_freq_tree`), read count simulation (`simulate_read_counts`), and format conversion functions for SCITE/Merlin input.
- `simulate_data.py` — CLI entry point called by Snakemake; writes tree (.gml), read counts (.npy), and mutation probabilities (.npy).
- `adapt_data_for_{scite,merlin,mtscite}.py` — Convert simulated read counts to method-specific input formats.
- `functions_mtscite.py` — mt-SCITE-specific data adaptation helpers.

### Simulation with erroneous mutations (`src/simulation_erroneous_mutations/`)
Parallel simulation pipeline that adds spurious mutations to test robustness. Same structure as `src/simulation/`.

### Error rate learning (`src/learn_error_rates/`)
- `compute_mutation_probs_for_error_learning.py` — Generates mutation probability matrices across a range of error rates.
- `pick_best_error_rate_{1-6}.py` — Six different strategies for selecting the best error rate from cross-validation scores (strategy 5/LLQ is used in the manuscript).
- `marimo-*.py` — Interactive marimo notebooks for exploring error rate learning results.

### Real data analysis (`src/analyse_data/`)
- `maester/` — Processing MAESTER (Miller et al. 2022) data: R scripts for count extraction, Python for mutation probability computation.
- `maester/functions.py` — Post-hoc filtering function for mutation probability matrices (completeness, signal, proximity).
- `redeem/` — Processing ReDeeM (2024) data: R scripts for data extraction, Jupyter/marimo notebooks for analysis.
- `filtering_settings.txt` — Comparison table of variant filtering parameters across MAESTER (validation), MAESTER (mt-SCITE), and ReDeeM datasets.

#### Real dataset details

**ReDeeM (BMMC):**
- Source: Young1.T1.BMMC from ReDeeM 2024 paper.
- ~5,979 cells, variants selected by abundance (shared across >15 cells).
- Variant sets: 518 variants (primary), 116 variants (subset).
- References extracted from variant names (e.g. `1234_A_C` → ref=A, mut=C) — always A/C/G/T, never N.
- R script (`create_count_input_mtSCITE_518_parallel.R`) reads genotyping RDS + depth file, outputs 3D numpy array via reticulate.
- Error rate grid: `np.logspace(-3, -7, num=20)`.

**MAESTER (BPDCN712):**
- Source: Miller et al. 2022, BPDCN712 sample.
- Two variant sets:
  - **Validation (26 variants):** Reproduces authors' strict filters (quality >= 30, mean_cov > 5, n0 > 0.9 * n_cells, n50 >= 10, K562/BT142 blocklist).
  - **mt-SCITE (relaxed):** All variants passing quality, coverage, germline (n0 > 0.5), and blocklist — no signal threshold. The probabilistic model + post-hoc filters decide what has signal.
- R script (`create_count_input_mtSCITE_maester.R`): Sections 1-6 extract counts for the 26 published variants; Section 7 computes genome-wide per-cell VAF and selects variants; Section 8 builds the 3D read count array for the relaxed set.
- References are all A/C/G/T (no N).
- Error rate grid: `np.logspace(-1, -5, num=20)`.

**Mutation probability pipeline (`create_mutation_probs.py` in each dataset dir):**
- Marimo notebooks that compute P(mutation) per cell per site for each candidate error rate.
- Core computation delegated to `src/simulation/functions_mtscite.py` → `software/mt-SCITE/Notebooks/mito/genotyping.py`.
- Prior: `prior_mut = 10.0 / 16600`.
- NaN guards: (1) filter out N-reference sites, (2) replace zero-read NaN with prior (posterior = prior when no data).
- Output: one CSV per error rate in `results/data_analysis/{dataset}/mutation_prob_matrices/`.

**Post-hoc filtering of mutation probability matrices (`src/analyse_data/maester/functions.py`):**
- Applied per error rate after computing P(mutation), analogous to `flt_pmat()` in the YFV notebook (`software/mt-SCITE/Notebooks/compute_mutations_probabilities_YFV2001_and_run_mtSCITE.ipynb`).
- Three filters in sequence:
  1. **Completeness:** Drop variants with >50% NaN across cells (unreliable when prior imputation dominates). Must run before NaN fill.
  2. **Signal:** Require P(mutation) > 0.9 in >= 2 cells (model-based variant selection).
  3. **Proximity:** Remove variants within 4 bp of each other (likely same underlying event).
- The number of variants in each output CSV varies by error rate (low error rates → more variants pass).

### Snakemake workflow (`workflow/`)
- `Snakefile` — Main entry point. The active `rule all` targets strategy-5 error rate learning. Previous targets (simulation, fixed-error mt-SCITE, SCITE, Merlin) are commented out but preserved.
- `rules/simulation.smk` — Data simulation and format conversion rules.
- `rules/run_mt-scite.smk` — mt-SCITE inference: fixed error rates, cross-validation, and six error rate selection strategies.
- `rules/run_scite.smk` / `rules/run_merlin.smk` — SCITE and Merlin inference rules.
- `config.yaml` — Simulation parameter grid (mutations, cells, error rates, seeds, etc.).
- Workflow runs from `workflow/` dir; all paths in rules are relative to that directory (e.g., `../results/`, `../src/`).

### External software
The `software/` directory (not tracked in git) contains compiled binaries for mt-SCITE, SCITE, and Merlin.

## Key Data Formats
- **Read counts:** 3D numpy array `(cells x mutations x 4)` — 4 allele counts per site per cell.
- **Mutation probability matrices:** Text files consumed by mt-SCITE.
- **Trees:** GML (ground truth), Newick (SCITE/mt-SCITE output), edge lists (Merlin output), GraphViz .gv (learned trees).

## Notebook / tooling gotchas
- **Marimo cell ordering.** Marimo runs cells in topological order of their declared inputs/outputs, not source order. `marimo export script` uses the same ordering. If cell B mutates an object produced by cell A and cell C consumes the mutated state, cell C must take the *output of B* as an input — otherwise export reorders it ahead of B. When mutating in place (e.g., styling a networkx graph), re-export the mutated handle under a fresh name (e.g. `styled_tree = tree`) and have downstream cells depend on the new name.

## Environment
- Python 3.12, conda environment defined in `workflow/environment.yml` (env name: `merlin-env`).
- Key Python dependencies: numpy, scipy, pandas, networkx, matplotlib, seaborn, marimo.
- Snakemake 8.x for workflow orchestration.
- R scripts used for some data processing (MAESTER, ReDeeM).
- Interactive notebooks use marimo (Python) and Jupyter (ReDeeM).
