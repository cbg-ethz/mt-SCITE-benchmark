# Ludwig TF1 validation — method comparison (purity / coverage / cell-cell RMSE)

Validation of mt-SCITE (and baselines) against an experimental ground truth: the
Ludwig et al. 2019 (Cell) TF1 clonal-subcloning experiment, where TF1 cells were
iteratively single-cell subcloned over generations G000–G008 and bulk-ATAC
sequenced (GEO **GSE115208**, Fig 1c). The known subcloning pedigree is the ground
truth. All headline results use the **44 paper-published variants**.

## Data
- mtDNA per-base counts (mgatk output, shared by Caleb Lareau):
  `data/data_leifLudwig2019/shared_by_caleb/` — `atac_TF1.{A,C,G,T}.txt.gz`,
  `atac_TF1.coverage.txt.gz`, `chrM_refAllele.txt` (16571 pos), `depthTable.txt`
  (69 samples). Bulk ATAC, depth ~5,000–49,000×.
- Published variants + deposited allele frequencies:
  `data/data_leifLudwig2019/fig1-tf1-atac/GSE115208_TF1_clones_ATAC_alleleFrequencies.csv`
  (44 variants × 69 samples).

## Sample / clone definitions
- 69 samples = 2 bulk parents (G000) + 2 mix controls (Gmix) + 65 subclones.
  **Mix excluded**; **bulk kept** (root anchor) → **67 samples** used.
- **Clone label = founder lineage** = 2nd token of the sample name
  (`C9`, `C9-E1`, … → `C9`); the two G000 parents → their own clone **Bulk**.
  No Mix. → 16 clones (15 founders + Bulk); 8 founders are singletons (1 sample).

## Pipeline (to reproduce the headline mt-SCITE result)
1. **mgatk → mt-SCITE input.** `convert_ludwig_mgatk_to_mtscite.py` pivots the
   sparse mgatk tables into per-clone wide count tables (`#CHR,POS,Count_{A,C,G,T},
   Good_depth`, 16571×69) → `data/data_leifLudwig2019/mtscite_input/`. Validated:
   reconstructed alt-VAF vs deposited frequencies r = 0.99999998.
2. **Probability matrices + germline filter.** `create_mutation_probs_ludwig.py`
   `--restrict-to-published --bulk-prob-threshold 0.9 --error-rate-min 1e-4
   --error-rate-max 0.05` (20 log-spaced rates; `prior_mut = 10/16600`). Per error
   rate it computes P(mutation) then applies, in order: **bulk-P(mutation) ≥ 0.9
   germline filter** (drop variants the founder bulk confidently carries; this is
   the critical step — see Rationale) and the standard signal (≥0.9 in ≥2 cells) +
   proximity (≥4 bp) filter. Output:
   `results/data_analysis/ludwig/mutation_prob_matrices_published44_bulkprob90/`.
3. **Error-rate selection.** Parallel cross-validation
   `software/mt-SCITE/scripts/cv_parallel.py --no-normalise -l 200000 -k 3 -r 3`
   → `cv_output_published44_bulkprob90/`; best rate via
   `pick_best_error_rate_ludwig.py` (min mean normalised LL-quotient tree/star) →
   **e = 0.00263** (26 variants).
4. **Tree inference.** `software/mt-SCITE/mtscite -i <matrix> -n <nvar> -m 67 -r 1
   -l 1000000 -max_treelist_size 1 -fd 0.0001 -ad 0.0001 -cc 0.0 -s -a -seed 1`
   → `trees_published44_bulkprob90/tree_0.002633362_map0.gv`. Both bulk parents
   attach to the root.

### Rationale for the bulk-P(mutation) ≥ 0.9 germline filter
At bulk-ATAC depth, the binomial mutation model **saturates**: a variant at only
~1–2 % VAF is statistically distinguishable from the 0.5 % error rate, so the
ancestral bulk is called as carrying many "mutations" (depth saturation).
VAF-threshold germline filters (≥0.95, >5 %) miss these. Filtering on **bulk
P(mutation) ≥ 0.9** (the P9855 `flt_pmat` `mutation_matrix[0]<0.9` approach)
removes them, lets the bulk parents attach to the root, and raises mt-SCITE's
pedigree recovery (Pearson 0.51 → 0.59).

## Baselines (all on the 44 published variants)
- Inputs: `build_baseline_inputs_published44.py` → `read_counts.npy` (67×44×4,
  reference in channel 0) + `scite_input.txt` (presence/absence, VAF>0.05).
- **SCITE:** `software/SCITE/scite -n 44 -m 67 -r 1 -l 1000000 -fd 0.005 -ad 0.001
  -max_treelist_size 1 -a` → `scite_ml0.gv` (mutation tree).
- **NJ:** `src/baselines/run_nj.py` (Hamming on VAF>0.05 binary → Biopython NJ).
- **UPGMA:** `src/baselines/run_upgma.py` (Hamming → scipy average linkage).
- **MERLIN:** `merlin.py` on a **random 30-variant subset** (`--n-random 30
  --seed 42`; MERLIN did not converge on 44 in its 2 h ILP limit), then
  `A_matrix_to_newick.py` → cell-tree newick.

## Ground truth
`ludwig_ground_truth_pedigree.py` builds the subcloning pedigree from the
hyphenated clone names (parent = name minus its last `-segment`; G001 founders are
children of the root; the two bulk parents = the root). 67 samples → 66 nodes.

## Metrics
- **Cell-cell distance RMSE** vs the pedigree. Mutation trees (mt-SCITE/SCITE):
  cells at attachment nodes (`compute_cell_cell_rmse_ludwig.py`). Cell trees
  (NJ/UPGMA/MERLIN): topological leaf-distance (`compute_merlin_cell_cell_rmse.py`).
  Reported as Spearman/Pearson/mean-normalised RMSE (scale-invariant, since the
  trees differ in type/scale).
- **Node purity + clonal coverage** (`compute_purity_coverage_published44.py`,
  adapting `performance_P9855.py` / `performance_YFV2001.py`): `dfs_clones_count`
  propagates clone counts up the tree → per-node clone composition.
  - *purity*: nodes with >1 cell (excluding the all-clones/germline node) →
    dominant-clone fraction; report avg and fraction 100 % pure.
  - *coverage*: pure node = subtree of a single clone; per clone = max fraction
    gathered in one pure node. **Reported over multi-cell clones only** (the fair
    metric — singleton clones are trivially 1.0 in cell trees and unfairly punish
    mt-SCITE's root rake).
  - Cell trees reported **native** and **re-rooted at Bulk** (NJ is unrooted;
    UPGMA/MERLIN already rooted).

## Headline results (best tree per method, 44 published variants)
| method | cell-cell Pearson | node purity (avg / %100) | coverage (multi-cell) |
|---|---|---|---|
| **mt-SCITE (bulk-P, e=0.00263)** | 0.59 | **1.00 / 1.00** | **0.81** |
| SCITE (fd 0.005) | **0.61** | 0.92 / 0.87 | 0.66 |
| NJ | 0.55 | 0.86 / 0.66 | 0.68 |
| UPGMA | 0.08 | 0.68 / 0.51 | 0.68 |
| MERLIN (rand-30) | 0.21 | 0.55–0.73 | 0.39 |

**Conclusion:** with the bulk-P(mutation) germline filter (correcting depth
saturation), mt-SCITE is competitive with the best methods — it ties SCITE on
cell-cell distance and **leads on both purity (perfectly clean clonal nodes) and
multi-cell-clone coverage**. NJ's apparently-high overall coverage (0.85) was an
artifact of 8 singleton clones (trivially 1.0 in cell trees); on the 7 multi-cell
clones mt-SCITE gathers large clones (B3, B11) far better.

---

## Scripts and output folders for these results
Scripts (all in `src/analyse_data/ludwig/` unless noted):
- `convert_ludwig_mgatk_to_mtscite.py` — mgatk → mt-SCITE input (+ validation).
- `create_mutation_probs_ludwig.py` — prob matrices + germline/signal filters
  (`--restrict-to-published`, `--bulk-prob-threshold`).
- `software/mt-SCITE/scripts/cv_parallel.py` — parallel CV.
- `pick_best_error_rate_ludwig.py` — error-rate selection.
- `build_baseline_inputs_published44.py`, `src/baselines/run_{nj,upgma}.py`,
  `software/SCITE/scite`, `build_merlin_input_published44.py`,
  `software/MERLIN/src/{merlin,A_matrix_to_newick}.py` — baselines.
- `ludwig_ground_truth_pedigree.py` — pedigree ground truth.
- `compute_cell_cell_rmse_ludwig.py`, `compute_merlin_cell_cell_rmse.py` — RMSE.
- `compute_purity_coverage_published44.py` — purity + coverage.
- `marimo-plot-trees.py` — clone-coloured tree plots (all methods).

Output folders (under `results/data_analysis/ludwig/`):
- `mutation_prob_matrices_published44_bulkprob90/`, `cv_input_/cv_output_…_bulkprob90/`
- `trees_published44_bulkprob90/` (mt-SCITE tree), `baselines_published44/`
  (NJ/UPGMA/SCITE), `merlin_published44_rand30/` (MERLIN)
- `purity_coverage_published44.csv`, `method_comparison_published44.csv`
- `tree_plots_clone_colored/` (figure PNGs)

Environments: matrix generation `phyloenv`; CV / metrics / plots / MERLIN
`merlin-env` (has sklearn, networkx, scipy, pydot+graphviz, Bio.Phylo, seaborn).

---

## Analyses NOT in the figure (explored, then set aside)
- **SRA → align → mgatk pipeline:** prepared but dropped — Caleb provided the mgatk
  counts directly (`data/data_leifLudwig2019/sra/ena_runinfo.tsv` kept as a record).
- **Genome-wide (non-published) variant runs:** `mutation_prob_matrices_germline_
  filtered/`, `trees/` (e=0.0006/0.0023/0.0139). Noise-dominated, deep degenerate
  trees, Pearson ≤ 0.23 — superseded by the curated published-44 set.
- **Error-rate grid sensitivity:** grids 1e-5→0.1, 1e-4→0.1, 1e-4→0.5. The 1e-5
  floor is an over-call regime (75 % of matrix ≈1 → degenerate "horrible" tree);
  CV self-corrects to ~0.004–0.005 once the floor is excluded.
- **VAF-based germline filters:** default ≥0.95 and the stricter >5 % (`bulk5pct`)
  filter — neither helped (root rake grew, no recovery gain); replaced by the
  bulk-P(mutation) filter.
- **"Use all 44" experiments:** (a) lowest error rate keeping all 44 (e≈1.4e-4) →
  over-called, Pearson 0.01; (b) all 44 at good rate with signal filter off
  (`published44_allvars/`) → Pearson 0.45 (no gain over the filtered 36). Showed
  using all 44 does not help mt-SCITE.
- **Pre-bulk-P mt-SCITE trees** (e=0.00336 / 0.00379 / 0.00507, Pearson ~0.51) —
  the bulk-P-filtered e=0.00263 tree supersedes these as the headline.
- **MERLIN on the full 44 variants** (2 h and 12 h runs) — did not converge to a
  perfect phylogeny; only the random-30 subset is reported.
- **Multi-seed mt-SCITE convergence check** (1 M iters, seeds 2–4) — MAP scores
  stable (~−1400), confirming convergence; not a figure panel.
- **Diagnostics that motivated the bulk-P filter** (root-rake characterisation,
  promiscuous/recurrent markers 8003_T / 7790_C, depth-saturation of bulk
  P(mutation)) — reasoning behind the method, not figure panels.
