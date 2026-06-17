# Ludwig TF1 method-comparison outputs

Benchmark of lineage-inference methods (mt-SCITE, SCITE, MERLIN, NJ, UPGMA) against
the experimentally known subcloning pedigree of the Ludwig et al. TF1 experiment
(bulk ATAC-seq of 65 clonally expanded subpopulations + 2 bulk founder samples; 44
published mitochondrial variants).

**Regenerate everything:** `bash src/analyse_data/ludwig/run_analysis.sh`
(envs: `phyloenv` for matrix generation, `merlin-env` for everything else; R for
TreeDist/Quartet/ggtree). Scripts live in `src/analyse_data/ludwig/`.

## Headline results

| file | contents |
|---|---|
| `method_performance.csv` | master table: per method — normalised cell-cell RMSE, node purity, clone coverage, RF (`rf`,`rf_norm`,`n_splits`), triplet (`triplet`,`triplet_norm`), MERLIN `opt_gap`, and `*_sd` for the averaged MERLIN-subset rows |
| `method_performance.{png,pdf}` | main figure — 3 panels (RMSE, purity, coverage), family-coloured bars, optimal line, N/A + convergence-gap flags |
| `method_performance_gb.{png,pdf}` | Genome Biology variant — purity + coverage only, no bar values / gap text, vector PDF |
| `tree_distances.csv` | RF (TreeDist) + triplet (tqDist/Quartet) distance of each method's cell tree to the ground truth |
| `tree_distances_plot.{png,pdf}` | supplement figure — normalised RF + triplet, same layout |
| `best_trees.{png,pdf}` | 2×2 grid of each method's best tree, cells coloured by clone (squares = mutation nodes, white circles = ancestral cells) |

## Ground truth

| file | contents |
|---|---|
| `ground_truth_tree.newick` | subcloning pedigree (clone names at internal+leaf nodes) — used for distances |
| `ground_truth_cell_tree.newick` | leaves-only cell tree, 67 sample-name tips (sampled-ancestor convention) |
| `ground_truth_attachments.csv` | cell → sample → pedigree node mapping |
| `ground_truth_tree_plot.{png,pdf}` | cell-lineage diagram (white circle = unobserved cell) |
| `ground_truth_phylogeny.{png,pdf}` | ggtree phylogeny, clades coloured by clone (A4-width) |
| `samples.csv` | canonical 67-sample order (cell{i+1} = i-th sample) used everywhere |

## Per-method working directories

Each mt-SCITE condition is a triple `mutation_prob_matrices_<C>/` → `cv_{input,output}_<C>/` → `trees_<C>/`:

| `<C>` | mt-SCITE condition |
|---|---|
| `published44_bulkprob90_max0.1` | P(mutation) ≥ 0.9 germline filter (headline) |
| `published44_nofilter` | all 44 variants, no filtering |
| `published42_vaf5_nofilter` | VAF>5% germline set (42 variants) |
| `published38_vaf1_nofilter` | VAF>1% germline set (38 variants) |

Baselines and MERLIN:

| dir | contents |
|---|---|
| `baselines_published44/` | SCITE (all 44) + NJ + UPGMA (`*.newick`, `*_collapsed.newick`) |
| `baselines_published42_bulkvaf5/` | SCITE **and** MERLIN on the VAF>5% set (+ `kept/dropped_variants.csv`) |
| `baselines_published38_bulkvaf1/` | SCITE **and** MERLIN on the VAF>1% set |
| `merlin_published44/` | MERLIN on all 44 — no perfect phylogeny (N/A) |
| `merlin_{vaf5,vaf1}_rand30_seed{1,2,3}/` | MERLIN on random 30-variant subsets (m≤30); averaged → `merlin_subset_performance.csv` |

## Other

- `cell_trees/` — one sample-name-labelled cell-tree Newick per method + `ground_truth.newick` + `manifest.csv`; the single source of trees scored for distances/RF/triplet.
- `archive/` — superseded exploratory runs (earlier error-rate grids, VAF/germline variants, genome-wide runs, old MERLIN dirs); not produced by `run_analysis.sh`.
- `_merlin_subset_*.csv` — transient intermediates from the MERLIN-subset aggregation.
