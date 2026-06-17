#!/usr/bin/env bash
#
# run_analysis.sh -- end-to-end regeneration of the Ludwig TF1 method-comparison
# results (the method_performance figure + table).
#
# Pipeline:
#   0. mgatk -> mt-SCITE per-clone count tables
#   1. mt-SCITE: P(mut)>=0.9 germline filter  AND  no-filter (all 44)
#      (prob matrices -> parallel CV -> best error rate -> tree)
#   2. SCITE (all 44) + NJ + UPGMA baselines
#   3. SCITE + MERLIN on the bulk-VAF germline-filtered sets (>5% -> 42, >1% -> 38)
#   4. MERLIN on all 44 (expected: no perfect phylogeny -> N/A in the figure)
#   5. assemble the table + plot the figure
#
# Envs: phyloenv (matrix generation), merlin-env (CV, inference wrappers, MERLIN,
#       metrics, plotting). MERLIN ILP runs are the slow step (~up to MERLIN_TIME_LIMIT
#       each, default 2 h); set NW for CV parallelism.
#
# Usage:  bash src/analyse_data/ludwig/run_analysis.sh
#         NW=12 MERLIN_TIME_LIMIT=7200 bash src/analyse_data/ludwig/run_analysis.sh

set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
cd "$REPO"

# ---- config ----
PHYLO=phyloenv
MERLIN_ENV=merlin-env
NW=${NW:-8}
export MERLIN_TIME_LIMIT=${MERLIN_TIME_LIMIT:-7200}

S=src/analyse_data/ludwig
LUD=results/data_analysis/ludwig
MTSCITE=software/mt-SCITE/mtscite
SCITE=software/SCITE/scite
CVP=software/mt-SCITE/scripts/cv_parallel.py
MERLINPY=software/MERLIN/src/merlin.py
A2N=software/MERLIN/src/A_matrix_to_newick.py
RSCRIPT=${RSCRIPT:-Rscript}

# the canonical 67-sample order (65 subclones + 2 bulk, mix-excluded, sorted);
# fixed at stage 0 and reused everywhere (cell{i+1} = i-th sample)
SAMPLES=$LUD/samples.csv

mkdir -p "$LUD"

# ---- helpers ----
# build a clean CV-input dir: prob matrices with >=7 variants, no sidecar files
build_cv_input () {
  local src=$1 dst=$2
  rm -rf "$dst"; mkdir -p "$dst"
  local f b
  for f in "$src"/*.csv; do
    b=$(basename "$f")
    case "$b" in *_pos.csv|*_ref.csv|samples.csv|germline_excluded.csv) continue;; esac
    [ "$(wc -l < "$f")" -ge 7 ] && cp "$f" "$dst/"
  done
}

# parallel cross-validation (unnormalised LLQ) + strategy-5 best-rate selection
run_cv () {
  local cvin=$1 cvout=$2
  mkdir -p "$cvout"
  conda run -n "$MERLIN_ENV" python "$CVP" \
    --directory "$cvin" --mtscite_bin_path "$MTSCITE" -o "$cvout" \
    --no-normalise -l 200000 -k 3 -r 3 --n_workers "$NW"
  conda run -n "$MERLIN_ENV" python "$S/pick_best_error_rate_ludwig.py" \
    --tree-scores-file "$cvout/val_scores.txt" \
    --star-scores-file "$cvout/val_scores_star_trees.txt" \
    --output-dir "$cvout"
}

# infer the mt-SCITE MAP tree at the CV-selected error rate
infer_mtscite () {
  local mdir=$1 cvout=$2 tdir=$3 m=$4
  mkdir -p "$tdir"
  # resolve the best-rate matrix file + its variant count (float-match, robust to formatting)
  conda run -n "$MERLIN_ENV" python -c "
import pandas as pd, glob, os
r=float(pd.read_csv('$cvout/best_error_rate_5.csv')['best_error_rate'].iloc[0])
cands={os.path.basename(f)[:-4]:f for f in glob.glob('$mdir/*.csv')
       if not (f.endswith('_pos.csv') or f.endswith('_ref.csv')
               or os.path.basename(f) in ('samples.csv','germline_excluded.csv'))}
best=min(cands, key=lambda s: abs(float(s)-r))
print(best, sum(1 for _ in open(cands[best])))
" > /tmp/run_analysis_best.txt
  read -r RATE NVAR < /tmp/run_analysis_best.txt
  echo "    best error rate=$RATE  variants=$NVAR"
  "$MTSCITE" -i "$mdir/$RATE.csv" -n "$NVAR" -m "$m" -r 1 -l 1000000 \
    -max_treelist_size 1 -fd 0.0001 -ad 0.0001 -cc 0.0 -s -a \
    -o "$tdir/tree_$RATE" -seed 1
}

############################################################################
echo "== Stage 0: mgatk -> count tables, canonical sample order, ground-truth tree =="
conda run -n "$PHYLO" python "$S/convert_ludwig_mgatk_to_mtscite.py"
# canonical 67-cell order (deterministic alphanumerical sort, mix-excluded)
conda run -n "$MERLIN_ENV" python "$S/write_canonical_samples.py" --output "$SAMPLES"
M=$(( $(wc -l < "$SAMPLES") - 1 ))   # n samples (=67)
# ground-truth subcloning pedigree as Newick (+ cell->node attachment table)
conda run -n "$MERLIN_ENV" python "$S/export_ground_truth_tree.py" \
  --samples-file "$SAMPLES" --output-dir "$LUD"

############################################################################
echo "== Stage 1a: mt-SCITE P(mut)>=0.9 germline filter (grid 1e-4..0.1) =="
MP_BULKP=$LUD/mutation_prob_matrices_published44_bulkprob90_max0.1
conda run -n "$PHYLO" python "$S/create_mutation_probs_ludwig.py" \
  --restrict-to-published --bulk-prob-threshold 0.9 \
  --error-rate-min 1e-4 --error-rate-max 0.1 --n-error-rates 20 \
  --output-dir "$MP_BULKP"
# guard: matrix column order must equal the canonical sample order
if ! diff -q "$SAMPLES" "$MP_BULKP/samples.csv" >/dev/null; then
  echo "ERROR: matrix sample order != canonical $SAMPLES" >&2; exit 1
fi
build_cv_input "$MP_BULKP" "$LUD/cv_input_published44_bulkprob90_max0.1"
run_cv "$LUD/cv_input_published44_bulkprob90_max0.1" "$LUD/cv_output_published44_bulkprob90_max0.1"
infer_mtscite "$MP_BULKP" "$LUD/cv_output_published44_bulkprob90_max0.1" \
  "$LUD/trees_published44_bulkprob90_max0.1" "$M"

echo "== Stage 1b: mt-SCITE no filter (all 44, grid 1e-4..0.1) =="
MP_NOFILT=$LUD/mutation_prob_matrices_published44_nofilter
conda run -n "$PHYLO" python "$S/create_mutation_probs_ludwig.py" \
  --restrict-to-published --keep-all-variants \
  --error-rate-min 1e-4 --error-rate-max 0.1 --n-error-rates 20 \
  --output-dir "$MP_NOFILT"
build_cv_input "$MP_NOFILT" "$LUD/cv_input_published44_nofilter"
run_cv "$LUD/cv_input_published44_nofilter" "$LUD/cv_output_published44_nofilter"
infer_mtscite "$MP_NOFILT" "$LUD/cv_output_published44_nofilter" \
  "$LUD/trees_published44_nofilter" "$M"

echo "== Build bulk-VAF germline-filtered inputs (shared by SCITE / MERLIN / mt-SCITE) =="
# define the VAF-filtered variant sets ONCE (kept_variants.csv); every method uses the
# identical set -> max-per-bulk VAF>5% (42 var) and VAF>1% (38 var)
B42=$LUD/baselines_published42_bulkvaf5
B38=$LUD/baselines_published38_bulkvaf1
conda run -n "$MERLIN_ENV" python "$S/build_bulkvaf_filtered_baselines.py" \
  --samples-file "$SAMPLES" --vaf-threshold 0.05 --output-dir "$B42"
conda run -n "$MERLIN_ENV" python "$S/build_bulkvaf_filtered_baselines.py" \
  --samples-file "$SAMPLES" --vaf-threshold 0.01 --output-dir "$B38"

echo "== Stage 1c: mt-SCITE on the VAF>5% set (42 var, no signal/proximity) =="
# same variant set as SCITE/MERLIN (--keep-variants), NO P(mut) filter, NO signal/proximity
MP_VAF5=$LUD/mutation_prob_matrices_published42_vaf5_nofilter
conda run -n "$PHYLO" python "$S/create_mutation_probs_ludwig.py" \
  --keep-all-variants --keep-variants "$B42/kept_variants.csv" \
  --error-rate-min 1e-4 --error-rate-max 0.1 --n-error-rates 20 \
  --output-dir "$MP_VAF5"
build_cv_input "$MP_VAF5" "$LUD/cv_input_published42_vaf5_nofilter"
run_cv "$LUD/cv_input_published42_vaf5_nofilter" "$LUD/cv_output_published42_vaf5_nofilter"
infer_mtscite "$MP_VAF5" "$LUD/cv_output_published42_vaf5_nofilter" \
  "$LUD/trees_published42_vaf5_nofilter" "$M"

echo "== Stage 1d: mt-SCITE on the VAF>1% set (38 var, no signal/proximity) =="
MP_VAF1=$LUD/mutation_prob_matrices_published38_vaf1_nofilter
conda run -n "$PHYLO" python "$S/create_mutation_probs_ludwig.py" \
  --keep-all-variants --keep-variants "$B38/kept_variants.csv" \
  --error-rate-min 1e-4 --error-rate-max 0.1 --n-error-rates 20 \
  --output-dir "$MP_VAF1"
build_cv_input "$MP_VAF1" "$LUD/cv_input_published38_vaf1_nofilter"
run_cv "$LUD/cv_input_published38_vaf1_nofilter" "$LUD/cv_output_published38_vaf1_nofilter"
infer_mtscite "$MP_VAF1" "$LUD/cv_output_published38_vaf1_nofilter" \
  "$LUD/trees_published38_vaf1_nofilter" "$M"

############################################################################
echo "== Stage 2: SCITE (all 44) + NJ + UPGMA =="
B44=$LUD/baselines_published44
conda run -n "$MERLIN_ENV" python "$S/build_baseline_inputs_published44.py" \
  --samples-file "$SAMPLES" --output-dir "$B44"
N44=$(wc -l < "$B44/scite_input.txt")
"$SCITE" -i "$B44/scite_input.txt" -n "$N44" -m "$M" -r 1 -l 1000000 \
  -fd 0.005 -ad 0.001 -max_treelist_size 1 -a -o "$B44/scite"
conda run -n "$MERLIN_ENV" python src/baselines/run_nj.py    "$B44/read_counts.npy" "$B44/nj.newick"
conda run -n "$MERLIN_ENV" python src/baselines/run_upgma.py "$B44/read_counts.npy" "$B44/upgma.newick"
# collapse zero-length branches (identical cells) into polytomies (ape::di2multi)
"$RSCRIPT" "$S/collapse_zero_length_branches.R" "$B44/nj.newick"    "$B44/nj_collapsed.newick"
"$RSCRIPT" "$S/collapse_zero_length_branches.R" "$B44/upgma.newick" "$B44/upgma_collapsed.newick"

############################################################################
echo "== Stage 3: SCITE + MERLIN on bulk-VAF germline-filtered sets =="
# inputs already built above; 42-variant (VAF>5%) and 38-variant (VAF>1%) sets
for DIR in "$B42" "$B38"; do
  echo "  -- $DIR --"
  NV=$(wc -l < "$DIR/scite_input.txt")
  "$SCITE" -i "$DIR/scite_input.txt" -n "$NV" -m "$M" -r 1 -l 1000000 \
    -fd 0.005 -ad 0.001 -max_treelist_size 1 -a -o "$DIR/scite"
  conda run -n "$MERLIN_ENV" python "$MERLINPY" \
    -t "$DIR/merlin_total_matrix.csv" -v "$DIR/merlin_variant_matrix.csv" -o "$DIR/merlin"
  conda run -n "$MERLIN_ENV" python "$A2N" \
    -m "$DIR/merlin_Amatrix.csv" -o "$DIR/merlin_cell_tree_fromA.newick"
done

############################################################################
echo "== Stage 3b: MERLIN on random 30-variant subsets of each VAF pool (m<=30) =="
# MERLIN's documented tractable size is m<=30; sample 30 from each pool, 3 seeds, and
# average (Stage 5). RUN STRICTLY SEQUENTIALLY -- Gurobi allows one session at a time,
# so concurrent MERLIN runs fail/contend.
for spec in "vaf5:$B42" "vaf1:$B38"; do
  tag=${spec%%:*}; pool=${spec##*:}/kept_variants.csv
  for s in 1 2 3; do
    d=$LUD/merlin_${tag}_rand30_seed$s
    conda run -n "$MERLIN_ENV" python "$S/build_merlin_input_published44.py" \
      --samples-file "$SAMPLES" --keep-variants "$pool" --n-random 30 --seed "$s" --output-dir "$d"
    conda run -n "$MERLIN_ENV" python "$MERLINPY" \
      -t "$d/merlin_total_matrix.csv" -v "$d/merlin_variant_matrix.csv" -o "$d/merlin"
    # A-matrix is a valid perfect phylogeny even if the ILP hit the time limit
    conda run -n "$MERLIN_ENV" python "$A2N" \
      -m "$d/merlin_Amatrix.csv" -o "$d/merlin_cell_tree_fromA.newick" \
      || echo "    (note) $tag seed$s: A-matrix not a perfect phylogeny"
  done
done

############################################################################
echo "== Stage 4: MERLIN on all 44 (expected: no perfect phylogeny -> N/A) =="
M44=$LUD/merlin_published44
conda run -n "$MERLIN_ENV" python "$S/build_merlin_input_published44.py" \
  --samples-file "$SAMPLES" --output-dir "$M44"
conda run -n "$MERLIN_ENV" python "$MERLINPY" \
  -t "$M44/merlin_total_matrix.csv" -v "$M44/merlin_variant_matrix.csv" -o "$M44/merlin"
# the A-matrix is not a perfect phylogeny here -> conversion fails by design; don't abort
conda run -n "$MERLIN_ENV" python "$A2N" \
  -m "$M44/merlin_Amatrix.csv" -o "$M44/merlin_cell_tree_fromA.newick" \
  || echo "    (expected) MERLIN-44 A-matrix is not a perfect phylogeny -> N/A"

############################################################################
echo "== Stage 5: cell-tree Newicks, RF/triplet distances, assemble table, plot =="
# committed cell-tree Newick (sample-name leaves) for every inference method
conda run -n "$MERLIN_ENV" python "$S/export_method_cell_trees.py" \
  --samples-file "$SAMPLES" --output-dir "$LUD/cell_trees"
# RF (TreeDist) + triplet (tqDist/Quartet) distances vs the ground-truth cell tree
"$RSCRIPT" "$S/compute_tree_distances.R" \
  "$LUD/cell_trees/manifest.csv" "$LUD/cell_trees/ground_truth.newick" \
  "$LUD/tree_distances.csv"
# average MERLIN over the 3 random 30-variant subsets per pool (mean +/- SD)
conda run -n "$MERLIN_ENV" python "$S/aggregate_merlin_subsets.py" \
  --samples-file "$SAMPLES" --seeds 1,2,3 --rscript "$RSCRIPT" \
  --gt "$LUD/cell_trees/ground_truth.newick" \
  --out "$LUD/merlin_subset_performance.csv"
# assemble RMSE/purity/coverage + merge RF/triplet + append averaged MERLIN-subset rows
conda run -n "$MERLIN_ENV" python "$S/assemble_method_performance.py" \
  --samples-file "$SAMPLES" --tree-distances "$LUD/tree_distances.csv" \
  --out "$LUD/method_performance.csv"
conda run -n "$MERLIN_ENV" python "$S/plot_method_performance.py" \
  --csv "$LUD/method_performance.csv" --out "$LUD/method_performance.png"
# Genome Biology-styled figure: purity + coverage only, vector PDF
conda run -n "$MERLIN_ENV" python "$S/plot_method_performance_gb.py" \
  --csv "$LUD/method_performance.csv" --out "$LUD/method_performance_gb.png"
# supplement: RF + triplet distances, same layout
conda run -n "$MERLIN_ENV" python "$S/plot_tree_distances.py" \
  --csv "$LUD/method_performance.csv" --out "$LUD/tree_distances_plot.png"
# per-method best trees + ground-truth tree plots
conda run -n "$MERLIN_ENV" python "$S/plot_best_trees.py" \
  --cell-trees-dir "$LUD/cell_trees" --out "$LUD/best_trees.png"
conda run -n "$MERLIN_ENV" python "$S/plot_ground_truth_tree.py" \
  --cell-trees-dir "$LUD/cell_trees" --out "$LUD/ground_truth_tree_plot.png"
# ground-truth phylogeny (ggtree, clades coloured by clone), A4-width vector PDF
"$RSCRIPT" "$S/plot_ground_truth_ggtree.R" \
  "$LUD/cell_trees/ground_truth.newick" "$LUD/ground_truth_phylogeny.pdf"

echo ""
echo "DONE. Outputs:"
echo "  cell trees    : $LUD/cell_trees/  (one Newick per method + ground_truth)"
echo "  tree distances: $LUD/tree_distances.csv  (RF + triplet vs ground truth)"
echo "  table         : $LUD/method_performance.csv  (RMSE/purity/coverage + RF/triplet)"
echo "  figures       : $LUD/{method_performance,method_performance_gb,tree_distances_plot,best_trees,ground_truth_tree_plot,ground_truth_phylogeny}.{png,pdf}"
