#!/usr/bin/env Rscript
# Robinson-Foulds (TreeDist) and triplet (tqDist via Quartet) distances between each
# method's cell tree and the ground-truth cell tree.
#
# Reads cell_trees/manifest.csv (one sample-name-labelled cell-tree Newick per method,
# written by export_method_cell_trees.py) and the ground-truth cell tree; writes
# tree_distances.csv with raw + normalised RF and triplet distances (0 = identical to
# ground truth; lower = better).
#
# Notes:
#  * RobinsonFoulds is namespace-qualified (TreeDist::) -- Quartet masks the name with a
#    broken deprecated version. RF is computed on the trees as read (unrooted splits);
#    polytomies are handled natively. normalize=TRUE divides by the max possible RF.
#  * Triplet distance is defined on ROOTED trees, so both trees are rooted at a single
#    bulk tip (the experimental founder) before comparison; normalised by choose(n,3).
#
# Usage:
#   Rscript compute_tree_distances.R <manifest.csv> <ground_truth.newick> <out.csv>

suppressMessages({library(TreeDist); library(Quartet); library(ape); library(TreeTools)})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("usage: compute_tree_distances.R <manifest> <gt_newick> <out>")
manifest_path <- args[1]; gt_path <- args[2]; out_path <- args[3]

gt <- read.tree(gt_path)
n <- length(gt$tip.label)
total_triplets <- choose(n, 3)
gt_splits <- NSplits(gt)   # resolved internal bipartitions in the ground truth
outgroup <- grep("bulk1", gt$tip.label, value = TRUE)[1]   # single founder tip
root_t <- function(t) root(t, outgroup = outgroup, resolve.root = TRUE)

gt_rooted_file <- tempfile(fileext = ".nwk")
write.tree(root_t(gt), gt_rooted_file)

m <- read.csv(manifest_path, stringsAsFactors = FALSE)
rows <- list()
for (i in seq_len(nrow(m))) {
  meth <- m$method[i]; nwk <- m$newick[i]
  if (meth == "ground_truth" || is.na(nwk) || nwk == "" || !file.exists(nwk)) next
  t <- read.tree(nwk)
  if (!setequal(t$tip.label, gt$tip.label)) {
    warning(sprintf("%s: leaf set != ground truth; skipped", meth)); next
  }
  rf_raw  <- TreeDist::RobinsonFoulds(t, gt, normalize = FALSE)
  rf_norm <- TreeDist::RobinsonFoulds(t, gt, normalize = TRUE)
  n_splits <- NSplits(t)                      # tree resolution (internal bipartitions)
  tf <- tempfile(fileext = ".nwk"); write.tree(root_t(t), tf)
  trip_raw <- as.numeric(Quartet::TripletDistance(tf, gt_rooted_file)); unlink(tf)
  rows[[length(rows) + 1]] <- data.frame(
    method = meth, group = m$group[i],
    n_splits = n_splits, gt_splits = gt_splits, rf_denom = n_splits + gt_splits,
    rf = rf_raw, rf_norm = round(rf_norm, 4),
    triplet = trip_raw, triplet_norm = round(trip_raw / total_triplets, 4),
    stringsAsFactors = FALSE)
}
res <- do.call(rbind, rows)
write.csv(res, out_path, row.names = FALSE)
cat(sprintf("n leaves = %d, total triplets = %d\n", n, total_triplets))
print(res, row.names = FALSE)
cat(sprintf("\nwrote %s\n", out_path))
