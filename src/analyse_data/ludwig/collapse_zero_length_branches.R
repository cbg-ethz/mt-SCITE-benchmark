#!/usr/bin/env Rscript
# Collapse exactly-zero-length internal branches of a Newick tree into
# multifurcations (polytomies) with ape::di2multi.
#
# NJ / UPGMA resolve cells with identical binarised VAF profiles (Hamming
# distance 0) into an arbitrary fully-bifurcating ladder of zero-length branches.
# Those bifurcations are not real resolution; collapsing them makes the tree's
# topology honest and consistent with the other methods (which already represent
# identical cells as polytomies), for both topological cell-cell distance and the
# RF / triplet comparisons. Branch lengths here are integer mutation counts, so any
# tolerance in (0,1) collapses only the exact zeros.
#
# Usage:
#   Rscript collapse_zero_length_branches.R <in.newick> <out.newick> [tol]

suppressMessages(library(ape))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("usage: collapse_zero_length_branches.R <in> <out> [tol]")
infile <- args[1]; outfile <- args[2]
tol <- if (length(args) >= 3) as.numeric(args[3]) else 1e-8

tr <- read.tree(infile)
n_before <- Nnode(tr)
tr2 <- di2multi(tr, tol = tol)
write.tree(tr2, outfile)
cat(sprintf("%s: internal nodes %d -> %d (collapsed branches <= %g) -> %s\n",
            basename(infile), n_before, Nnode(tr2), tol, basename(outfile)))
