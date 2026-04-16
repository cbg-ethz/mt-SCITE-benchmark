#!/usr/bin/env Rscript
# Create read count input for mt-SCITE from MAESTER/maegatk data
# Analogous to create_count_input_mtSCITE_116_parallel.R for REDEEM
# Data: GSM5534706_BPDCN712_10x_MAESTER_maegatk.rds (Miller et al., 2022)

library(SummarizedExperiment)
library(dplyr)
library(reticulate)

#------------------------------------------------------------------------------#
# 1. Load Data
#------------------------------------------------------------------------------#

dat_path <- "data/data_miller_maester_2022/GSM5534706_BPDCN712_10x_MAESTER_maegatk.rds"
dat <- readRDS(dat_path)

cat("=== Loading MAESTER Data ===\n")
cat("Positions:", nrow(dat), "\n")
cat("Cells:", ncol(dat), "\n")

#------------------------------------------------------------------------------#
# 2. Extract Base Counts (combining forward + reverse strands)
#------------------------------------------------------------------------------#

# Get total counts per base (forward + reverse)
A_counts <- assays(dat)$A_counts_fw + assays(dat)$A_counts_rev
C_counts <- assays(dat)$C_counts_fw + assays(dat)$C_counts_rev
G_counts <- assays(dat)$G_counts_fw + assays(dat)$G_counts_rev
T_counts <- assays(dat)$T_counts_fw + assays(dat)$T_counts_rev

# Convert to regular matrices
A_mat <- as.matrix(A_counts)
C_mat <- as.matrix(C_counts)
G_mat <- as.matrix(G_counts)
T_mat <- as.matrix(T_counts)

# Total coverage at each position per cell
total_mat <- A_mat + C_mat + G_mat + T_mat

# Get reference allele at each position
ref_allele <- as.character(rowData(dat)$refAllele)

# Cell barcodes
cells <- colnames(dat)
n_cells <- length(cells)

cat("Total cells:", n_cells, "\n\n")


#------------------------------------------------------------------------------#
# 3. Read Informative Variants from file
#------------------------------------------------------------------------------#
library(stringr)

voi = read.csv("data/data_miller_maester_2022/4.3_vois_order.txt", header = F)
voi$pos = str_extract(voi$V1, pattern = "[0-9]+")
voi$ref = str_extract(voi$V1, pattern = "[A-Z]")
voi$mut = str_extract(voi$V1, pattern = "[A-Z]$")
colnames(voi)[1] = "variant_label"

n_variants = nrow(voi)
variant_labels = voi$variant_label
#------------------------------------------------------------------------------#
# 4. Get Variant positive cells from file
#------------------------------------------------------------------------------#
cells = read.csv("data/data_miller_maester_2022/4.4_positive_cells.txt", sep = "\t")
cells

cell_labels = unique(cells$cell)
n_cells = length(unique(cell_labels))

#------------------------------------------------------------------------------#
# 5. Get Variant allele freqs
#------------------------------------------------------------------------------#
out = array(0L, dim = c(n_cells, n_variants, 4),
                dimnames = list(cell_labels, variant_labels, 
                                c("A","C","G","T")))
ref = voi$ref

for (cell in cells$cell){
  for (v_pos in as.numeric(voi$pos)){
    
    # Get counts for this cell and variant
    counts_list <- list(A = A_mat[v_pos, cell], C = C_mat[v_pos, cell], 
                        G = G_mat[v_pos, cell], T = T_mat[v_pos, cell])
    counts_list
    var = voi[voi$pos == v_pos, "variant_label"]
    out[cell, var, ] = as.integer(counts_list)
    
    }
}

#------------------------------------------------------------------------------#
# 6. Save results
#------------------------------------------------------------------------------#

# save read counts
np <- import("numpy")
np$save("results/data_analysis/maester/read_counts.npy", out)

# save cell names (row order matches read_counts.npy dimension 0)
write.csv(x = data.frame(cell = cell_labels),
          file = "results/data_analysis/maester/cell_names.csv",
          quote = FALSE, row.names = FALSE)

# save reference alleles
write.csv(x=ref, file = "results/data_analysis/maester/ref.csv",
                   quote = F, row.names = F)

# save genomic positions (needed for proximity filter)
write.csv(x=as.numeric(voi$pos), file = "results/data_analysis/maester/pos.csv",
                   quote = F, row.names = F)

#------------------------------------------------------------------------------#
# 7. Compute genome-wide per-cell VAF and recover informative variants
#    (mirrors van Galen et al. MAESTER 2021, script 4.2)
#    https://github.com/petervangalen/MAESTER-2021/blob/main/4_CH_sample/4.2_Variant_Selection.R
#
#    Memory strategy: never build the full ~49k x n_cells AF matrix.
#    Process one alt base at a time (~12k variants), compute row-wise
#    summary stats, then discard. Compute quality only for pre-filtered
#    candidates, accessing assays row-by-row (not converting all to dense).
#------------------------------------------------------------------------------#
library(tidyverse)

positions <- start(rowRanges(dat))
bases <- c("A", "C", "G", "T")
count_mats <- list(A = A_mat, C = C_mat, G = G_mat, T = T_mat)
n_all_cells <- ncol(dat)

# 7a. Compute per-variant summary statistics ---------------------------------
#     One alt base at a time to stay within memory limits.
cat("Computing per-variant summary statistics...\n")

summary_list <- list()
for (alt in bases) {
  mask <- ref_allele != alt

  af_sub <- count_mats[[alt]][mask, , drop = FALSE] / total_mat[mask, , drop = FALSE] * 100
  af_sub[is.nan(af_sub)] <- 0

  summary_list[[alt]] <- tibble(
    var     = paste0(positions[mask], "_", ref_allele[mask], ">", alt),
    pos     = positions[mask],
    mean_af = rowMeans(af_sub),
    n0      = rowSums(af_sub == 0),
    n1      = rowSums(af_sub > 1),
    n5      = rowSums(af_sub > 5),
    n10     = rowSums(af_sub > 10),
    n50     = rowSums(af_sub > 50)
  )

  rm(af_sub); gc()
  cat(sprintf("  Processed alt=%s: %d variants\n", alt, sum(mask)))
}

vars.tib <- bind_rows(summary_list)
rm(summary_list); gc()
cat("Total variants:", nrow(vars.tib), "\n")

# 7b. Add mean coverage per position ----------------------------------------
cov_mat <- as.matrix(assays(dat)[["coverage"]])
mean_cov_vec <- rowMeans(cov_mat)
rm(cov_mat); gc()

# positions are 1:16569 matching row indices in maegatk output
vars.tib$mean_cov <- mean_cov_vec[vars.tib$pos]

# 7c. First-pass filter (coverage + clonality) before quality ----------------
#     Use the RELAXED clonality threshold (>50% absent) so that quality is
#     computed for all candidates needed by both the validation (strict) and
#     the mt-SCITE (relaxed) selections downstream.
#     n0 = number of cells where VAF is exactly 0, so n0 > 0.5 * n_all_cells
#     selects variants absent in >50% of cells (excludes germline).
vars_prefilter.tib <- vars.tib %>%
  filter(mean_cov > 5, n0 > 0.5 * n_all_cells) %>%
  filter(!grepl("^3107_", var))

cat("After coverage/clonality pre-filter:", nrow(vars_prefilter.tib), "variants\n")

# 7d. Compute mean base quality for pre-filtered candidates only ------------
#     Group by mutation base and batch-extract the 4 needed assay matrices
#     once per base (only the rows needed), instead of hitting assays(dat)
#     8 times per variant.
cat("Computing mean base quality for", nrow(vars_prefilter.tib), "candidates...\n")

vars_prefilter.tib$mut <- sub(".*>", "", vars_prefilter.tib$var)
vars_prefilter.tib$quality <- NA_real_

for (base in bases) {
  idx <- which(vars_prefilter.tib$mut == base)
  if (length(idx) == 0) next

  pos_needed <- vars_prefilter.tib$pos[idx]
  cat(sprintf("  Quality for %d variants with alt=%s\n", length(idx), base))

  # Extract only the rows we need (not full 16569 x n_cells)
  cnt_fw  <- as.matrix(assays(dat)[[paste0(base, "_counts_fw")]][pos_needed, , drop = FALSE])
  qua_fw  <- as.matrix(assays(dat)[[paste0(base, "_qual_fw")]][pos_needed, , drop = FALSE])
  cnt_rev <- as.matrix(assays(dat)[[paste0(base, "_counts_rev")]][pos_needed, , drop = FALSE])
  qua_rev <- as.matrix(assays(dat)[[paste0(base, "_qual_rev")]][pos_needed, , drop = FALSE])

  for (j in seq_along(idx)) {
    cov_fw  <- cnt_fw[j, ] > 0
    cov_rev <- cnt_rev[j, ] > 0
    vars_prefilter.tib$quality[idx[j]] <- mean(c(qua_fw[j, cov_fw], qua_rev[j, cov_rev]))
  }

  rm(cnt_fw, qua_fw, cnt_rev, qua_rev); gc()
}

vars_prefilter.tib$mut <- NULL

# Apply quality filter
vars_filter.tib <- vars_prefilter.tib %>% filter(quality >= 30)

cat("After quality filter (>=30):", nrow(vars_filter.tib), "variants\n")

# 7e. Apply blocklist from K562/BT142 cell line controls ----------------------
#     Variants detected in both cell lines at similar levels are likely artifacts.
backgroundvars.tib <- read_tsv(
  "data/data_miller_maester_2022/TenX_CellLineMix_Variants1.txt",
  show_col_types = FALSE
) %>%
  select(var, mean_cov.unionCells, mean_af.K562, mean_af.BT142)

# Fold change between cell lines (authors' var_fc function)
var_fc <- function(a, b) {
  x <- min(a, abs(100 - a))
  y <- min(b, abs(100 - b))
  d <- abs(a - b)
  z <- (min(x, y) + d) / min(x, y)
  return(z)
}

backgroundvars.tib$FoldChange <- apply(backgroundvars.tib, 1, function(x) {
  var_fc(as.numeric(x[3]), as.numeric(x[4]))
})

# Blocklist: good coverage, detected in both cell lines, but no large difference
blocklist.var <- backgroundvars.tib %>%
  filter(mean_cov.unionCells > 5) %>%
  filter(between(mean_af.K562, 0.1, 99.9),
         between(mean_af.BT142, 0.1, 99.9),
         FoldChange < 5) %>%
  pull(var)

# Also block variants with N in the name (position 3107)
blocklist.var <- c(blocklist.var,
                   backgroundvars.tib$var[grepl("N", backgroundvars.tib$var)])

# Apply blocklist + manual exclusion of 1583_A>G
n_before_block <- nrow(vars_filter.tib)
vars_filter.tib <- vars_filter.tib %>%
  filter(!var %in% c(blocklist.var, "1583_A>G"))

cat(sprintf("After blocklist: %d variants (removed %d)\n",
            nrow(vars_filter.tib), n_before_block - nrow(vars_filter.tib)))

# 7f. VALIDATION: reproduce the authors' 26 variants -------------------------
#     Apply the STRICT filters (n0 > 0.9, n50 >= 10) to confirm we recover
#     the same variant set as van Galen et al.
cat("=== Validation: reproducing authors' 26 variants ===\n")

# Apply strict clonality filter on top of the already quality+blocklist filtered set
vars_strict.tib <- vars_filter.tib %>%
  filter(n0 > 0.9 * n_all_cells)

# Test the authors' threshold combinations
conditions.tib <- expand.grid(
  min_clone_size = c(5, 10),
  min_vaf = c("n10", "n50"),
  stringsAsFactors = FALSE
) %>%
  as_tibble() %>%
  mutate(n_vois = NA_integer_)

for (i in seq_len(nrow(conditions.tib))) {
  cs <- conditions.tib$min_clone_size[i]
  vf <- conditions.tib$min_vaf[i]
  selected <- vars_strict.tib %>% filter(.data[[vf]] >= cs)
  conditions.tib$n_vois[i] <- nrow(selected)
  cat(sprintf("  %s >= %d cells: %d variants\n", vf, cs, nrow(selected)))
}

# Authors' final criterion (a==4): n50 >= 10
voi_recovered <- vars_strict.tib %>% filter(n50 >= 10)
cat(sprintf("\nStrict selection (>=10 cells with >50%% VAF): %d variants\n", nrow(voi_recovered)))

# Compare with known 26 variants
known <- voi$variant_label
n_recovered <- sum(known %in% voi_recovered$var)
n_missed    <- sum(!known %in% voi_recovered$var)
n_extra     <- sum(!voi_recovered$var %in% known)

cat(sprintf("  Recovered: %d / %d known variants\n", n_recovered, length(known)))
cat(sprintf("  Missed:    %d\n", n_missed))
cat(sprintf("  Extra:     %d\n\n", n_extra))

if (n_missed > 0) {
  missed <- known[!known %in% voi_recovered$var]
  missed_info <- vars.tib %>%
    filter(var %in% missed) %>%
    select(var, mean_af, mean_cov, n0, n10, n50)
  cat("  Missed variants (why didn't they pass?):\n")
  print(as.data.frame(missed_info))
  cat("\n")
}

if (n_extra > 0) {
  extra_info <- voi_recovered %>%
    filter(!var %in% known) %>%
    select(var, mean_af, mean_cov, quality, n10, n50)
  cat("  Extra variants (not in known 26):\n")
  print(as.data.frame(extra_info))
  cat("\n")
}

# 7g. MT-SCITE SELECTION: relaxed filters for tree inference ------------------
#     All data-quality filters already applied above:
#       quality >= 30, mean_cov > 5, blocklist, exclude germline (n0 > 0.5)
#     No additional signal threshold — let the probabilistic model + error rate
#     learning decide which variants carry real signal (analogous to the YFV
#     pipeline in compute_mutations_probabilities_YFV2001_and_run_mtSCITE.ipynb).
cat("=== mt-SCITE selection: all quality-filtered variants for tree inference ===\n")

voi_mtscite <- vars_filter.tib

cat(sprintf("mt-SCITE variant set: %d variants (quality >= 30, mean_cov > 5, non-germline, non-blocklist)\n",
            nrow(voi_mtscite)))
cat(sprintf("  (vs. %d variants from authors' strict filters)\n\n", nrow(voi_recovered)))

# Show how many of the original 26 are included
n_orig_in_mtscite <- sum(known %in% voi_mtscite$var)
cat(sprintf("  Includes %d / %d of the authors' 26 variants\n", n_orig_in_mtscite, length(known)))
cat(sprintf("  Additional variants: %d\n\n", nrow(voi_mtscite) - n_orig_in_mtscite))

cat("mt-SCITE variant set:\n")
print(as.data.frame(voi_mtscite %>% select(var, mean_af, mean_cov, quality, n0, n1, n10, n50)))

#------------------------------------------------------------------------------#
# 8. Build positive cells tibble and save mt-SCITE variant set
#    (mirrors authors' approach in 4.2, lines 227ff)
#------------------------------------------------------------------------------#

# Parse variant info from labels
mtscite_vars <- voi_mtscite$var
mtscite_pos  <- as.numeric(sub("_.*", "", mtscite_vars))
mtscite_ref  <- sub(">.*", "", sub("^[0-9]+_", "", mtscite_vars))
mtscite_n_variants <- length(mtscite_vars)

# 8a. List cell IDs that are positive for each variant (VAF > 1%) ------------
positive_cells.ls <- list()
for (v in mtscite_vars) {
  pos <- as.numeric(sub("_.*", "", v))
  alt <- sub(".*>", "", v)
  vaf_vec <- count_mats[[alt]][pos, ] / total_mat[pos, ] * 100
  vaf_vec[is.nan(vaf_vec)] <- 0
  positive_cells.ls[[v]] <- names(vaf_vec)[vaf_vec > 1]
}

# Build tibble of cells marked by each variant
positive_cells_mtscite.tib <- as_tibble(
  bind_rows(lapply(positive_cells.ls, function(x) data.frame(cell = x)),
            .id = "variant")[, 2:1]
) %>%
  mutate(variant = factor(variant, levels = mtscite_vars))

# Add coverage per cell per variant position (total_mat is already in memory)
positive_cells_mtscite.tib$cov <- apply(positive_cells_mtscite.tib, 1, function(x) {
  total_mat[as.numeric(sub("_.*", "", x[2])), x[1]]
})

# 8b. Add CellType -----------------------------------------------------------
#     Source: 4.4_positive_cells.txt (covers cells positive for original 26 variants).
#     Cells only in the relaxed set will have NA CellType.
celltype_lookup <- read.csv(
  "data/data_miller_maester_2022/4.4_positive_cells.txt", sep = "\t"
) %>%
  select(cell, CellType) %>%
  distinct(cell, .keep_all = TRUE)

positive_cells_mtscite.tib <- positive_cells_mtscite.tib %>%
  left_join(celltype_lookup, by = "cell")

# 8c. Add TRB_CDR3 from TCR clonotypes ---------------------------------------
#     TCR CSV barcodes lack the "-1" suffix used in the SummarizedExperiment.
tcr.tib <- read_csv(
  "data/data_miller_maester_2022/GSM5534712_BPDCN712_TCR_clonotypes.csv",
  show_col_types = FALSE
) %>%
  select(BC, TRB_CDR3) %>%
  mutate(cell = paste0(BC, "-1"))

positive_cells_mtscite.tib <- positive_cells_mtscite.tib %>%
  left_join(select(tcr.tib, cell, TRB_CDR3), by = "cell")

n_unique_cells <- length(unique(positive_cells_mtscite.tib$cell))
cat(sprintf("mt-SCITE positive cells tibble: %d entries, %d unique cells, %d variants\n",
            nrow(positive_cells_mtscite.tib), n_unique_cells, mtscite_n_variants))
cat(sprintf("  CellType available: %d / %d cells\n",
            sum(!is.na(positive_cells_mtscite.tib$CellType)), nrow(positive_cells_mtscite.tib)))
cat(sprintf("  TRB_CDR3 available: %d / %d cells\n",
            sum(!is.na(positive_cells_mtscite.tib$TRB_CDR3)), nrow(positive_cells_mtscite.tib)))

# 8d. Build 3D read count array (cells x variants x 4 bases) -----------------
unique_cells_mtscite <- unique(positive_cells_mtscite.tib$cell)
mtscite_n_cells <- length(unique_cells_mtscite)

out_mtscite <- array(0L, dim = c(mtscite_n_cells, mtscite_n_variants, 4),
                     dimnames = list(unique_cells_mtscite, mtscite_vars,
                                     c("A", "C", "G", "T")))

for (k in seq_along(mtscite_vars)) {
  pos <- mtscite_pos[k]
  out_mtscite[, k, 1] <- as.integer(A_mat[pos, unique_cells_mtscite])
  out_mtscite[, k, 2] <- as.integer(C_mat[pos, unique_cells_mtscite])
  out_mtscite[, k, 3] <- as.integer(G_mat[pos, unique_cells_mtscite])
  out_mtscite[, k, 4] <- as.integer(T_mat[pos, unique_cells_mtscite])
}

# 8e. Save -------------------------------------------------------------------
np$save("results/data_analysis/maester/read_counts_mtscite.npy", out_mtscite)

write.csv(x = data.frame(cell = unique_cells_mtscite),
          file = "results/data_analysis/maester/cell_names_mtscite.csv",
          quote = FALSE, row.names = FALSE)

write.csv(x = mtscite_ref, file = "results/data_analysis/maester/ref_mtscite.csv",
          quote = FALSE, row.names = FALSE)

write.csv(x = mtscite_pos, file = "results/data_analysis/maester/pos_mtscite.csv",
          quote = FALSE, row.names = FALSE)

cat(sprintf("Saved: read_counts_mtscite.npy (%d cells x %d variants x 4)\n",
            mtscite_n_cells, mtscite_n_variants))
cat(sprintf("Saved: ref_mtscite.csv (%d reference alleles)\n", length(mtscite_ref)))
cat(sprintf("Saved: pos_mtscite.csv (%d genomic positions)\n", length(mtscite_pos)))

#------------------------------------------------------------------------------#
# 9. Build and save mt-SCITE variant set 2 (strict 90% germline filter)
#    Same quality/blocklist filters as set 1, but requires absence in >90%
#    of cells (n0 > 0.9 * n_all_cells) — excludes low-frequency germline.
#    No signal threshold — let the probabilistic model decide.
#------------------------------------------------------------------------------#
cat("\n=== mt-SCITE selection 2: strict germline filter (90%) ===\n")

voi_mtscite_2 <- vars_strict.tib %>%   # already filtered at n0 > 0.9 * n_all_cells
  filter(n10 >= 5)

cat(sprintf("mt-SCITE set 2: %d variants (quality >= 30, mean_cov > 5, n0 > 0.9, n10 >= 5, non-blocklist)\n",
            nrow(voi_mtscite_2)))
cat(sprintf("  (vs. %d in relaxed set 1, %d in authors' 26)\n\n",
            nrow(voi_mtscite), nrow(voi_recovered)))

# Parse variant info
mtscite2_vars <- voi_mtscite_2$var
mtscite2_pos  <- as.numeric(sub("_.*", "", mtscite2_vars))
mtscite2_ref  <- sub(">.*", "", sub("^[0-9]+_", "", mtscite2_vars))
mtscite2_n_variants <- length(mtscite2_vars)

# Positive cells (VAF > 1%)
positive_cells2.ls <- list()
for (v in mtscite2_vars) {
  pos <- as.numeric(sub("_.*", "", v))
  alt <- sub(".*>", "", v)
  vaf_vec <- count_mats[[alt]][pos, ] / total_mat[pos, ] * 100
  vaf_vec[is.nan(vaf_vec)] <- 0
  positive_cells2.ls[[v]] <- names(vaf_vec)[vaf_vec > 1]
}

positive_cells_mtscite2.tib <- as_tibble(
  bind_rows(lapply(positive_cells2.ls, function(x) data.frame(cell = x)),
            .id = "variant")[, 2:1]
) %>%
  mutate(variant = factor(variant, levels = mtscite2_vars))

# Build 3D read count array
unique_cells_mtscite2 <- unique(positive_cells_mtscite2.tib$cell)
mtscite2_n_cells <- length(unique_cells_mtscite2)

out_mtscite_2 <- array(0L, dim = c(mtscite2_n_cells, mtscite2_n_variants, 4),
                       dimnames = list(unique_cells_mtscite2, mtscite2_vars,
                                       c("A", "C", "G", "T")))

for (k in seq_along(mtscite2_vars)) {
  pos <- mtscite2_pos[k]
  out_mtscite_2[, k, 1] <- as.integer(A_mat[pos, unique_cells_mtscite2])
  out_mtscite_2[, k, 2] <- as.integer(C_mat[pos, unique_cells_mtscite2])
  out_mtscite_2[, k, 3] <- as.integer(G_mat[pos, unique_cells_mtscite2])
  out_mtscite_2[, k, 4] <- as.integer(T_mat[pos, unique_cells_mtscite2])
}

# Save
np$save("results/data_analysis/maester/read_counts_mtscite_2.npy", out_mtscite_2)

write.csv(x = data.frame(cell = unique_cells_mtscite2),
          file = "results/data_analysis/maester/cell_names_mtscite_2.csv",
          quote = FALSE, row.names = FALSE)

write.csv(x = mtscite2_ref, file = "results/data_analysis/maester/ref_mtscite_2.csv",
          quote = FALSE, row.names = FALSE)

write.csv(x = mtscite2_pos, file = "results/data_analysis/maester/pos_mtscite_2.csv",
          quote = FALSE, row.names = FALSE)

cat(sprintf("Saved: read_counts_mtscite_2.npy (%d cells x %d variants x 4)\n",
            mtscite2_n_cells, mtscite2_n_variants))
cat(sprintf("Saved: ref_mtscite_2.csv (%d reference alleles)\n", length(mtscite2_ref)))
cat(sprintf("Saved: pos_mtscite_2.csv (%d genomic positions)\n", length(mtscite2_pos)))

