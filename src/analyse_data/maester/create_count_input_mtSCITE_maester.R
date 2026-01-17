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

n_cells = nrow(cells)
cell_labels = cells$cell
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

# save reference alleles
write.csv(x=ref, file = "results/data_analysis/maester/ref.csv",
                   quote = F, row.names = F)
