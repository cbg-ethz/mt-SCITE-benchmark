#!/usr/bin/env Rscript
# Plot the Ludwig TF1 ground-truth cell tree as a phylogeny (ggtree), branches and
# tips coloured by clone (founder lineage). Input is the leaves-only cell tree
# (cell_trees/ground_truth.newick; 67 sample-name tips). Clades of the same clone are
# coloured via groupOTU; the ancestral backbone is grey. No branch lengths -> cladogram.
#
# Usage:
#   Rscript plot_ground_truth_ggtree.R <ground_truth.newick> <out.pdf>

suppressMessages({library(ape); library(ggtree); library(ggplot2)})

args <- commandArgs(trailingOnly = TRUE)
newick  <- if (length(args) >= 1) args[1] else "results/data_analysis/ludwig/cell_trees/ground_truth.newick"
out_pdf <- if (length(args) >= 2) args[2] else "results/data_analysis/ludwig/ground_truth_phylogeny.pdf"

CLONE_COLOR <- c(
  C9 = "#ff4346", D6 = "#00a54e", G10 = "#0089c9", B9 = "#dcabd0",
  C10 = "#78dcec", C4 = "#ffa09f", C7 = "#ffce6e", D3 = "#a6daa4",
  A9 = "#00b5b0", B11 = "#ff7787", B5 = "#997f53", F4 = "#9f9f9f",
  D2 = "#ffec3b", B3 = "#ffa816", G11 = "#b36bad", Bulk = "#233c85")

tr <- read.tree(newick)
# clone = founder lineage = 3rd token of the sample name (read.tree turns "_" into " ")
tip_clone <- vapply(strsplit(tr$tip.label, "[ _]"), function(x) x[3], character(1))
tip_clone <- ifelse(tip_clone == "bulk", "Bulk", tip_clone)
names(tip_clone) <- tr$tip.label

grp <- split(names(tip_clone), tip_clone)          # clone -> its tips (a clade)
tr <- groupOTU(tr, grp, group_name = "clone")      # colours branches by clade

# groupOTU labels the ancestral backbone "0"; colour it grey and keep it off the legend
pal <- c(CLONE_COLOR, `0` = "grey75")

# root at the TOP, tips along the bottom (layout_dendrogram) -> a wide, short tree
p <- ggtree(tr, aes(color = clone), size = 0.35) +
  geom_tippoint(aes(color = clone), size = 0.9, stroke = 0) +
  layout_dendrogram() +
  scale_color_manual(values = pal, breaks = names(CLONE_COLOR),
                     name = "Clone (founder lineage)") +
  guides(color = guide_legend(nrow = 2, override.aes = list(size = 1.8))) +
  ggtitle("Ludwig TF1 ground-truth phylogeny (cells coloured by clone)") +
  theme(legend.position = "bottom",
        legend.key.size = unit(0.25, "cm"),
        legend.text = element_text(size = 6),
        legend.title = element_text(size = 7),
        plot.title = element_text(size = 8, hjust = 0.5),
        plot.margin = margin(2, 2, 2, 2))

# 0.9 x A4 page width (21 cm) wide, 7 cm tall
W_CM <- 0.9 * 21
H_CM <- 7
ggsave(out_pdf, p, width = W_CM, height = H_CM, units = "cm")
out_png <- sub("\\.pdf$", ".png", out_pdf)
ggsave(out_png, p, width = W_CM, height = H_CM, units = "cm", dpi = 300)
cat(sprintf("tips=%d  clones=%d\nwrote %s\nwrote %s\n",
            length(tr$tip.label), length(grp), out_pdf, out_png))
