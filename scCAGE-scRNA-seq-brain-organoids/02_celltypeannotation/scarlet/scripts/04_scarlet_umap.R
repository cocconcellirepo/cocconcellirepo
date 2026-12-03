# =============================================================================
# SCARLET identities on the shared UMAP_A, CTT | PAT, one figure per timepoint
# Labels from 03_scarlet_labels.R (best call + scarlet_top1 for the refused cells).
# Author: Gaia Cocconcelli
# Output (results/celltypist/scarlet/): T<t>_UMAP_A_SCARLET_best_top1.png
# =============================================================================

suppressMessages({library(SingleCellExperiment); library(ggplot2)})

source("config.R")
sc_path <- file.path(ct_path, "scarlet")

# CellTypist colours (../celltypist/scripts/03_celltypist_plots.R)
pal <- c("stem cells" = "#1f77b4", "neuroectodermal-like cells" = "#2ca02c",
         "NSC" = "#d62728", "radial glia" = "#0000CD",
         "midbrain/hindbrain" = "#E68FAC", "G2M/S NPCs" = "#654522",
         "mesenchymal-like cells" = "#8DB600",
         "ventral progenitors and neurons" = "#4B0082")

for (tp in 0:4) {
  sce <- readRDS(file.path(joint_path, paste0("joint_T", tp), paste0("T", tp, "_joint.rds")))
  lab <- read.csv(file.path(sc_path, paste0("T", tp, "_SCARLET_best_top1_labels.csv")))
  i <- match(colnames(sce), lab$cell)
  stopifnot(!anyNA(i), nrow(lab) == ncol(sce), all(lab$label %in% names(pal)))
  lab <- lab[i, ]
  df <- data.frame(u1 = reducedDim(sce, "UMAP_A")[, 1], u2 = reducedDim(sce, "UMAP_A")[, 2],
                   sample = sce$sample,
                   call = factor(lab$label, levels = names(pal)[names(pal) %in% lab$label]))
  set.seed(101010)
  df <- df[sample(nrow(df)), ] # random plotting order
  p <- ggplot(df, aes(u1, u2, colour = call)) +
    geom_point(size = 0.25, alpha = 0.8) + facet_wrap(~ sample) +
    scale_colour_manual(values = pal, name = NULL) +
    guides(colour = guide_legend(ncol = 1, override.aes = list(size = 1.5, alpha = 1))) +
    labs(x = "UMAP_A 1", y = "UMAP_A 2", title = paste0("T", tp, " - SCARLET identities")) +
    theme_classic(base_size = 10) +
    theme(legend.text = element_text(size = 7), legend.key.size = unit(0.35, "cm"))
  ggsave(file.path(sc_path, paste0("T", tp, "_UMAP_A_SCARLET_best_top1.png")), p,
         width = 9, height = 6, dpi = 200, bg = "white")
  cat("T", tp, " done\n", sep = "")
}
