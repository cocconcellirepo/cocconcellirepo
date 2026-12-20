# =============================================================================
# SCARLET identities (per-sample transfers, 10 draws) on the shared UMAP_A,
# CTT | PAT, one figure per timepoint and per call (best, unique)
# Author: Gaia Cocconcelli
# Reads labels/T<t>_SCARLET_<call>_labels.csv (04_scarlet_labels.R) and the
# joint objects of step 1. Unassigned cells are grey and drawn first, so the
# assigned cells stay on top.
# Run from the project folder (both calls, or one of them):
#   Rscript 02_celltypeannotation/scarlet/scripts/05_scarlet_umap.R best unique
# Output (results/celltypist/scarlet/): T<t>_UMAP_A_SCARLET_<call>.png
# =============================================================================

suppressMessages({library(SingleCellExperiment); library(ggplot2)})

source("config.R")
sc_path <- file.path(ct_path, "scarlet")
calls <- commandArgs(trailingOnly = TRUE)
if (!length(calls)) calls <- c("best", "unique")
stopifnot(all(calls %in% c("best", "unique")))
pal <- c("stem cells" = "#1f77b4", "neuroectodermal-like cells" = "#2ca02c",
         "NSC" = "#d62728", "radial glia" = "#0000CD",
         "midbrain/hindbrain" = "#E68FAC", "G2M/S NPCs" = "#654522",
         "mesenchymal-like cells" = "#8DB600",
         "ventral progenitors and neurons" = "#4B0082",
         "unassigned" = "#BDBDBD")
title_end <- c(best = "", unique = ", unique call")

for (tp in 0:4) {
  sce <- readRDS(file.path(joint_path, paste0("joint_T", tp), paste0("T", tp, "_joint.rds")))
  for (cl in calls) {
    lab <- read.csv(file.path(sc_path, "labels", paste0("T", tp, "_SCARLET_", cl, "_labels.csv")))
    stopifnot(nrow(lab) == ncol(sce), all(lab$cell == colnames(sce)))
    df <- data.frame(u1 = reducedDim(sce, "UMAP_A")[, 1], u2 = reducedDim(sce, "UMAP_A")[, 2],
                     sample = sce$sample,
                     call = factor(lab$label, levels = names(pal)[names(pal) %in% lab$label]))
    set.seed(101010)
    df <- df[sample(nrow(df)), ] # random plotting order
    df <- df[order(df$call != "unassigned"), ] # unassigned first, below the others
    p <- ggplot(df, aes(u1, u2, colour = call)) +
      geom_point(size = 0.25, alpha = 0.8) + facet_wrap(~ sample) +
      scale_colour_manual(values = pal, name = NULL) +
      guides(colour = guide_legend(ncol = 1, override.aes = list(size = 1.5, alpha = 1))) +
      labs(x = "UMAP_A 1", y = "UMAP_A 2",
           title = paste0("T", tp, " - SCARLET identities", title_end[cl])) +
      theme_classic(base_size = 10) +
      theme(legend.text = element_text(size = 7), legend.key.size = unit(0.35, "cm"))
    ggsave(file.path(sc_path, paste0("T", tp, "_UMAP_A_SCARLET_", cl, ".png")), p,
           width = 9, height = 6, dpi = 200, bg = "white")
    cat("T", tp, " ", cl, " done\n", sep = "")
  }
}
