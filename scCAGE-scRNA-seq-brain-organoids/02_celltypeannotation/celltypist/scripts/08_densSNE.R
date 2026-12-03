# =============================================================================
# dens-SNE of the shared embedding (CTT | PAT), coloured by the CellTypist labels
# of the two retrained models, T0-T4
# Author: Gaia Cocconcelli
# dens-SNE (Narayan et al. 2021, Nat Biotechnol): t-SNE with an extra
# term that keeps the average distance of each cell to its nearest neighbours, so
# the size of an island reflects how heterogeneous its cells are (in a plain t-SNE,
# 05_tsne.R, every island tends to look equally compact).
# densvis::densne on the joint PCA (50 PCs), dens_frac = 0.4, dens_lambda = 0.2, other arguments at the
# densne defaults (perplexity = 50, theta = 0.5, max_iter = 1000), as in
# OSCA.advanced, "Dimensionality reduction, redux".
# Labels: T<t>_CellTypist_labels_2models_stemthr0.1.csv of 03_celltypist_plots.R
# (column type). The joint .rds files are only read.
# Run from the project folder:
#   Rscript 02_celltypeannotation/celltypist/scripts/08_densSNE.R
# Output (results/tSNE/densSNE_2models/): T<t>_shared_densSNE_CellTypist_2models_stemthr0.1.png
#                       T<t>_densSNE_2models.rds (coordinates and label per cell)
# =============================================================================

suppressMessages({library(densvis); library(SingleCellExperiment); library(ggplot2)})
source("config.R")
out_path <- file.path(tsne_path, "densSNE_2models")
dir.create(out_path, showWarnings = FALSE, recursive = TRUE)

# same colours as CellTypist_plots_2models.R
pal <- c("stem cells" = "#1f77b4", "neuroectodermal-like cells" = "#2ca02c",
         "NSC" = "#d62728", "radial glia" = "#0000CD",
         "midbrain/hindbrain" = "#E68FAC", "G2M/S NPCs" = "#654522",
         "mesenchymal-like cells" = "#8DB600",
         "ventral progenitors and neurons" = "#4B0082", "Unassigned" = "grey80")

for (tp in 0:4) {
  sce <- readRDS(file.path(joint_path, paste0("joint_T", tp), paste0("T", tp, "_joint.rds")))
  ct <- read.csv(file.path(ct2_path, paste0("T", tp, "_CellTypist_labels_2models_stemthr0.1.csv")))
  # one row per cell, in the order of the joint object
  stopifnot(nrow(ct) == ncol(sce), all(ct$barcode == colnames(sce)), all(ct$type %in% names(pal)))
  lab <- factor(ct$type, levels = names(pal)[names(pal) %in% ct$type])
  print(table(lab, sample = sce$sample))

  set.seed(101010)
  dens <- densne(reducedDim(sce, "PCA"), dens_frac = 0.4, dens_lambda = 0.2)
  saveRDS(data.frame(cell = colnames(sce), sample = sce$sample, type = ct$type,
                     dens1 = dens[, 1], dens2 = dens[, 2]),
          file.path(out_path, paste0("T", tp, "_densSNE_2models.rds")))

  df <- data.frame(d1 = dens[, 1], d2 = dens[, 2], sample = sce$sample, type = lab)
  set.seed(101010)
  df <- df[sample(nrow(df)), ] # random plotting order, so no group is always on top
  p <- ggplot(df, aes(d1, d2, colour = type)) +
    geom_point(size = 0.25, alpha = 0.8) + facet_wrap(~ sample) +
    scale_colour_manual(values = pal, name = NULL) +
    guides(colour = guide_legend(ncol = 1, override.aes = list(size = 1.5, alpha = 1))) +
    labs(x = "dens-SNE 1", y = "dens-SNE 2", title = paste0("T", tp, " - shared dens-SNE, CellTypist")) +
    theme_classic(base_size = 10) +
    theme(legend.text = element_text(size = 7), legend.key.size = unit(0.35, "cm"))
  ggsave(file.path(out_path, paste0("T", tp, "_shared_densSNE_CellTypist_2models_stemthr0.1.png")),
         p, width = 9, height = 6, dpi = 200, bg = "white")
  message("=== T", tp, ": dens-SNE saved ===")
  rm(sce); invisible(gc())
}
