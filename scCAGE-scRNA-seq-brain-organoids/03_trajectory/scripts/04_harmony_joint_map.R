# =============================================================================
# Harmony on the joint map of one genotype (T0 -> T4): sensitivity analysis
# Author: Gaia Cocconcelli
# The joint map puts the five timepoints of a genotype in one space without any
# correction: the five filtered libraries merged with no integration, then
# NormalizeData -> 2,000 variable genes (vst) -> ScaleData -> PCA (30 PCs), as
# in monocle3_trajectory.R but with all the days in one object. Here the same
# 30 PCs are given to Harmony (Korsunsky et al. 2019), with the sequencing run
# as the covariate, and the UMAP is recomputed from the corrected embedding.
# This is a sensitivity analysis, not a correction we adopt: the run separates
# day 0-8 from day 13-20, so it carries the days and the organoid round with it.
# The point is to see how much of the structure depends on the choice of not
# correcting, with the uncorrected map always shown next to it.
# All Harmony parameters are left at their defaults.
# The UMAP is recomputed with the same function and the same parameters for both
# embeddings, so that the two panels are comparable (the UMAP stored in the cds
# comes from Seurat and is not used here).
# Cell identities: the CellTypist labels of the two retrained models (T0-T2
# from the model trained on the stages before 1 month, T3-T4 from the model
# trained up to 1 month), joined on the cell barcode. The older celltypist
# column inside the cds is not used.
# Nothing is written into the cds.
# Input : results/monocle3/<geno>/<geno>_monocle3_cds.rds (joint map, 30 PCs)
#         results/celltypist/labels_2models/T<t>_CellTypist_labels_2models_stemthr0.1.csv
# Output: results/harmony/<geno>_harmony_coords.csv, <geno>_harmony_run_mixing.csv,
#         <geno>_harmony_vs_uncorrected_day.png, <geno>_harmony_vs_uncorrected_type.png
# Run from the project folder, once with geno <- "CTT" and once with geno <- "PAT".
# =============================================================================

suppressMessages({library(monocle3); library(SingleCellExperiment); library(harmony)
  library(ggplot2)})
stopifnot(requireNamespace("uwot", quietly = TRUE))
cat("harmony version:", as.character(packageVersion("harmony")), "\n")

source("config.R")
geno <- "CTT" # "CTT" or "PAT"
cds_path <- file.path(pt_path, geno)
lab_path <- file.path(ct_path, "labels_2models")
out_path <- harmony_path
dir.create(out_path, showWarnings = FALSE, recursive = TRUE)

day_pal <- c(T0 = "#c7e9b4", T1 = "#7fcdbb", T2 = "#41b6c4", T3 = "#225ea8", T4 = "#0c2c84")
# the same colours as the other CellTypist figures
type_pal <- c("stem cells" = "#1f77b4", "neuroectodermal-like cells" = "#2ca02c",
              "NSC" = "#d62728", "radial glia" = "#0000CD",
              "midbrain/hindbrain" = "#E68FAC", "G2M/S NPCs" = "#654522",
              "mesenchymal-like cells" = "#8DB600",
              "ventral progenitors and neurons" = "#4B0082", "Unassigned" = "grey80")

## ---- Step 1: take the PCA and the metadata, then drop the heavy object ----
# The cds carries the full count matrix (~590 MB on disk). Harmony only needs the
# PCA, so the object is released before the correction to keep the memory low.
cds <- readRDS(file.path(cds_path, paste0(geno, "_monocle3_cds.rds")))
cat("cells:", ncol(cds), "| reducedDims:", paste(reducedDimNames(cds), collapse = ", "), "\n")
stopifnot("PCA" %in% reducedDimNames(cds))
pca <- as.matrix(reducedDim(cds, "PCA"))
meta <- data.frame(cell = colnames(cds), sample = as.character(cds$sample),
                   day = as.character(cds$day), stringsAsFactors = FALSE)
rm(cds); invisible(gc())
cat("PCA matrix:", nrow(pca), "cells x", ncol(pca), "PCs\n")
stopifnot(nrow(pca) == nrow(meta))

## ---- Step 2: current cell identities, joined on the barcode ----
lab <- do.call(rbind, lapply(0:4, function(tp) {
  x <- read.csv(file.path(lab_path, paste0("T", tp, "_CellTypist_labels_2models_stemthr0.1.csv")))
  x[, c("barcode", "type")]
}))
meta$type <- lab$type[match(meta$cell, lab$barcode)]
cat("cells without a label:", sum(is.na(meta$type)), "\n")
stopifnot(!any(is.na(meta$type)), all(meta$type %in% names(type_pal)))

# the two sequencing runs: T0-T2 in the first, T3-T4 in the second
meta$run <- ifelse(meta$day %in% c("T0", "T1", "T2"), "run1", "run2")
print(table(day = meta$day, run = meta$run))

## ---- Step 3: Harmony on the 30 PCs, covariate = run, all defaults ----
set.seed(101010)
harm <- harmony::RunHarmony(data_mat = pca, meta_data = meta, vars_use = "run")
# RunHarmony returns one row per cell; if it does not, the input was transposed
stopifnot(nrow(harm) == nrow(pca), ncol(harm) == ncol(pca))
cat("harmony embedding:", nrow(harm), "x", ncol(harm), "\n")

## ---- Step 4: UMAP from both embeddings, same function and parameters ----
ump <- function(x, seed = 101010) {
  set.seed(seed)
  u <- uwot::umap(x, n_neighbors = 30, min_dist = 0.3, metric = "cosine", n_threads = 4)
  colnames(u) <- c("U1", "U2"); as.data.frame(u)
}
coords <- rbind(data.frame(meta, embedding = "uncorrected", ump(pca)),
                data.frame(meta, embedding = "Harmony (run)", ump(harm)))
coords$embedding <- factor(coords$embedding, levels = c("uncorrected", "Harmony (run)"))
write.csv(coords, file.path(out_path, paste0(geno, "_harmony_coords.csv")), row.names = FALSE)

## ---- Step 5: the two maps side by side ----
set.seed(101010)
coords <- coords[sample(nrow(coords)), ] # random plotting order
two_maps <- function(colour_by, pal, title) {
  ggplot(coords, aes(U1, U2, colour = factor(.data[[colour_by]], levels = names(pal)))) +
    geom_point(size = 0.25, alpha = 0.8) +
    facet_wrap(~ embedding, nrow = 1, scales = "free") +
    scale_colour_manual(values = pal, name = NULL, drop = FALSE) +
    guides(colour = guide_legend(ncol = 1, override.aes = list(size = 1.5, alpha = 1))) +
    labs(x = "UMAP 1", y = "UMAP 2", title = title,
         subtitle = "Harmony on the 30 PCs, covariate = sequencing run, default parameters") +
    theme_classic(base_size = 10) +
    # tiny legend: with nine identities a normal one squeezes the two maps
    theme(legend.text = element_text(size = 5), legend.key.size = unit(0.18, "cm"),
          legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(2, "pt"),
          plot.subtitle = element_text(size = 8))
}
ggsave(file.path(out_path, paste0(geno, "_harmony_vs_uncorrected_day.png")),
       two_maps("day", day_pal, paste0(geno, " - joint map of the five timepoints, by day")),
       width = 9, height = 6, dpi = 200, bg = "white")
ggsave(file.path(out_path, paste0(geno, "_harmony_vs_uncorrected_type.png")),
       two_maps("type", type_pal, paste0(geno, " - joint map of the five timepoints, by cell type")),
       width = 9, height = 6, dpi = 200, bg = "white")

## ---- Step 6: how much the runs are mixed, before and after ----
# For each cell, the fraction of its nearest neighbours that come from the other
# run. uwot returns 30 neighbours with the cell itself in the first column, so
# the fraction is over the other 29. Near 0 the two runs stay apart; with two
# runs of about the same size, full mixing would give about 0.5.
mix <- function(x, run) {
  nn <- uwot::umap(x, n_neighbors = 30, ret_nn = TRUE, n_epochs = 0, n_threads = 4)$nn[[1]]$idx
  rowMeans(matrix(run[nn[, -1]], nrow = nrow(nn)) != run)
}
set.seed(101010)
m <- data.frame(run = meta$run, day = meta$day,
                uncorrected = mix(pca, meta$run), harmony = mix(harm, meta$run))
# round() only accepts numeric columns, so the grouping column is put back by name
mix_table <- function(by) {
  a <- aggregate(m[, c("uncorrected", "harmony")], list(m[[by]]), mean)
  names(a)[1] <- by
  a[-1] <- round(a[-1], 3)
  a
}
cat("\nfraction of neighbours from the other run, mean per run\n")
print(mix_table("run"), row.names = FALSE)
cat("\nsame, per day\n")
print(mix_table("day"), row.names = FALSE)
write.csv(m, file.path(out_path, paste0(geno, "_harmony_run_mixing.csv")), row.names = FALSE)
