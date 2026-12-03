# =============================================================================
# CellTypist labels: are they supported by marker genes and by the probability?
# Author: Gaia Cocconcelli
# Labels from 03_celltypist_plots.R (column "type": T0-T2 model before 1 month
# with stem threshold 0.1, T3-T4 model up to 1 month).
# For every sample and every label: number of cells, median probability of the
# best match, percent of cells just above the threshold (probability < 0.6), and
# percent of cells with at least one count for the pluripotency markers
# (POU5F1, NANOG, LIN28A, DPPA4, TDGF1) and the neuroectoderm markers
# (PAX6, SOX1, OTX2, ZIC2, LHX2).
# Detection depends on sequencing depth, so the columns are compared between
# labels within a sample, never between samples.
# Output: results/celltypist/labels_2models/CellTypist_marker_check_2models.csv
# =============================================================================

suppressMessages(library(SingleCellExperiment))

source("config.R")
lab_path <- file.path(ct_path, "labels_2models")
tag <- "stemthr0.1"

pluri <- c("POU5F1", "NANOG", "LIN28A", "DPPA4", "TDGF1")
neuro <- c("PAX6", "SOX1", "OTX2", "ZIC2", "LHX2")

res <- do.call(rbind, lapply(0:4, function(tp) {
  sce <- readRDS(file.path(joint_path, paste0("joint_T", tp), paste0("T", tp, "_joint.rds")))
  ct <- read.csv(file.path(lab_path, paste0("T", tp, "_CellTypist_labels_2models_", tag, ".csv")))
  stopifnot(nrow(ct) == ncol(sce), all(ct$cell_index == seq_len(ncol(sce))),
            all(ct$sample == as.character(sce$sample)))
  mk <- intersect(c(pluri, neuro), rownames(sce))
  if (length(mk) < 10) message("T", tp, ": markers not found: ",
                               paste(setdiff(c(pluri, neuro), mk), collapse = ", "))
  det <- counts(sce)[mk, , drop = FALSE] > 0
  grp <- split(seq_len(ncol(sce)), paste(ct$sample, ct$type, sep = "|"))
  out <- do.call(rbind, lapply(grp, function(i) {
    data.frame(timepoint = paste0("T", tp), sample = ct$sample[i[1]], label = ct$type[i[1]],
               n_cells = length(i),
               median_prob = round(median(ct$CellTypist_prob[i]), 2),
               pct_prob_below_0.6 = round(100 * mean(ct$CellTypist_prob[i] < 0.6), 1),
               t(round(100 * rowMeans(det[, i, drop = FALSE]))))
  }))
  rm(sce); invisible(gc())
  out
}))
rownames(res) <- NULL
write.csv(res, file.path(lab_path, "CellTypist_marker_check_2models.csv"), row.names = FALSE)

big <- res[res$n_cells >= 20, ] # tiny groups are not readable
print(big[, c("timepoint", "sample", "label", "n_cells", "median_prob", "pct_prob_below_0.6")], row.names = FALSE)
cat("\npercent of cells with at least one count - pluripotency\n")
print(big[, c("timepoint", "sample", "label", "n_cells", intersect(pluri, names(big)))], row.names = FALSE)
cat("\npercent of cells with at least one count - neuroectoderm\n")
print(big[, c("timepoint", "sample", "label", "n_cells", intersect(neuro, names(big)))], row.names = FALSE)
