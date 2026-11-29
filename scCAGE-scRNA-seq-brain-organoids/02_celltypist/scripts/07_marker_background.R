# =============================================================================
# Neuroectodermal-like cells at T0-T2: where do their markers sit among all genes?
# Author: Gaia Cocconcelli
# The marker check (04) gives the percent of cells with at least one count, but
# not how a gene compares with the rest of the transcriptome. Here, for each of
# T0, T1 and T2:
# - scran::scoreMarkers between the CellTypist labels (column "type"),
#   blocked on the genotype, Unassigned cells left out. With block, the AUC is a
#   weighted average of the AUCs computed within CTT and within PAT, and the
#   mean and detected proportion of each label are estimated by
#   correctGroupSummary (scran documentation), so they are not the plain
#   per-sample percentages of the marker check.
# - AUC of neuroectodermal-like (NE-like) cells against stem cells and against
#   NSC, for the pluripotency and neuroectoderm markers. AUC = probability that
#   a random NE-like cell has a higher value than a random cell of the other
#   label; 0.5 = no difference, < 0.5 = lower in NE-like cells.
# - percentile of the mean log-expression of each marker in NE-like cells,
#   among all genes detected at that timepoint
# - distribution of the AUC over all genes, and the genes most up and most down
#   in NE-like cells against each label
# Values: logcounts of the joint object (multiBatchNorm, not cc-regressed).
# Output: results/celltypist/labels_2models/
#         T<t>_NElike_marker_background.csv, T<t>_NElike_top_genes.csv
# =============================================================================

suppressMessages({library(SingleCellExperiment); library(scran)})

source("config.R")
lab_path <- file.path(ct_path, "labels_2models")
tag <- "stemthr0.1"
ne <- "neuroectodermal-like cells"

mk <- c("POU5F1", "NANOG", "LIN28A", "DPPA4", "TDGF1", "SOX2",
        "PAX6", "SOX1", "LHX2", "OTX2", "ZIC2")
n_top <- 12

for (tp in 0:2) {
  sce <- readRDS(file.path(joint_path, paste0("joint_T", tp), paste0("T", tp, "_joint.rds")))
  ct <- read.csv(file.path(lab_path, paste0("T", tp, "_CellTypist_labels_2models_", tag, ".csv")))
  stopifnot(nrow(ct) == ncol(sce), all(ct$barcode == colnames(sce)))

  keep <- ct$type != "Unassigned"
  sce <- sce[, keep]
  type <- ct$type[keep]
  geno <- substr(as.character(sce$sample), 1, 3)
  # genes never detected at this timepoint are left out, so that the
  # percentiles are computed among expressed genes only
  sce <- sce[rowSums(counts(sce) > 0) > 0, ]
  mk_tp <- intersect(mk, rownames(sce))
  cat(sprintf("\n======== T%d: %d cells, %d detected genes ========\n", tp, ncol(sce), nrow(sce)))
  print(table(type, geno))

  sm <- scoreMarkers(sce, groups = type, block = geno, full.stats = TRUE)
  s_ne <- sm[[ne]]
  fa <- s_ne$full.AUC

  # where each marker sits among all detected genes, in NE-like cells
  avg <- s_ne$self.average
  pct <- 100 * rank(avg) / length(avg)
  names(pct) <- rownames(s_ne)

  tab <- data.frame(timepoint = paste0("T", tp), gene = mk_tp,
    mean_NE = round(s_ne[mk_tp, "self.average"], 2),
    mean_stem = round(sm[["stem cells"]][mk_tp, "self.average"], 2),
    mean_NSC = round(sm[["NSC"]][mk_tp, "self.average"], 2),
    det_NE = round(s_ne[mk_tp, "self.detected"], 2),
    det_stem = round(sm[["stem cells"]][mk_tp, "self.detected"], 2),
    det_NSC = round(sm[["NSC"]][mk_tp, "self.detected"], 2),
    AUC_NE_vs_stem = round(fa[mk_tp, "stem cells"], 3),
    AUC_NE_vs_NSC = round(fa[mk_tp, "NSC"], 3),
    pct_rank_mean_NE = round(pct[mk_tp], 1))
  print(tab, row.names = FALSE)
  write.csv(tab, file.path(lab_path, paste0("T", tp, "_NElike_marker_background.csv")), row.names = FALSE)

  # background for the AUC: its distribution over all genes, and the top genes
  top <- list()
  for (cmp in c("stem cells", "NSC")) {
    a <- fa[, cmp]
    q <- quantile(a, c(0.01, 0.05, 0.5, 0.95, 0.99), na.rm = TRUE)
    cat(sprintf("\nAUC NE-like vs %s over all genes: 1%% %.3f | 5%% %.3f | 50%% %.3f | 95%% %.3f | 99%% %.3f\n",
                cmp, q[1], q[2], q[3], q[4], q[5]))
    up <- order(a, decreasing = TRUE)[seq_len(n_top)]
    dn <- order(a)[seq_len(n_top)]
    cat("  up in NE-like:  ", paste(sprintf("%s %.2f", rownames(fa)[up], a[up]), collapse = ", "), "\n")
    cat("  down in NE-like:", paste(sprintf("%s %.2f", rownames(fa)[dn], a[dn]), collapse = ", "), "\n")
    top[[cmp]] <- data.frame(timepoint = paste0("T", tp), versus = cmp,
                             direction = rep(c("up", "down"), each = n_top),
                             rank = rep(seq_len(n_top), 2),
                             gene = rownames(fa)[c(up, dn)], AUC = round(a[c(up, dn)], 3))
  }
  write.csv(do.call(rbind, top), file.path(lab_path, paste0("T", tp, "_NElike_top_genes.csv")),
            row.names = FALSE)
  rm(sce, sm); invisible(gc())
}
