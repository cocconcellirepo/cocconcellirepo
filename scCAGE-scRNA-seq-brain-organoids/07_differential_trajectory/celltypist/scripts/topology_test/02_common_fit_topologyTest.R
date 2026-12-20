# =============================================================================
# One slingshot fit for both genotypes, and the condiments topologyTest
# Author: Gaia Cocconcelli
# The kind of comparison between CTT and PAT is decided by the topologyTest,
# timepoint by timepoint (Roux de Bezieux et al. 2024). The result is reported in
# the README of step 7; the comparison of the genotypes is then done on the
# common fits of ../02_common_fit.R, as a description from T1 on.
# The test needs a common fit to permute the genotype labels on, and this script
# builds it: same identities and 20-cell rule as ../01_slingshot_per_genotype.R,
# except that the 20 cells are counted over the whole timepoint, because the fit
# is shared by the two genotypes. Root: stem cells at T0-T2 and NSC at T3-T4, the
# rule in use when the test was run (the fits of ../02_common_fit.R start from
# neuroectodermal-like cells at T3-T4).
# topologyTest is called with every argument at its default (two conditions:
# method KS_mean, threshold 0.01, 100 permutations), seed 101010. The reported
# statistic is already net of the 0.01 threshold.
# The test refits slingshot once per permutation, so the larger timepoints take
# hours: better to launch a few timepoints at a time.
# Run from the project folder, one timepoint per argument:
#   Rscript 07_differential_trajectory/celltypist/scripts/topology_test/02_common_fit_topologyTest.R 0 1 2
# Output, in results/condiments/joint_T<t>/ :
#   T<t>_slingshot_common.rds      the common fit, both genotypes
#   T<t>_topologyTest.csv          method, thresh, statistic, p.value, cells, lineages
# =============================================================================

suppressMessages({library(SingleCellExperiment); library(slingshot); library(condiments)})
cat("condiments", as.character(packageVersion("condiments")), "\n")

source("config.R")
min_cells <- 20

args <- commandArgs(trailingOnly = TRUE)
tps <- as.integer(args)
if (length(tps) == 0) tps <- 0:4

for (tp in tps) {
  tp_out <- file.path(cond_path, paste0("joint_T", tp))
  dir.create(tp_out, showWarnings = FALSE, recursive = TRUE)

  sce <- readRDS(file.path(joint_path, paste0("joint_T", tp), paste0("T", tp, "_joint.rds")))
  ct <- read.csv(file.path(ct2_path, paste0("T", tp, "_CellTypist_labels_2models_stemthr0.1.csv")))
  stopifnot(nrow(ct) == ncol(sce), all(ct$cell_index == seq_len(ncol(sce))),
            all(ct$barcode == colnames(sce)))
  sce$celltypist <- ct$type
  geno_all <- substr(as.character(sce$sample), 1, 3)
  stopifnot(all(geno_all %in% c("CTT", "PAT")))

  root <- if (tp <= 2) "stem cells" else "NSC"
  n_type <- table(sce$celltypist)
  keep <- setdiff(names(n_type)[n_type >= min_cells], "Unassigned")
  if (!root %in% keep) stop("T", tp, ": the root '", root, "' is below ", min_cells, " cells")
  cat("\n################ T", tp, " (root: ", root, ") ################\n", sep = "")
  print(n_type[keep])
  cat("left out:", paste(setdiff(names(n_type), keep), collapse = ", "), "\n")

  sub <- sce[, sce$celltypist %in% keep]
  geno <- substr(as.character(sub$sample), 1, 3)
  print(table(genotype = geno, identity = sub$celltypist))

  set.seed(101010)
  sub <- slingshot(sub, clusterLabels = sub$celltypist, reducedDim = "PCA", start.clus = root)
  sds <- SlingshotDataSet(sub)
  cat("\nlineages of the common fit:\n"); print(slingLineages(sds))
  saveRDS(sds, file.path(tp_out, paste0("T", tp, "_slingshot_common.rds")))
  message("=== T", tp, ": common fit saved ===")

  # one trajectory for both genotypes, or one per genotype?
  cat("\nrunning topologyTest on", ncol(sub), "cells...\n")
  set.seed(101010)
  tt <- topologyTest(sds = sds, conditions = geno)
  print(tt)
  tt$timepoint <- paste0("T", tp)
  tt$n_cells <- ncol(sub)
  tt$n_lineages <- ncol(slingPseudotime(sds))
  write.csv(tt, file.path(tp_out, paste0("T", tp, "_topologyTest.csv")), row.names = FALSE)
  message("=== T", tp, ": topologyTest saved (p = ", signif(tt$p.value[1], 3), ") ===")
  rm(sce, sub, sds); invisible(gc())
}
