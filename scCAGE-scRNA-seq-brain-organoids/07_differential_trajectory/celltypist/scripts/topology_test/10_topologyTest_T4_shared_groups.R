# =============================================================================
# T4: topologyTest on the part of the trajectory that both genotypes have
# Author: Gaia Cocconcelli
# On all the T4 cells the topologyTest rejects one common trajectory (0.369,
# p < 2.2e-16). Two groups are present almost only in CTT: radial glia (840 CTT,
# 13 PAT) and ventral progenitors and neurons (243 CTT, 11 PAT). In the fibrosis
# case study of condiments (Roux de Bezieux et al. 2024, p. 8) the same situation
# (SCGB3A2+ cells, 3% from the control) is handled by removing those cells and
# running the topologyTest again on the shared lineage: there it is not rejected,
# so the authors fit a common trajectory to the full dataset.
# Here the two groups are removed and everything else is as in
# 02_common_fit_topologyTest.R (same labels, groups with at least 20 cells, root NSC,
# PCA, same seed). The new fit is saved under a new name; nothing is overwritten.
# It takes about a day, like the first T4 run. Run from the project folder:
#   Rscript 07_differential_trajectory/celltypist/scripts/topology_test/10_topologyTest_T4_shared_groups.R
# Output, in results/condiments/joint_T4/ :
#   T4_slingshot_joint_shared.rds    common fit without the two groups
#   T4_topologyTest_shared.csv       topologyTest on that fit
# =============================================================================

suppressMessages({library(SingleCellExperiment); library(slingshot); library(condiments)})
source("config.R")
tp_out  <- file.path(cond_path, "joint_T4")
min_cells <- 20
only_ctt  <- c("radial glia", "ventral progenitors and neurons")
root <- "NSC"

sce <- readRDS(file.path(joint_path, "joint_T4", "T4_joint.rds"))
ct <- read.csv(file.path(ct2_path, "T4_CellTypist_labels_2models_stemthr0.1.csv"))
stopifnot(nrow(ct) == ncol(sce), all(ct$cell_index == seq_len(ncol(sce))),
          all(ct$barcode == colnames(sce)))
sce$celltypist <- ct$type

n_type <- table(sce$celltypist)
keep <- setdiff(names(n_type)[n_type >= min_cells], c("Unassigned", only_ctt))
stopifnot(root %in% keep, !any(file.exists(file.path(tp_out, c("T4_slingshot_joint_shared.rds",
                                                               "T4_topologyTest_shared.csv")))))
cat("groups kept:\n"); print(n_type[keep])
cat("left out:", paste(setdiff(names(n_type), keep), collapse = ", "), "\n")

sub <- sce[, sce$celltypist %in% keep]
geno <- substr(as.character(sub$sample), 1, 3)
stopifnot(all(geno %in% c("CTT", "PAT")))
print(table(genotype = geno, identity = sub$celltypist))

set.seed(101010)
sub <- slingshot(sub, clusterLabels = sub$celltypist, reducedDim = "PCA", start.clus = root)
sds <- SlingshotDataSet(sub)
cat("\nlineages of the common fit without the CTT-only groups:\n"); print(slingLineages(sds))
saveRDS(sds, file.path(tp_out, "T4_slingshot_joint_shared.rds"))
message("=== T4 shared part: fit saved ===")

cat("\nrunning topologyTest on", ncol(sub), "cells...\n")
set.seed(101010)
tt <- topologyTest(sds = sds, conditions = geno)
print(tt)
tt$timepoint <- "T4"; tt$cells <- ncol(sub); tt$lineages <- ncol(slingPseudotime(sds))
tt$left_out <- paste(only_ctt, collapse = "; ")
write.csv(tt, file.path(tp_out, "T4_topologyTest_shared.csv"), row.names = FALSE)
message("=== T4 shared part: topologyTest saved (p = ", signif(tt$p.value[1], 3), ") ===")
