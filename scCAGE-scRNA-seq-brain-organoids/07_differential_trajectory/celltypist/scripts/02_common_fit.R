# =============================================================================
# Common slingshot fit of CTT and PAT on the CellTypist identities, T0-T4
# Author: Gaia Cocconcelli
# Labels: CellTypist, the two retrained models with the stem-cell threshold 0.1
# (02_celltypeannotation/celltypist, T<t>_CellTypist_labels_2models_stemthr0.1.csv,
# column type); cells below the threshold are "Unassigned".
# One fit for both genotypes puts the two conditions on the same scale of
# pseudotime, which is what makes their positions comparable. It is a choice,
# not the result of a test: with the CellTypist labels the topologyTest rejects
# one common topology from T1 on, so from T1 the common fit is read as a description.
# Same rules as 01_slingshot_per_genotype.R, on all the cells of the day:
# Unassigned cells and identities with fewer than 20 cells left out, root = earliest
# of stem cells > neuroectodermal-like cells > NSC with at least 20 cells, 50 PCs,
# seed 101010.
# Run: Rscript 07_differential_trajectory/celltypist/scripts/02_common_fit.R 0 1 2 3 4
# Output, in results/condiments/joint_T<t>/celltypist/:
#   T<t>_slingshot_joint_celltypist_rootstem.rds   the common fit
#   T<t>_lineages_celltypist_rootstem.csv          lineages, end identity, cells per genotype
# =============================================================================

suppressMessages({library(SingleCellExperiment); library(slingshot)})
cat("slingshot", as.character(packageVersion("slingshot")), "\n")

source("config.R")
sc_path <- ct2_path
out_path <- cond_path
min_cells <- 20
# Root. The differentiation goes stem cells > neuroectodermal-like cells > NSC, so
# the root is the earliest identity still present at the timepoint (at least 20
# cells, Unassigned excluded).
root_order <- c("stem cells", "neuroectodermal-like cells", "NSC")

args <- commandArgs(trailingOnly = TRUE)
tps <- as.integer(args)
if (length(tps) == 0) tps <- 3:4

for (tp in tps) {
  tp_out <- file.path(out_path, paste0("joint_T", tp), "celltypist")
  dir.create(tp_out, showWarnings = FALSE, recursive = TRUE)
  f_rds <- file.path(tp_out, paste0("T", tp, "_slingshot_joint_celltypist_rootstem.rds"))
  if (file.exists(f_rds)) stop("T", tp, ": ", f_rds, " already exists, not overwritten")

  sce <- readRDS(file.path(joint_path, paste0("joint_T", tp), paste0("T", tp, "_joint.rds")))
  lab <- read.csv(file.path(sc_path, paste0("T", tp, "_CellTypist_labels_2models_stemthr0.1.csv"))); lab <- lab[match(colnames(sce), lab$barcode), ]; lab$cell <- lab$barcode; lab$label <- lab$type
  stopifnot(nrow(lab) == ncol(sce), all(lab$cell == colnames(sce)))
  sce$celltypist <- lab$label
  geno_all <- substr(as.character(sce$sample), 1, 3)
  stopifnot(all(geno_all %in% c("CTT", "PAT")))

  n_type <- table(sce$celltypist[sce$celltypist != "Unassigned"])
  keep <- names(n_type)[n_type >= min_cells]
  root <- root_order[root_order %in% keep][1]
  if (is.na(root)) stop("T", tp, ": none of the root identities reaches ", min_cells, " cells")
  cat("\n################ T", tp, " (root: ", root, ") ################\n", sep = "")
  print(n_type[keep])
  cat("left out (< ", min_cells, " cells):", paste(setdiff(names(n_type), keep), collapse = ", "), "\n")

  sub <- sce[, sce$celltypist %in% keep]
  geno <- substr(as.character(sub$sample), 1, 3)
  print(table(genotype = geno, identity = sub$celltypist))

  set.seed(101010)
  sub <- slingshot(sub, clusterLabels = sub$celltypist, reducedDim = "PCA", start.clus = root)
  sds <- SlingshotDataSet(sub)
  cat("\nlineages of the common fit:\n"); print(slingLineages(sds))
  saveRDS(sds, f_rds)

  br <- vapply(slingLineages(sds), paste, character(1), collapse = " > ")
  cl <- slingClusterLabels(sds)
  end <- vapply(slingLineages(sds), function(x) tail(x, 1), character(1))
  info <- data.frame(day = paste0("T", tp), lineage = seq_along(br), branch = unname(br),
                     end_identity = unname(end),
                     cells_CTT = sum(geno == "CTT"), cells_PAT = sum(geno == "PAT"))
  write.csv(info, file.path(tp_out, paste0("T", tp, "_lineages_celltypist_rootstem.csv")), row.names = FALSE)
  cat("written", f_rds, "\n")
}
