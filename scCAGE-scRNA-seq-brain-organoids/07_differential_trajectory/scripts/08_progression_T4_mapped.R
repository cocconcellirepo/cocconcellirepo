# =============================================================================
# T4: progressionTest and fateSelectionTest on the branches shared by the two
# separate fits (manual partial mapping)
# Author: Gaia Cocconcelli
# At T4 the topologyTest rejects one common trajectory (statistic 0.369,
# p < 2.2e-16, T4_topologyTest.csv), and it still rejects it on the
# shared groups only, without radial glia and ventral progenitors and neurons
# (0.253, p < 2.2e-16, 10_topologyTest_T4_shared_groups.R). So each genotype keeps its
# own fit:
#   CTT: L1 NSC > midbrain/hindbrain > ventral progenitors and neurons,
#        L2 NSC > G2M/S NPCs, L3 NSC > radial glia, L4 NSC > mesenchymal-like cells,
#        L5 NSC > neuroectodermal-like cells
#   PAT: L1 NSC > midbrain/hindbrain, L2 NSC > G2M/S NPCs,
#        L3 NSC > neuroectodermal-like cells, L4 NSC > mesenchymal-like cells
# The two trajectories only have a partial mapping. Following the condiments
# paper (Roux de Bezieux et al. 2024, Methods, Definition 2 and the sections on
# progression and fate selection), both tests are restricted to the mappable part
# of the trajectories, i.e. the subgraph present in both: the groups NSC,
# midbrain/hindbrain, G2M/S NPCs, mesenchymal-like cells and
# neuroectodermal-like cells, and the four branches between them.
# Not mappable, so left out:
#   - the CTT branch NSC > radial glia, and the radial glia cells;
#   - the end of the CTT branch beyond midbrain/hindbrain, i.e. the cells of
#     ventral progenitors and neurons. The branch is kept up to midbrain/hindbrain,
#     where it matches the PAT branch. Removing the cells of a group present in one
#     condition only is what the paper does in the fibrosis case study.
# merge_sds cannot be used here, because it needs the same number of lineages in
# every fit (5 in CTT, 4 in PAT). What it does is rbind the per-cell pseudotime
# and weights of the two fits, column by column; the same is done here by hand,
# after putting the mapped columns in the same order (checked on T1: identical to
# the merge_sds output). In condiments 1.20.0 the scale argument of merge_sds only
# changes the curves stored in the object, not the per-cell pseudotime that the
# tests read, so, as at T1 and T2, the pseudotime of each branch is rescaled by
# hand to 0-1 within each genotype: 0 is the root (NSC), 1 the furthest cell of
# that genotype on the shared part of the branch. For the CTT branch to
# midbrain/hindbrain this is the end of the part shared with PAT, because the
# ventral progenitors and neurons are removed before rescaling. The test then
# compares where the cells sit between the start and the end of their branch,
# not how long the branch is (the curves of two separate fits have different
# lengths).
# The two genotypes are fitted separately, so both tests are read as a
# description of the shared branches, not as a test on one common trajectory.
# fateSelectionTest normalises the weights of each cell to sum 1, so cells left
# with no weight on the four mapped branches are removed (their count is printed).
# Nothing is refitted.
# Run from the project folder:
#   Rscript 07_differential_trajectory/scripts/08_progression_T4_mapped.R
# Output, in results/condiments/progression/ :
#   T4_mapped_cells.csv               cells kept and removed per genotype
#   T4_mapped_fateSelectionTest.csv   classifier accuracy and p-value
#   T4_mapped_progressionTest.csv     KS per branch and combined, rescaled pseudotime
# =============================================================================

suppressMessages({library(slingshot); library(condiments)})
source("config.R")
fit_dir  <- file.path(cond_path, "joint_T4")       # fits of 01_slingshot_per_genotype.R
out_path <- file.path(cond_path, "progression")
dir.create(out_path, showWarnings = FALSE, recursive = TRUE)
sds <- list(CTT = readRDS(file.path(fit_dir, "T4_slingshot_CTT.rds")),
            PAT = readRDS(file.path(fit_dir, "T4_slingshot_PAT.rds")))

# the mapping, written by hand from slingLineages(): one row per shared branch,
# with the number of that branch in each fit
mapping <- data.frame(
  branch = c("NSC > midbrain/hindbrain", "NSC > G2M/S NPCs",
             "NSC > mesenchymal-like cells", "NSC > neuroectodermal-like cells"),
  end    = c("midbrain/hindbrain", "G2M/S NPCs",
             "mesenchymal-like cells", "neuroectodermal-like cells"),
  CTT = c(1, 2, 4, 5),
  PAT = c(1, 2, 4, 3))
shared_groups <- c("NSC", mapping$end)

# check the table against the fits before using it
for (g in names(sds)) {
  L <- slingLineages(sds[[g]])
  for (k in seq_len(nrow(mapping))) {
    lin <- L[[mapping[[g]][k]]]
    stopifnot(lin[1] == "NSC", mapping$end[k] %in% lin)
  }
}

parts <- lapply(names(sds), function(g) {
  s <- sds[[g]]
  cl <- slingClusterLabels(s)
  group <- colnames(cl)[max.col(cl, ties.method = "first")]
  pst <- slingPseudotime(s)[, mapping[[g]], drop = FALSE]
  w   <- slingCurveWeights(s)[, mapping[[g]], drop = FALSE]
  colnames(pst) <- colnames(w) <- paste0("Lineage", seq_len(nrow(mapping)))
  in_shared  <- group %in% shared_groups
  has_weight <- rowSums(w) > 0
  keep <- in_shared & has_weight
  cat("\n", g, ": cells removed because their group is not shared\n", sep = "")
  print(table(group[!in_shared]))
  counts <- data.frame(genotype = g, cells_in_fit = nrow(pst),
                       group_not_shared = sum(!in_shared),
                       no_weight_on_mapped_branches = sum(in_shared & !has_weight),
                       kept = sum(keep))
  list(pst = pst[keep, , drop = FALSE], w = w[keep, , drop = FALSE], counts = counts)
})
counts <- do.call(rbind, lapply(parts, `[[`, "counts"))
cat("\ncells kept per genotype:\n"); print(counts, row.names = FALSE)
write.csv(counts, file.path(out_path, "T4_mapped_cells.csv"), row.names = FALSE)

pst  <- do.call(rbind, lapply(parts, `[[`, "pst"))
w    <- do.call(rbind, lapply(parts, `[[`, "w"))
cond <- factor(substr(rownames(pst), 1, 3), levels = c("CTT", "PAT"))
stopifnot(!anyNA(cond), all(table(cond) > 0), identical(rownames(pst), rownames(w)))

# rescaling: each branch, each genotype, 0-1 on its own cells
for (g in levels(cond)) for (j in seq_len(ncol(pst))) {
  i <- cond == g
  v <- pst[i, j]
  pst[i, j] <- (v - min(v, na.rm = TRUE)) / diff(range(v, na.rm = TRUE))
}
cat("\nrange of the rescaled pseudotime per genotype (should be 0-1):\n")
print(sapply(split(as.data.frame(pst), cond), function(x) round(range(unlist(x), na.rm = TRUE), 3)))
cat("\ncells with weight > 0 on each mapped branch:\n")
print(sapply(split(as.data.frame(w > 0), cond), colSums))

# fate selection: same call and seed as at T3
set.seed(101010)
ft <- fateSelectionTest(w, conditions = cond, global = TRUE, pairwise = FALSE)
cat("\nfateSelectionTest:\n"); print(ft, row.names = FALSE)
write.csv(ft, file.path(out_path, "T4_mapped_fateSelectionTest.csv"), row.names = FALSE)

# progression: KS on each mapped branch, plus the combined test
set.seed(101010)
pg <- progressionTest(pst, cellWeights = w, conditions = cond, global = TRUE,
                      lineages = TRUE, method = "KS")
idx <- suppressWarnings(as.integer(pg$lineage))
pg$branch <- ifelse(is.na(idx), "all branches (Stouffer z)", mapping$branch[idx])
cat("\nprogressionTest:\n"); print(pg, row.names = FALSE)
write.csv(pg, file.path(out_path, "T4_mapped_progressionTest.csv"), row.names = FALSE)
message("=== T4 mapped branches: done ===")
