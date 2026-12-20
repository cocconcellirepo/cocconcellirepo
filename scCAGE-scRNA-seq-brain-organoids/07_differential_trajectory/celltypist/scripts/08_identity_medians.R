# =============================================================================
# Median pseudotime of each identity, per genotype, on the common fit, T0-T4
# Author: Gaia Cocconcelli
# Same pseudotime as the cumulative curves of 07_common_fit_progression.R: every
# cell enters once per lineage with its slingPseudotime and its normalised weight.
# Weighted median = first value where the weighted cumulative fraction reaches
# 0.5; with one lineage the usual median(). Pseudotime divided by the longest
# lineage (0-1), so values are compared between genotypes within a day, not
# between days. Identities with fewer than 20 cells in a genotype get NA.
# Run: Rscript 07_differential_trajectory/celltypist/scripts/08_identity_medians.R
# Output: results/condiments/progression/celltypist_common_fit/common_fit_identity_medians_T01234.csv
# =============================================================================

suppressMessages({library(slingshot)})
source("config.R")
pt_path <- cond_path
min_n <- 20

wmed <- function(x, w) {
  if (all(w == 1)) return(median(x))
  o <- order(x); x[o][which(cumsum(w[o]) / sum(w) >= 0.5)[1]]
}

read_labels <- function(lb, tp) {
  lab <- read.csv(file.path(ct2_path, paste0("T", tp, "_CellTypist_labels_2models_stemthr0.1.csv")))
  setNames(lab$type, lab$barcode)
}

for (lb in "celltypist") {
  rows <- list()
  for (tp in 0:4) {
    sds <- readRDS(file.path(pt_path, paste0("joint_T", tp), lb, paste0("T", tp, "_slingshot_joint_", lb, "_rootstem.rds")))
    P <- slingPseudotime(sds, na = FALSE); W <- slingCurveWeights(sds, as.probs = TRUE)
    len <- max(slingPseudotime(sds), na.rm = TRUE)
    cells <- rownames(P); geno <- substr(cells, 1, 3)
    id <- read_labels(lb, tp)[cells]; stopifnot(!any(is.na(id)))
    L <- ncol(P)
    d <- data.frame(x = as.vector(P) / len, w = as.vector(W), id = rep(id, L), genotype = rep(geno, L))
    d <- d[d$w > 0, ]
    if (L == 1) d$w <- 1
    for (i in sort(unique(id))) for (g in c("CTT", "PAT")) {
      s <- d[d$id == i & d$genotype == g, ]
      n <- sum(id == i & geno == g)
      rows[[length(rows) + 1]] <- data.frame(day = paste0("T", tp), identity = i, genotype = g, cells = n,
        median_pseudotime = if (n >= min_n) round(wmed(s$x, s$w), 3) else NA,
        previous_slingAvgPseudotime = if (n >= min_n)
          round(median(slingAvgPseudotime(sds)[cells][id == i & geno == g] / len), 3) else NA)
    }
  }
  tab <- do.call(rbind, rows)
  f <- file.path(pt_path, "progression", paste0(lb, "_common_fit"), "common_fit_identity_medians_T01234.csv")
  write.csv(tab, f, row.names = FALSE)
  cat("\n==== ", lb, "\n", sep = ""); print(tab, row.names = FALSE)
}
