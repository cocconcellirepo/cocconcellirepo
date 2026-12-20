# =============================================================================
# Trunk check of the common fit at T3 and T4
# Author: Gaia Cocconcelli
# For the cells on more than one lineage (before the split, or between
# branches): 1) their pseudotime (lineage with the largest weight, 0-1), which
# should be early, before the cells on one branch only; 2) the largest distance
# between the projections of the cell on the lineages it is assigned to, in PC
# units: on the trunk the curves overlap, so the projections are at the same
# point. Descriptive, no threshold; for scale, the length of the curves is given.
# Run: Rscript 07_differential_trajectory/celltypist/scripts/09_trunk_check_T3_T4.R
# Output: results/condiments/progression/celltypist_common_fit/trunk_check_T34.csv
# =============================================================================

suppressMessages({library(slingshot)})
source("config.R")
pt_path <- cond_path
q <- function(x) { x <- x[!is.na(x)]; if (length(x)) round(quantile(x, c(0.05, 0.25, 0.5, 0.75, 0.95)), 3) else rep(NA, 5) }

for (lb in "celltypist") {
  rows <- list()
  for (tp in 3:4) {
    sds <- readRDS(file.path(pt_path, paste0("joint_T", tp), lb, paste0("T", tp, "_slingshot_joint_", lb, "_rootstem.rds")))
    P <- slingPseudotime(sds, na = FALSE); W <- slingCurveWeights(sds, as.probs = TRUE)
    len <- max(slingPseudotime(sds), na.rm = TRUE); L <- ncol(P)
    cells <- rownames(P); geno <- substr(cells, 1, 3)
    pt <- P[cbind(seq_len(nrow(P)), max.col(W, ties.method = "first"))] / len
    ends <- vapply(slingLineages(sds), function(x) tail(x, 1), character(1))
    bid <- as.character(slingBranchID(sds))
    on <- strsplit(bid, ",")
    grp <- ifelse(lengths(on) == L, "before the split",
           ifelse(lengths(on) > 1, "between branches", paste0("only: ", ends[suppressWarnings(as.integer(bid))])))
    # curve$s holds 150 points of the curve (approx_points), not one row per cell:
    # the projection of a cell is the point of the curve at its arc length lambda,
    # found by linear interpolation between those points.
    S <- lapply(slingCurves(sds), function(cv) {
      s <- cv$s[cv$ord, ]; a <- c(0, cumsum(sqrt(rowSums(diff(s)^2))))
      lam <- cv$lambda[cells]; stopifnot(!any(is.na(lam)))
      cat("  curve length from the points ", round(max(a), 1), ", largest lambda ", round(max(lam), 1), "\n", sep = "")
      vapply(seq_len(ncol(s)), function(j) approx(a, s[, j], xout = lam, rule = 2)$y, numeric(length(cells)))
    })
    spread <- vapply(seq_along(cells), function(c) {
      l <- as.integer(on[[c]]); if (length(l) < 2) return(NA_real_)
      max(dist(t(vapply(l, function(k) S[[k]][c, ], numeric(ncol(S[[1]]))))))
    }, 0)
    for (g in c("CTT", "PAT")) for (gr in sort(unique(grp))) {
      s <- geno == g & grp == gr
      if (!any(s)) next
      qp <- q(pt[s]); qs <- q(spread[s])
      rows[[length(rows) + 1]] <- data.frame(day = paste0("T", tp), genotype = g, group = gr, cells = sum(s),
        pt_q05 = qp[1], pt_q25 = qp[2], pt_median = qp[3], pt_q75 = qp[4], pt_q95 = qp[5],
        spread_median = qs[3], spread_q95 = qs[5], row.names = NULL)
    }
    cat("\n", lb, " T", tp, ": curve lengths (PC units) ", paste(round(apply(slingPseudotime(sds), 2, max, na.rm = TRUE), 1), collapse = ", "), "\n", sep = "")
  }
  tab <- do.call(rbind, rows)
  write.csv(tab, file.path(pt_path, "progression", paste0(lb, "_common_fit"), "trunk_check_T34.csv"), row.names = FALSE)
  cat("==== ", lb, "\n", sep = ""); print(tab, row.names = FALSE)
}
