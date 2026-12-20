# =============================================================================
# Where the cells of the two genotypes sit on the common fit, T0-T4
# Author: Gaia Cocconcelli
# Reads the common fits of 02_common_fit.R. The genotype is not used by the fit:
# it is used here, afterwards, to compare where the cells of CTT and PAT sit on
# the same curves. From T1 the common fit is a description (topologyTest).
# Per day:
#  1) cumulative distribution of all cells. With more than one lineage every cell
#     enters once per lineage, with its slingPseudotime on that lineage and its
#     normalised weight (slingCurveWeights, as.probs = TRUE), the values
#     condiments::progressionTest works on. Pseudotime divided by the longest
#     lineage (0-1). KS statistic = largest vertical distance between the two
#     weighted curves, descriptive (the cells are not independent, so the p-value
#     is not read).
#  2) with more than one lineage: cumulative distribution per branch, only the
#     cells slingBranchID assigns to that branch alone; a genotype with fewer than
#     20 cells on a branch has no curve.
#  3) cells per group of slingBranchID (before the split, between branches, one
#     branch only), per genotype.
# Run: Rscript 07_differential_trajectory/scarlet/scripts/07_common_fit_progression.R 0 1 2 3 4
# Output, in results/condiments/progression/scarlet_common_fit/: T<t>_UMAP_A_common_fit.png
#   (map, cells left out of the fit in grey), T<t>_ecdf_common_fit_all_cells.png,
#   T<t>_ecdf_common_fit_branch_cells.png, common_fit_ecdf_summary,
#   common_fit_cells_per_group, common_fit_lineages (.csv)
# =============================================================================

suppressMessages({library(SingleCellExperiment); library(slingshot); library(ggplot2)})

# Colour of the maps: slingPseudotime of each cell on the
# lineage where it has the largest normalised weight (slingCurveWeights, as.probs =
# TRUE). Before the split the lineages give the same value, so the choice does not
# matter there; with one lineage it is the pseudotime itself.
pt_main <- function(x) {
  P <- slingPseudotime(x, na = FALSE); W <- slingCurveWeights(x, as.probs = TRUE)
  unname(P[cbind(seq_len(nrow(P)), max.col(W, ties.method = "first"))])
}
source("config.R")
pt_path <- cond_path
out <- file.path(pt_path, "progression", "scarlet_common_fit")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
tps <- as.integer(commandArgs(trailingOnly = TRUE))
if (!length(tps)) tps <- 0:4
cols <- c(CTT = "#4C72B0", PAT = "#C44E52")
min_n <- 20

# Weighted cumulative distribution, as in condiments::progressionTest: every cell
# enters once per lineage, with its pseudotime on that lineage (slingPseudotime,
# na = FALSE) and its normalised lineage weight (slingCurveWeights, as.probs = TRUE),
# so the weights of one cell sum to 1. With one lineage, and per branch, all weights are 1.
wcdf <- function(x, w) {
  o <- order(x); xs <- x[o]; cw <- cumsum(w[o]) / sum(w)
  function(t) { i <- findInterval(t, xs); ifelse(i == 0, 0, cw[pmax(i, 1)]) }
}
ks_info <- function(x, g, w) {
  grid <- sort(unique(x))
  fc <- wcdf(x[g == "CTT"], w[g == "CTT"])(grid); fp <- wcdf(x[g == "PAT"], w[g == "PAT"])(grid)
  k <- which.max(abs(fc - fp))
  list(ks = abs(fc - fp)[k], at = grid[k], y0 = fc[k], y1 = fp[k])
}
share <- function(x, w, thr) if (length(x)) round(100 * sum(w[x > thr]) / sum(w), 1) else NA
# weighted median = first value where the weighted cumulative fraction reaches 0.5;
# with all weights 1 the usual median()
med <- function(x, w) {
  if (!length(x)) return(NA)
  if (all(w == 1)) return(round(median(x), 3))
  o <- order(x); round(x[o][which(cumsum(w[o]) / sum(w) >= 0.5)[1]], 3)
}
fmt <- function(n) format(n, big.mark = ",")
th <- theme_classic(base_size = 10, base_family = "sans") +
  theme(axis.text = element_text(size = 8, colour = "black"), axis.title = element_text(size = 9),
        axis.line = element_line(linewidth = 0.4), axis.ticks = element_line(linewidth = 0.4),
        strip.background = element_blank(), strip.text = element_text(size = 8.5, lineheight = 1.1),
        legend.position = "top", legend.justification = "left", legend.text = element_text(size = 8),
        legend.key.width = unit(14, "pt"), legend.margin = margin(0, 0, 0, 0),
        panel.spacing = unit(22, "pt"), plot.margin = margin(6, 12, 6, 6),
        plot.title = element_text(size = 11), plot.title.position = "plot",
        plot.caption = element_text(size = 7.5, hjust = 0, colour = "grey25"),
        plot.caption.position = "plot")

ecdf_plot <- function(d, title, note, xlab, wrap = 135) {
  cu <- list(); seg <- list(); rows <- list(); hdr <- c(); few <- c()
  for (pn in unique(d$panel)) {
    s <- d[d$panel == pn, ]
    n <- c(CTT = round(sum(s$w[s$genotype == "CTT"])), PAT = round(sum(s$w[s$genotype == "PAT"])))
    drawn <- names(n)[n >= min_n]
    ks <- NA; at <- NA
    if (length(drawn) == 2) { k <- ks_info(s$x, s$genotype, s$w); ks <- k$ks; at <- k$at }
    h <- paste0(pn, "\n", if (!is.na(ks)) paste0("KS statistic = ", sprintf("%.3f", ks), "\n") else "KS statistic: not computed\n",
                "CTT n = ", fmt(n["CTT"]), "   PAT n = ", fmt(n["PAT"]))
    hdr[pn] <- h
    for (g in names(n)[n > 0 & n < min_n]) few <- c(few, paste0(fmt(n[g]), " ", g, " cells in ", pn))
    for (g in names(n)[n == 0]) few <- c(few, paste0("no ", g, " cells in ", pn))
    for (g in drawn) {
      xg <- s$x[s$genotype == g]; wg <- s$w[s$genotype == g]; o <- order(xg)
      cu[[paste(pn, g)]] <- data.frame(panel = h, genotype = g, x = c(0, xg[o], 1),
                                       y = c(0, cumsum(wg[o]) / sum(wg), 1))
    }
    if (!is.na(ks)) seg[[pn]] <- data.frame(panel = h, x = k$at, y0 = k$y0, y1 = k$y1)
    xc <- if (n["CTT"] >= min_n) s$x[s$genotype == "CTT"] else numeric(0); wc <- s$w[s$genotype == "CTT"]
    xp <- if (n["PAT"] >= min_n) s$x[s$genotype == "PAT"] else numeric(0); wp <- s$w[s$genotype == "PAT"]
    rows[[pn]] <- data.frame(panel = pn, cells_CTT = n["CTT"], cells_PAT = n["PAT"],
      KS_statistic = round(ks, 3), KS_at = round(at, 3), median_CTT = med(xc, wc), median_PAT = med(xp, wp),
      CTT_beyond_0.25 = share(xc, wc, 0.25), CTT_beyond_0.50 = share(xc, wc, 0.5), CTT_beyond_0.75 = share(xc, wc, 0.75),
      PAT_beyond_0.25 = share(xp, wp, 0.25), PAT_beyond_0.50 = share(xp, wp, 0.5), PAT_beyond_0.75 = share(xp, wp, 0.75),
      row.names = NULL)
  }
  lv <- unname(hdr)
  cu <- do.call(rbind, cu); cu$panel <- factor(cu$panel, levels = lv)
  cap <- note
  if (length(few)) cap <- c(paste0("Curve not estimated with fewer than ", min_n, " cells: ",
                                   paste(few, collapse = "; "), "."), cap)
  cap <- paste(unlist(lapply(cap, strwrap, width = wrap)), collapse = "\n")
  p <- ggplot(cu, aes(x, y, colour = genotype)) + geom_step(linewidth = 0.6)
  if (length(seg)) {
    seg <- do.call(rbind, seg); seg$panel <- factor(seg$panel, levels = lv)
    p <- p + geom_segment(data = seg, aes(x = x, xend = x, y = y0, yend = y1), inherit.aes = FALSE,
                          linetype = "dashed", linewidth = 0.4, colour = "grey30")
  }
  p <- p + facet_wrap(~ panel, nrow = 1, drop = FALSE) +
    scale_colour_manual(values = cols, limits = intersect(names(cols), unique(cu$genotype))) +
    scale_x_continuous(breaks = seq(0, 1, 0.25), labels = c("0", "0.25", "0.5", "0.75", "1"),
                       expand = expansion(mult = 0.02)) +
    scale_y_continuous(breaks = seq(0, 1, 0.25), expand = expansion(mult = c(0.01, 0.02))) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), clip = "off") +
    labs(x = xlab, y = "Cumulative fraction of cells", colour = NULL, title = title,
         caption = if (nchar(cap)) cap else NULL) + th
  list(p = p, tab = do.call(rbind, rows), n_panels = length(lv))
}

summary_rows <- list(); group_rows <- list(); lineage_rows <- list()
for (tp in tps) {
  f_umap <- file.path(out, paste0("T", tp, "_UMAP_A_common_fit.png"))
  f_all <- file.path(out, paste0("T", tp, "_ecdf_common_fit_all_cells.png"))
  f_br <- file.path(out, paste0("T", tp, "_ecdf_common_fit_branch_cells.png"))

  sds <- readRDS(file.path(pt_path, paste0("joint_T", tp), "scarlet",
                           paste0("T", tp, "_slingshot_joint_scarlet_rootstem.rds")))
  pst <- slingPseudotime(sds)
  cells <- rownames(pst); geno <- substr(cells, 1, 3)
  lins <- slingLineages(sds)
  ends <- vapply(lins, function(x) tail(x, 1), character(1))
  L <- length(lins); len <- max(pst, na.rm = TRUE)
  avg <- slingAvgPseudotime(sds) / len
  root <- lins[[1]][1]
  cat("\n#### T", tp, ": root ", root, ", ", L, " lineage(s), longest ", round(len, 1), "\n", sep = "")

  lineage_rows[[length(lineage_rows) + 1]] <- data.frame(day = paste0("T", tp), lineage = seq_len(L),
    branch = vapply(lins, paste, character(1), collapse = " > "), end_identity = ends,
    length = round(apply(pst, 2, max, na.rm = TRUE), 1), row.names = NULL)

  ## ---- 1) map ----
  sce <- readRDS(file.path(joint_path, paste0("joint_T", tp), paste0("T", tp, "_joint.rds")))
  i <- match(cells, colnames(sce)); stopifnot(!any(is.na(i)))
  um_all <- as.matrix(reducedDim(sce, "UMAP_A"))
  um <- um_all[i, ]
  out_fit <- setdiff(rownames(um_all), cells) # unassigned and identities below 20 cells
  rm(sce); invisible(gc())
  emb <- slingCurves(embedCurves(as.PseudotimeOrdering(sds), um))
  cu <- do.call(rbind, lapply(seq_along(emb), function(k) {
    s <- emb[[k]]$s[emb[[k]]$ord, ]
    data.frame(lineage = paste0("Lineage", k), x = s[, 1], y = s[, 2])
  }))
  nlab <- c(CTT = paste0("CTT (n = ", fmt(sum(geno == "CTT")), ")"),
            PAT = paste0("PAT (n = ", fmt(sum(geno == "PAT")), ")"))
  df <- data.frame(u1 = um[, 1], u2 = um[, 2], panel = factor(nlab[geno], levels = nlab), pt = pt_main(sds) / len)
  set.seed(101010); df <- df[sample(nrow(df)), ]
  dg <- data.frame(u1 = um_all[out_fit, 1], u2 = um_all[out_fit, 2],
                   panel = factor(nlab[substr(out_fit, 1, 3)], levels = nlab))
  pm <- ggplot(df, aes(u1, u2, colour = pt)) +
    geom_point(data = dg, aes(u1, u2), inherit.aes = FALSE, colour = "grey85", size = 0.25, alpha = 0.8, stroke = 0) +
    geom_point(size = 0.25, alpha = 0.8, stroke = 0) +
    geom_path(data = cu, aes(x, y, group = lineage), inherit.aes = FALSE, linewidth = 0.6, colour = "black") +
    facet_wrap(~ panel) +
    scale_colour_viridis_c(name = "Pseudotime (0-1)", limits = c(0, 1)) +
    labs(x = "UMAP_A 1", y = "UMAP_A 2", title = paste0("T", tp, ", common fit"),
         caption = paste0("Root: ", root, ". Curves end in: ", paste(ends, collapse = ", "),
                          ". Same curves on both panels. n = cells in the fit; grey: unassigned cells and",
                          " identities below ", min_n, " cells, left out of the fit.")) +
    th + theme(legend.position = "right", legend.title = element_text(size = 8),
               legend.key.width = unit(8, "pt"), legend.key.height = unit(22, "pt"),
               axis.text = element_text(size = 7, colour = "black"))
  ggsave(f_umap, pm, width = 9, height = 5, dpi = 300, bg = "white")

  ## ---- 2) all cells ----
  if (L > 1) {
    P <- slingPseudotime(sds, na = FALSE); W <- slingCurveWeights(sds, as.probs = TRUE)
    stopifnot(identical(rownames(P), cells), all(abs(rowSums(W) - 1) < 1e-8))
    d_all <- data.frame(panel = "All cells", x = as.vector(P) / len, w = as.vector(W), genotype = rep(geno, L))
    d_all <- d_all[d_all$w > 0, ]
  } else d_all <- data.frame(panel = "All cells", x = avg, w = 1, genotype = geno)
  a_tot <- ecdf_plot(d_all,
    paste0("T", tp, ", common fit"),
    if (L > 1) "Pseudotime of each cell on each lineage (slingPseudotime), weighted by its normalised lineage weights (slingCurveWeights, as.probs = TRUE), as in condiments::progressionTest; divided by the longest lineage." else
      "Pseudotime on the single lineage, divided by its length.",
    "Pseudotime (common fit, 0-1)", wrap = 85)
  ggsave(f_all, a_tot$p, width = 5.5, height = 4.2, dpi = 300, bg = "white")
  summary_rows[[length(summary_rows) + 1]] <- cbind(day = paste0("T", tp), a_tot$tab)
  if (L > 1) { k0 <- ks_info(avg, geno, rep(1, length(avg)))
    cat("previous slingAvgPseudotime: KS statistic ", round(k0$ks, 3), ", median CTT ", round(median(avg[geno == "CTT"]), 3),
        ", median PAT ", round(median(avg[geno == "PAT"]), 3), "\n", sep = "") }

  ## ---- 3) per branch, 4) cells per group ----
  bid <- as.character(slingBranchID(sds))
  grp <- ifelse(lengths(strsplit(bid, ",")) == L & L > 1, "before the split",
         ifelse(grepl(",", bid), "between branches", paste0("only: ", ends[suppressWarnings(as.integer(bid))])))
  if (L == 1) grp <- rep("single lineage", length(bid))
  tb <- as.data.frame.matrix(table(grp, factor(geno, levels = c("CTT", "PAT"))))
  group_rows[[length(group_rows) + 1]] <- data.frame(day = paste0("T", tp), group = rownames(tb),
    CTT = tb$CTT, PAT = tb$PAT, pct_CTT = round(100 * tb$CTT / sum(geno == "CTT"), 1),
    pct_PAT = round(100 * tb$PAT / sum(geno == "PAT"), 1), row.names = NULL)
  if (L > 1) {
    d_br <- do.call(rbind, lapply(seq_len(L), function(l) {
      s <- bid == as.character(l)
      data.frame(panel = ends[l], x = unname(pst[s, l]) / len, w = 1, genotype = geno[s])
    }))
    a_br <- ecdf_plot(d_br, paste0("T", tp, ", common fit, per branch"),
      "Cells assigned to one branch only (slingBranchID); one 0-1 scale for all branches.",
      "Pseudotime (common fit, 0-1)")
    ggsave(f_br, a_br$p, width = 9, height = 4.2, dpi = 300, bg = "white")
    summary_rows[[length(summary_rows) + 1]] <- cbind(day = paste0("T", tp), a_br$tab)
  }
  print(group_rows[[length(group_rows)]], row.names = FALSE)
}
tag <- paste0("T", paste(tps, collapse = ""))
for (x in list(list(summary_rows, "ecdf_summary"), list(group_rows, "cells_per_group"),
               list(lineage_rows, "lineages"))) {
  f <- file.path(out, paste0("common_fit_", x[[2]], "_", tag, ".csv"))
  write.csv(do.call(rbind, x[[1]]), f, row.names = FALSE)
}
print(do.call(rbind, summary_rows)[, c("day", "panel", "cells_CTT", "cells_PAT", "KS_statistic",
                                       "median_CTT", "median_PAT", "CTT_beyond_0.50", "PAT_beyond_0.50")],
      row.names = FALSE)
print(do.call(rbind, lineage_rows), row.names = FALSE)
