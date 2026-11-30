# =============================================================================
# T4, branches shared by the two separate fits: figures
# Author: Gaia Cocconcelli
# Same cells and the same four mapped branches as Progression_T4_mapped.R (the
# mapping and the selection of cells are repeated here, nothing is tested).
# Pseudotime of each branch rescaled to 0-1 within each genotype, as in the test
# (0 = root, 1 = furthest cell of that genotype on the shared part of the branch),
# so the curves drawn are the ones the KS is computed on.
# Cells enter a branch with their weight on it, as in progressionTest:
#   T4_mapped_ecdf.png        cumulative curves per branch (the KS is the largest
#                             vertical distance between them)
#   T4_mapped_pseudotime.png  histogram and density per branch
#   T4_mapped_weights.png     weight of the cells on each branch (fate selection)
#   T4_mapped_cells_per_branch.csv  where the cells are, with the rule of
#                             slingBranchID (weight >= 1/4 on a branch)
# Run from the project folder:
#   Rscript 07_differential_trajectory/scripts/09_T4_mapped_figures.R
# =============================================================================

suppressMessages({library(slingshot); library(ggplot2)})
source("config.R")
fit_dir  <- file.path(cond_path, "joint_T4")       # fits of 01_slingshot_per_genotype.R
out_path <- file.path(cond_path, "progression")
dir.create(out_path, showWarnings = FALSE, recursive = TRUE)
geno_pal <- c(CTT = "#4C72B0", PAT = "#C44E52")
sds <- list(CTT = readRDS(file.path(fit_dir, "T4_slingshot_CTT.rds")),
            PAT = readRDS(file.path(fit_dir, "T4_slingshot_PAT.rds")))
mapping <- data.frame(
  branch = c("NSC > midbrain/hindbrain", "NSC > G2M/S NPCs",
             "NSC > mesenchymal-like cells", "NSC > neuroectodermal-like cells"),
  end = c("midbrain/hindbrain", "G2M/S NPCs", "mesenchymal-like cells", "neuroectodermal-like cells"),
  CTT = c(1, 2, 4, 5), PAT = c(1, 2, 4, 3))
shared_groups <- c("NSC", mapping$end)

parts <- lapply(names(sds), function(g) {
  s <- sds[[g]]; cl <- slingClusterLabels(s)
  group <- colnames(cl)[max.col(cl, ties.method = "first")]
  pst <- slingPseudotime(s)[, mapping[[g]], drop = FALSE]
  w   <- slingCurveWeights(s)[, mapping[[g]], drop = FALSE]
  keep <- group %in% shared_groups & rowSums(w) > 0
  list(pst = pst[keep, , drop = FALSE], w = w[keep, , drop = FALSE])
})
pst  <- do.call(rbind, lapply(parts, `[[`, "pst"))
w    <- do.call(rbind, lapply(parts, `[[`, "w"))
cond <- substr(rownames(pst), 1, 3)
cat("cells:", nrow(pst), "\n"); print(table(cond))

# long table: one row per cell and branch it has weight on
d <- do.call(rbind, lapply(seq_len(nrow(mapping)), function(j) {
  on <- w[, j] > 0
  v <- pst[on, j]; g <- cond[on]
  v <- ave(v, g, FUN = function(x) (x - min(x)) / diff(range(x))) # 0-1 within genotype
  data.frame(branch = mapping$branch[j], genotype = g, pseudotime = v, weight = w[on, j])
}))
d$branch <- factor(d$branch, levels = mapping$branch)
th <- theme_classic(base_size = 10) +
  theme(legend.text = element_text(size = 7), legend.key.size = unit(0.35, "cm"),
        strip.background = element_blank(), strip.text = element_text(size = 8),
        plot.subtitle = element_text(size = 8))

p1 <- ggplot(d, aes(pseudotime, colour = genotype, weight = weight)) +
  stat_ecdf(linewidth = 0.7) +
  facet_wrap(~ branch, ncol = 2) +
  scale_colour_manual(values = geno_pal, name = NULL) +
  labs(x = "pseudotime (0-1 within each genotype)",
       y = "cumulative fraction of cells (weighted)",
       title = "T4: cumulative distribution of pseudotime on the shared branches",
       subtitle = "separate fits, mapped by hand; the KS statistic is the largest vertical distance") + th
ggsave(file.path(out_path, "T4_mapped_ecdf.png"), p1, width = 9, height = 6, dpi = 200, bg = "white")

p2 <- ggplot(d, aes(pseudotime, fill = genotype, colour = genotype, weight = weight)) +
  geom_histogram(aes(y = after_stat(density)), bins = 50, position = "identity",
                 alpha = 0.25, linewidth = 0) +
  geom_density(fill = NA, linewidth = 0.7) +
  facet_wrap(~ branch, ncol = 2, scales = "free_y") +
  scale_fill_manual(values = geno_pal, name = NULL) +
  scale_colour_manual(values = geno_pal, name = NULL) +
  labs(x = "pseudotime (0-1 within each genotype)", y = "density (weighted)",
       title = "T4: where the cells sit on the shared branches",
       subtitle = "separate fits, mapped by hand") + th
ggsave(file.path(out_path, "T4_mapped_pseudotime.png"), p2, width = 9, height = 6, dpi = 200, bg = "white")

wd <- do.call(rbind, lapply(seq_len(nrow(mapping)), function(j)
  data.frame(branch = mapping$branch[j], genotype = cond, weight = w[, j])))
wd$branch <- factor(wd$branch, levels = mapping$branch)
p3 <- ggplot(wd, aes(weight, colour = genotype, fill = genotype)) +
  geom_density(alpha = 0.25, linewidth = 0.7) +
  facet_wrap(~ branch, ncol = 2, scales = "free_y") +
  scale_fill_manual(values = geno_pal, name = NULL) +
  scale_colour_manual(values = geno_pal, name = NULL) +
  labs(x = "weight of assignment to the branch", y = "density",
       title = "T4: which branch the cells of each genotype take",
       subtitle = "separate fits, mapped by hand; weight near 1 means the cell belongs to that branch") + th
ggsave(file.path(out_path, "T4_mapped_weights.png"), p3, width = 9, height = 6, dpi = 200, bg = "white")

# where the cells are, with the slingBranchID rule (weight >= 1/L, L = 4)
on <- w >= 1 / ncol(w)
n_on <- rowSums(on)
grp <- ifelse(n_on == ncol(w), "before the split",
       ifelse(n_on == 1, paste("only", mapping$branch[max.col(on, ties.method = "first")]),
       ifelse(n_on == 0, "no branch above 1/4", "between branches")))
tab <- as.data.frame.matrix(table(grp, cond))
tab$pct_CTT <- round(100 * tab$CTT / sum(tab$CTT), 1); tab$pct_PAT <- round(100 * tab$PAT / sum(tab$PAT), 1)
tab <- cbind(group = rownames(tab), tab); rownames(tab) <- NULL
print(tab, row.names = FALSE)
write.csv(tab, file.path(out_path, "T4_mapped_cells_per_branch.csv"), row.names = FALSE)
message("=== T4 mapped figures: done ===")
