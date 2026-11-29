# =============================================================================
# T0: differential progression on the common fit
# Author: Gaia Cocconcelli
# At T0 the topologyTest does not reject a common trajectory (statistic 0.0056,
# p = 0.954). Where the null is not rejected, the condiments workflow keeps one
# trajectory for both conditions and runs progressionTest on it, so this is the
# T0 result. Separate fits are used at T1 and T2, where the topologyTest rejects
# (04_progression_T1_T2_merged_fits.R).
# With a single lineage fateSelectionTest cannot be run: there is no branch to choose.
# progressionTest, method KS: weighted Kolmogorov-Smirnov test (Ecume::ks_test),
# default threshold 0.01, so the statistic is the largest gap between the two
# cumulative curves minus 0.01. We read it at alpha = 0.01.
# Nothing is refitted: the script reads T0_slingshot_common.rds (script 02).
# The figure has the same layers as the T1-T2 figures (histogram with density
# curve, cumulative curves).
# Run from the project folder (a few seconds):
#   Rscript 07_differential_trajectory/scripts/03_progression_T0_common_fit.R
# Output, in results/condiments/progression/ :
#   T0_common_fit_progressionTest.csv   statistic and p-value
#   T0_common_fit_progression.png       where the cells sit and cumulative curves
# =============================================================================

suppressMessages({library(slingshot); library(condiments); library(ggplot2); library(patchwork)})
source("config.R")
out_path <- file.path(cond_path, "progression")
dir.create(out_path, showWarnings = FALSE, recursive = TRUE)
geno_pal <- c(CTT = "#4C72B0", PAT = "#C44E52")

sds <- readRDS(file.path(cond_path, "joint_T0", "T0_slingshot_common.rds"))
pst <- slingPseudotime(sds); w <- slingCurveWeights(sds)
cond <- factor(substr(rownames(pst), 1, 3), levels = c("CTT", "PAT"))
stopifnot(!anyNA(cond), ncol(pst) == 1)
cat("cells:", nrow(pst), "\n"); print(table(genotype = cond))
cat("lineage:", paste(slingLineages(sds)[[1]], collapse = " > "), "\n")
set.seed(101010)
res <- progressionTest(pst, cellWeights = w, conditions = cond, global = TRUE,
                       lineages = TRUE, method = "KS")
res$fit <- "common fit"
print(res, row.names = FALSE)
write.csv(res, file.path(out_path, "T0_common_fit_progressionTest.csv"), row.names = FALSE)

# critical value of the statistic at alpha = 0.01, from the asymptotic Kolmogorov
# distribution used by Ecume::ks_test (all weights are 1 with a single lineage)
n <- table(cond)
cat("critical value at alpha 0.01:",
    round(1.6276 / sqrt(n[["CTT"]] * n[["PAT"]] / sum(n)), 4), "\n")

## ---- figure: same layers and scale as the T1-T2 figures ----
# one lineage, every cell has weight 1, so no weighting is needed in the plot
v <- as.numeric(pst[, 1])
d <- data.frame(genotype = as.character(cond),
                pseudotime = (v - min(v, na.rm = TRUE)) / diff(range(v, na.rm = TRUE)))
th <- theme_classic(base_size = 10) +
  theme(legend.text = element_text(size = 7), legend.key.size = unit(0.35, "cm"),
        legend.position = c(0.15, 0.9), plot.subtitle = element_text(size = 8))
p1 <- ggplot(d, aes(pseudotime, fill = genotype, colour = genotype)) +
  geom_histogram(aes(y = after_stat(density)), bins = 50, position = "identity",
                 alpha = 0.25, linewidth = 0) +
  geom_density(fill = NA, linewidth = 0.7) +
  scale_fill_manual(values = geno_pal, name = NULL) +
  scale_colour_manual(values = geno_pal, name = NULL) +
  labs(x = "pseudotime (rescaled to 0-1)", y = "density", subtitle = "where the cells sit") + th
p2 <- ggplot(d, aes(pseudotime, colour = genotype)) +
  stat_ecdf(linewidth = 0.7) +
  scale_colour_manual(values = geno_pal, name = NULL) +
  labs(x = "pseudotime (rescaled to 0-1)", y = "cumulative fraction of cells",
       subtitle = "cumulative curves: KS = largest vertical distance") + th
p <- (p1 | p2) + plot_annotation(
  title = "T0, common fit",
  subtitle = "one lineage for both genotypes, stem cells > neuroectodermal-like cells > NSC",
  theme = theme(plot.title = element_text(size = 12), plot.subtitle = element_text(size = 8)))
ggsave(file.path(out_path, "T0_common_fit_progression.png"), p,
       width = 9, height = 6, dpi = 200, bg = "white")
message("=== T0 common fit: done ===")
