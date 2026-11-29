# =============================================================================
# Differential progression at T1 and T2: is one genotype further along the path?
# Author: Gaia Cocconcelli
# Pipeline based on the KRAS case study of condiments
# (https://hectorrdb.github.io/condimentsPaper/articles/KRAS.html): when the
# topologyTest rejects, each condition is fitted on its own, the lineages of the
# fits are mapped onto each other with merge_sds, and the tests run on the merged
# object.
# The topologyTest rejects a common trajectory at T1 and T2 (T1 0.0283,
# p = 3.0e-06; T2 0.1324, p < 2.2e-16), so the separate fits of script 01 are
# used. At both days the two fits have the same shape: one lineage each, through
# the same three groups (stem cells > neuroectodermal-like cells > NSC), so the
# mapping is one to one.
# What merge_sds does: it concatenates the cells of the two fits (per-cell
# pseudotime and weights) and merges each mapped pair of curves stored in the
# object. Its scale = TRUE option only rescales those stored curves: the per-cell
# pseudotime returned by slingPseudotime(), which progressionTest uses, stays as
# in each fit (checked on T1 with condiments 1.20.0: identical with scale = TRUE
# and FALSE).
# The two curves have different lengths (T1: 83.4 in CTT, 69.5 in PAT; T2: 78.2
# and 58.6), so after merging the pseudotime of each genotype is rescaled by hand
# to 0-1: 0 is the root, 1 the end of that genotype's own curve. The test then
# compares where the cells sit between the start and the end of their path, not
# how long the path is. Both curves end in the same group (NSC), so 0 and 1 mean
# the same thing in the two genotypes.
# The test: progressionTest, method KS (weighted KS, default threshold 0.01).
# The Wasserstein permutation test was tried as a second statistic and dropped:
# over two hours per timepoint even with 1,000 iterations.
# Nothing is refitted: the script reads the objects saved by script 01.
# Run from the project folder (a few seconds):
#   Rscript 07_differential_trajectory/scripts/04_progression_T1_T2_merged_fits.R
# Output, in results/condiments/progression/ :
#   progressionTest_T1_T2.csv          KS and p-value at T1 and T2
#   pseudotime_by_genotype_T1_T2.csv   median and quartiles per genotype (0-1)
#   progression_T1_T2_distribution.png histogram with density, T1 and T2
#   progression_T1_T2_ecdf.png         cumulative curves (the KS gap is vertical)
# =============================================================================

suppressMessages({library(slingshot); library(condiments); library(ggplot2)})
cat("condiments", as.character(packageVersion("condiments")), "\n")

source("config.R")
out_path <- file.path(cond_path, "progression")
dir.create(out_path, showWarnings = FALSE, recursive = TRUE)
geno_pal <- c(CTT = "#4C72B0", PAT = "#C44E52")

tests <- list(); dists <- list()

for (tp in 1:2) {
  tp_dir <- file.path(cond_path, paste0("joint_T", tp))
  sds_ctt <- readRDS(file.path(tp_dir, paste0("T", tp, "_slingshot_CTT.rds")))
  sds_pat <- readRDS(file.path(tp_dir, paste0("T", tp, "_slingshot_PAT.rds")))
  # one lineage each, same groups: checked before merging
  stopifnot(ncol(slingPseudotime(sds_ctt)) == 1, ncol(slingPseudotime(sds_pat)) == 1,
            identical(slingLineages(sds_ctt)[[1]], slingLineages(sds_pat)[[1]]))
  cat("\n=== T", tp, ": ", paste(slingLineages(sds_ctt)[[1]], collapse = " > "), "\n", sep = "")

  sds <- merge_sds(sds_ctt, sds_pat, condition_id = c("CTT", "PAT"),
                   mapping = matrix(c(1, 1), nrow = 1), scale = TRUE)
  pst <- slingPseudotime(sds)
  w   <- slingCurveWeights(sds)
  cond <- factor(substr(rownames(pst), 1, 3), levels = c("CTT", "PAT"))
  stopifnot(all(levels(cond) %in% names(geno_pal)), !anyNA(cond))
  cat("curve length CTT / PAT:", round(tapply(pst[, 1], cond, max, na.rm = TRUE), 1), "\n")
  # 0-1 within each genotype: 0 = root, 1 = end of that genotype's own curve
  for (g in levels(cond)) {
    v <- pst[cond == g, 1]
    pst[cond == g, 1] <- (v - min(v, na.rm = TRUE)) / diff(range(v, na.rm = TRUE))
  }
  print(table(genotype = cond))

  set.seed(101010)
  res <- progressionTest(pst, cellWeights = w, conditions = cond, global = TRUE,
                         lineages = TRUE, method = "KS")
  res$timepoint <- paste0("T", tp); res$method <- "KS"
  tests[[as.character(tp)]] <- res
  print(res, row.names = FALSE)

  # pseudotime already on 0-1 within each genotype (same values as in the test)
  dists[[as.character(tp)]] <- data.frame(
    timepoint = paste0("T", tp), genotype = as.character(cond),
    pseudotime = as.numeric(pst[, 1]))
  rm(sds_ctt, sds_pat, sds); invisible(gc())
}

tests_out <- do.call(rbind, tests); rownames(tests_out) <- NULL
write.csv(tests_out, file.path(out_path, "progressionTest_T1_T2.csv"), row.names = FALSE)
cat("\n--- T1 and T2 ---\n"); print(tests_out, row.names = FALSE)

d <- do.call(rbind, dists)
summ <- do.call(rbind, lapply(split(d, list(d$timepoint, d$genotype)), function(x)
  data.frame(timepoint = x$timepoint[1], genotype = x$genotype[1], n_cells = nrow(x),
             q25 = round(quantile(x$pseudotime, 0.25), 3),
             median = round(median(x$pseudotime), 3),
             q75 = round(quantile(x$pseudotime, 0.75), 3))))
rownames(summ) <- NULL
write.csv(summ, file.path(out_path, "pseudotime_by_genotype_T1_T2.csv"), row.names = FALSE)
cat("\nmedian pseudotime (0-1 scale) per genotype:\n"); print(summ, row.names = FALSE)

## ---- histogram with density curve, one panel per timepoint ----
p1 <- ggplot(d, aes(pseudotime, fill = genotype, colour = genotype)) +
  geom_histogram(aes(y = after_stat(density)), bins = 50, position = "identity",
                 alpha = 0.25, linewidth = 0) +
  geom_density(fill = NA, linewidth = 0.7) +
  facet_wrap(~ timepoint, nrow = 1) +
  scale_fill_manual(values = geno_pal, name = NULL) +
  scale_colour_manual(values = geno_pal, name = NULL) +
  labs(x = "pseudotime (0-1 within each genotype)", y = "density",
       title = "Where the cells of each genotype sit along the trajectory",
       subtitle = "one lineage per genotype, stem cells > neuroectodermal-like cells > NSC") +
  theme_classic(base_size = 10) +
  theme(legend.text = element_text(size = 7), legend.key.size = unit(0.35, "cm"),
        strip.background = element_blank(),
        plot.subtitle = element_text(size = 8))
ggsave(file.path(out_path, "progression_T1_T2_distribution.png"), p1,
       width = 9, height = 6, dpi = 200, bg = "white")

## ---- cumulative curves: the KS statistic is their largest vertical gap ----
p2 <- ggplot(d, aes(pseudotime, colour = genotype)) +
  stat_ecdf(linewidth = 0.7) +
  facet_wrap(~ timepoint, nrow = 1) +
  scale_colour_manual(values = geno_pal, name = NULL) +
  labs(x = "pseudotime (0-1 within each genotype)", y = "cumulative fraction of cells",
       title = "Cumulative distribution of pseudotime",
       subtitle = "the KS statistic is the largest vertical distance between the two curves") +
  theme_classic(base_size = 10) +
  theme(legend.text = element_text(size = 7), legend.key.size = unit(0.35, "cm"),
        strip.background = element_blank(),
        plot.subtitle = element_text(size = 8))
ggsave(file.path(out_path, "progression_T1_T2_ecdf.png"), p2,
       width = 9, height = 6, dpi = 200, bg = "white")
message("=== progression T1-T2: done ===")
