# =============================================================================
# T3: fate selection on the common fit, and cells per branch
# Author: Gaia Cocconcelli
# Why T3 is handled apart. At T1-T2 the two genotypes have one lineage each, along
# the same path, so the separate fits can be merged with merge_sds. At T3 they
# cannot: CTT has three branches and PAT one, and merge_sds needs the same number
# of mapped branches. The tests therefore run on the common fit of T3
# (script 02: four lineages over 25,868 cells), the only object where both
# genotypes carry a weight on every branch.
# What this does and does not license. fateSelectionTest does not refit anything:
# it reads the matrix of branch weights and asks whether the two genotypes spread
# across the branches in the same proportions (random-forest classifier, condiments
# default). That question is well posed on the common fit. progressionTest is run
# as well but read as descriptive only: it needs either a mapping between
# trajectories or a common trajectory adequate for both conditions, and at T3
# neither holds. The topologyTest could not be computed (the refit stopped with an
# error; PAT has 0 cells in mesenchymal-like, 15 in midbrain/hindbrain and 8 in
# radial glia), so the pseudotimes come from a skeleton that neither genotype
# travels in full.
# Root NSC: the branch NSC > neuroectodermal-like cells runs against the order of
# development, so higher pseudotime there means further from NSC towards an
# earlier identity.
# Nothing is refitted.
# Run from the project folder:
#   Rscript 07_differential_trajectory/scripts/05_fate_selection_T3.R
# Output, in results/condiments/progression/ :
#   T3_common_fit_fateSelectionTest.csv, T3_common_fit_progressionTest.csv
#   T3_common_fit_cells_per_branch.csv, T3_common_fit_branch_weights.png
# =============================================================================

suppressMessages({library(slingshot); library(condiments); library(ggplot2)})

source("config.R")
out_path <- file.path(cond_path, "progression")
dir.create(out_path, showWarnings = FALSE, recursive = TRUE)
geno_pal <- c(CTT = "#4C72B0", PAT = "#C44E52")

sds <- readRDS(file.path(cond_path, "joint_T3", "T3_slingshot_common.rds"))
pst <- slingPseudotime(sds)
w   <- slingCurveWeights(sds)
cond <- factor(substr(rownames(pst), 1, 3), levels = c("CTT", "PAT"))
stopifnot(!anyNA(cond), ncol(w) > 1)
cat("cells:", nrow(pst), " lineages:", ncol(w), "\n")
print(table(genotype = cond))
cat("\nbranches of the common fit:\n"); print(slingLineages(sds))

# Which branch each cell has taken, with slingshot::slingBranchID: a cell is
# assigned to every lineage on which its weight is at least 1/L (L = number of
# lineages, 0.25 here), so cells in the shared stretch get a combination such as
# "1,2,3". The combinations are grouped in three categories: before the split
# (weight above threshold on all lineages), one branch only, between branches
# (2 to L-1 lineages). This replaces an earlier ad hoc rule (highest weight with
# a 0.05 margin), whose result for CTT depended strongly on the margin.
bid <- as.character(slingBranchID(sds))
n_lin <- ncol(w)
n_in <- vapply(strsplit(bid, ","), length, integer(1))
group <- ifelse(n_in == n_lin, "before the split",
         ifelse(n_in == 1, paste0("one branch only: Lineage", bid), "between branches"))
claimed <- as.data.frame.matrix(table(group, cond))
claimed$group <- rownames(claimed)
claimed$identities <- vapply(claimed$group, function(g)
  if (startsWith(g, "one branch only")) paste(slingLineages(sds)[[as.integer(sub(".*Lineage", "", g))]], collapse = " > ")
  else "", character(1))
claimed <- claimed[, c("group", "identities", "CTT", "PAT")]
claimed$pct_CTT <- round(100 * claimed$CTT / sum(claimed$CTT), 1)
claimed$pct_PAT <- round(100 * claimed$PAT / sum(claimed$PAT), 1)
write.csv(claimed, file.path(out_path, "T3_common_fit_cells_per_branch.csv"), row.names = FALSE)
cat("\ncells per branch (slingBranchID, threshold 1/L):\n")
print(claimed, row.names = FALSE)

## ---- which branch do the cells take? ----
set.seed(101010)
ft <- fateSelectionTest(w, conditions = cond, global = TRUE, pairwise = FALSE)
print(ft, row.names = FALSE)
write.csv(ft, file.path(out_path, "T3_common_fit_fateSelectionTest.csv"), row.names = FALSE)

## ---- where along each branch do they sit? (descriptive, see header) ----
set.seed(101010)
pg <- progressionTest(pst, cellWeights = w, conditions = cond, global = TRUE,
                      lineages = TRUE, method = "KS")
print(pg, row.names = FALSE)
write.csv(pg, file.path(out_path, "T3_common_fit_progressionTest.csv"), row.names = FALSE)

## ---- figure: branch weights per genotype ----
lab <- setNames(paste0("Lineage", seq_len(ncol(w)), ": ",
                       vapply(slingLineages(sds), function(x) paste(x, collapse = " > "), character(1))),
                paste0("Lineage", seq_len(ncol(w))))

wd <- do.call(rbind, lapply(seq_len(ncol(w)), function(k)
  data.frame(branch = lab[k], genotype = as.character(cond), weight = w[, k])))
p1 <- ggplot(wd, aes(weight, colour = genotype, fill = genotype)) +
  geom_density(alpha = 0.25, linewidth = 0.7) +
  facet_wrap(~ branch, ncol = 2, scales = "free_y") +
  scale_colour_manual(values = geno_pal, name = NULL) +
  scale_fill_manual(values = geno_pal, name = NULL) +
  labs(x = "weight of assignment to the branch", y = "density",
       title = "Which branch the cells of each genotype take",
       subtitle = "T3, common fit; weight near 1 means the cell belongs to that branch") +
  theme_classic(base_size = 10) +
  theme(legend.text = element_text(size = 7), legend.key.size = unit(0.35, "cm"),
        strip.background = element_blank(), strip.text = element_text(size = 7),
        plot.subtitle = element_text(size = 8))
ggsave(file.path(out_path, "T3_common_fit_branch_weights.png"), p1,
       width = 9, height = 6, dpi = 200, bg = "white")
message("=== T3 common fit tests: done ===")
