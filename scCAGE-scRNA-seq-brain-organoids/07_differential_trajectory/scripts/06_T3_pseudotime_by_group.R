# =============================================================================
# T3: pseudotime of the cells in each branch group (common fit)
# Author: Gaia Cocconcelli
# Every cell appears once, in the group that slingBranchID gives it (weight >= 1/L
# on a lineage, L = 4): before the split (all four lineages), between branches
# (two or three), or one branch only, one panel each. The y axis is the number of
# cells, so the panels also show how many cells each genotype has there. A density
# axis (area 1 per genotype) would make a group of 6 cells look as large as a
# group of 2,000.
# Pseudotime is put on one 0-1 scale shared by all lineages, so a cell in the
# stretch the lineages share keeps the same value on each of them; for a cell on
# more than one lineage it is the mean over its lineages, which is fine only if
# those values are close - the script prints how far apart they are. Rescaling
# each lineage on its own range was tried first: lineages of different length
# then gave the same cell different values (median gap 0.146, max 0.742).
# The figure is descriptive: the common fit is not validated at T3 (see 05).
# Nothing is refitted.
# Run from the project folder (a few seconds):
#   Rscript 07_differential_trajectory/scripts/06_T3_pseudotime_by_group.R
# Output: results/condiments/progression/T3_common_fit_pseudotime_by_group.png
# =============================================================================

suppressMessages({library(slingshot); library(ggplot2)})
source("config.R")
out_path <- file.path(cond_path, "progression")
dir.create(out_path, showWarnings = FALSE, recursive = TRUE)
geno_pal <- c(CTT = "#4C72B0", PAT = "#C44E52")

sds <- readRDS(file.path(cond_path, "joint_T3", "T3_slingshot_common.rds"))
pst <- slingPseudotime(sds)
cond <- substr(rownames(pst), 1, 3)
stopifnot(all(cond %in% names(geno_pal)))

# one 0-1 scale for all lineages (range over all of them), not one per lineage
rng <- range(pst, na.rm = TRUE)
pst01 <- (pst - rng[1]) / diff(rng)
bid <- as.character(slingBranchID(sds))
lins <- strsplit(bid, ",")
n_in <- lengths(lins)

# one pseudotime value per cell: its lineage, or the mean over its lineages
pt <- vapply(seq_along(lins), function(i) mean(pst01[i, as.integer(lins[[i]])]), numeric(1))
spread <- vapply(seq_along(lins), function(i) {
  v <- pst01[i, as.integer(lins[[i]])]; if (length(v) > 1) diff(range(v)) else 0 }, numeric(1))
cat("cells on more than one lineage: largest gap between their pseudotimes (common scale)\n")
print(round(quantile(spread[n_in > 1], c(0.5, 0.9, 0.99, 1)), 3))
cat("length of each lineage (raw pseudotime)\n")
print(round(apply(pst, 2, max, na.rm = TRUE), 1))

lab_lin <- vapply(slingLineages(sds), function(x) paste(x, collapse = " > "), character(1))
group <- ifelse(n_in == ncol(pst), "before the split",
         ifelse(n_in == 1, paste0("only ", lab_lin[as.integer(bid)]), "between branches"))
lev <- c("before the split", "between branches", paste0("only ", lab_lin))
d <- data.frame(group = factor(group, levels = lev), genotype = cond, pseudotime = pt)

# n per genotype in each panel title
n_tab <- table(d$group, d$genotype)
strip <- setNames(paste0(lev, "\nCTT n = ", n_tab[lev, "CTT"], ", PAT n = ", n_tab[lev, "PAT"]), lev)
print(n_tab)

p <- ggplot(d, aes(pseudotime, fill = genotype)) +
  geom_histogram(bins = 40, position = "identity", alpha = 0.55, colour = NA) +
  facet_wrap(~ group, ncol = 2, scales = "free_y", labeller = labeller(group = strip)) +
  scale_fill_manual(values = geno_pal, name = NULL) +
  labs(x = "pseudotime (common 0-1 scale)", y = "number of cells",
       title = "T3: where the cells of each genotype are",
       subtitle = "common fit; each cell counted once, in the group given by slingBranchID") +
  theme_classic(base_size = 10) +
  theme(legend.text = element_text(size = 7), legend.key.size = unit(0.35, "cm"),
        strip.background = element_blank(), strip.text = element_text(size = 7),
        plot.subtitle = element_text(size = 8))
ggsave(file.path(out_path, "T3_common_fit_pseudotime_by_group.png"), p,
       width = 9, height = 6, dpi = 200, bg = "white")
message("=== figure saved ===")
