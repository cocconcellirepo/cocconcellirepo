# =============================================================================
# Slingshot on the Harmony-corrected map with all five timepoints, per genotype
# Author: Gaia Cocconcelli
# Sensitivity analysis next to the monocle3 trajectories of 05_harmony_monocle3_pseudotime.R:
# the same Harmony-corrected UMAP (Harmony 2.0.5, vars_use = "run", all defaults,
# built by 04_harmony_joint_map.R and saved in <geno>_harmony_coords.csv), this time
# with slingshot. The curves are fitted directly on the two UMAP coordinates, i.e.
# on the same input monocle3 used, so the two methods can be compared on one map.
# As for the corrected map in general, this is not the reference for pseudotime:
# the uncorrected map stays the reference, and here only the geometry is shown.
# Groups. slingshot works on the centre of each group (CellTypist labels, column
# type, labels_2models). On the corrected map the two sequencing runs still sit
# apart (fraction of neighbours from the other run 0.024 in CTT), and NSC and
# neuroectodermal-like cells are found in both runs. As one group, their centre
# would fall in the empty space between the two clouds and the skeleton would pass
# through it. Identities with at least 20 cells in both runs are therefore split by
# run, e.g. "NSC (T0-T2)" and "NSC (T3-T4)"; the others keep their name.
# Unassigned cells and groups below 20 cells are left out, as in the other fits.
# Root: stem cells (T0-T2). Pseudotime of a cell on more than one lineage is the
# mean over its lineages, as in 07_differential_trajectory/scripts/01_slingshot_per_genotype.R.
# Nothing existing is overwritten: all outputs have new names.
# Run from the project folder:
#   Rscript 03_trajectory/scripts/06_slingshot_harmony.R
# Output, in results/harmony/ :
#   <geno>_harmony_slingshot.rds              the slingshot object
#   <geno>_harmony_slingshot_pseudotime.csv   pseudotime and group of each cell
#   <geno>_harmony_slingshot_curves.csv       the curves on the corrected UMAP
#   harmony_slingshot_UMAP_pseudotime.png     CTT and PAT, pseudotime and curves
#   harmony_slingshot_UMAP_day.png            CTT and PAT, day and curves
# =============================================================================

suppressMessages({library(slingshot); library(ggplot2)})
cat("slingshot", as.character(packageVersion("slingshot")), "\n")
source("config.R")
h_path <- harmony_path
min_cells <- 20
root <- "stem cells"
run_name <- c(run1 = "T0-T2", run2 = "T3-T4")
day_pal <- c(T0 = "#c7e9b4", T1 = "#7fcdbb", T2 = "#41b6c4", T3 = "#225ea8", T4 = "#0c2c84")
stopifnot(!any(file.exists(file.path(h_path, paste0(c("CTT", "PAT"), "_harmony_slingshot.rds")))))

pts <- list(); curves <- list()
for (geno in c("CTT", "PAT")) {
  co <- read.csv(file.path(h_path, paste0(geno, "_harmony_coords.csv")))
  co <- co[co$embedding == "Harmony (run)", ]
  stopifnot(nrow(co) > 0, !any(duplicated(co$cell)), all(co$run %in% names(run_name)))
  cat("\n================", geno, ":", nrow(co), "cells ================\n")

  # groups: identity, split by run when present in both runs
  n <- table(co$type, co$run)
  both <- rownames(n)[n[, "run1"] >= min_cells & n[, "run2"] >= min_cells]
  # Unassigned is not an identity: it is never split and is left out below
  both <- setdiff(both, "Unassigned")
  co$group <- ifelse(co$type %in% both, paste0(co$type, " (", run_name[co$run], ")"), co$type)
  size <- table(co$group)
  keep_groups <- setdiff(names(size)[size >= min_cells], "Unassigned")
  cat("identities split by run:", paste(both, collapse = ", "), "\n")
  cat("left out:", paste(setdiff(names(size), keep_groups), collapse = ", "), "\n")
  stopifnot(root %in% keep_groups)
  sub <- co[co$group %in% keep_groups, ]
  print(table(group = sub$group, day = sub$day))

  u <- as.matrix(sub[, c("U1", "U2")]); rownames(u) <- sub$cell
  set.seed(101010)
  sds <- slingshot(u, clusterLabels = sub$group, start.clus = root)
  cat("\nlineages:\n"); print(slingLineages(sds))
  saveRDS(sds, file.path(h_path, paste0(geno, "_harmony_slingshot.rds")))

  ps <- slingPseudotime(sds)
  pt <- data.frame(cell = co$cell, genotype = geno, day = co$day, type = co$type,
                   group = co$group, U1 = co$U1, U2 = co$U2, pseudotime = NA_real_)
  i <- match(rownames(ps), pt$cell)
  pt$pseudotime[i] <- rowMeans(ps, na.rm = TRUE)
  write.csv(pt, file.path(h_path, paste0(geno, "_harmony_slingshot_pseudotime.csv")), row.names = FALSE)
  cat("\nmedian pseudotime per day (cells in the fit):\n")
  print(round(tapply(pt$pseudotime, pt$day, median, na.rm = TRUE), 1))

  # the curves are fitted on the UMAP itself, so they are drawn as they are
  cs <- slingCurves(sds)
  cu <- do.call(rbind, lapply(seq_along(cs), function(k) {
    s <- cs[[k]]$s[cs[[k]]$ord, ]
    data.frame(genotype = geno, lineage = paste0(geno, "_Lineage", k), x = s[, 1], y = s[, 2])
  }))
  write.csv(cu, file.path(h_path, paste0(geno, "_harmony_slingshot_curves.csv")), row.names = FALSE)
  pts[[geno]] <- pt; curves[[geno]] <- cu
  rm(co, sub, sds); invisible(gc())
}

pt <- do.call(rbind, pts); cu <- do.call(rbind, curves)
set.seed(101010)
pt <- pt[sample(nrow(pt)), ]
th <- theme_classic(base_size = 10) +
  theme(legend.text = element_text(size = 7), legend.title = element_text(size = 7),
        legend.key.width = unit(0.3, "cm"), strip.background = element_blank(),
        plot.subtitle = element_text(size = 8))

df <- pt[order(!is.na(pt$pseudotime)), ] # cells outside the fit first, in grey
p1 <- ggplot(df, aes(U1, U2, colour = pseudotime)) +
  geom_point(size = 0.15, alpha = 0.8) +
  geom_path(data = cu, aes(x, y, group = lineage), inherit.aes = FALSE, linewidth = 0.6) +
  facet_wrap(~ genotype, scales = "free") +
  scale_colour_viridis_c(name = "Pseudotime", na.value = "grey85") +
  labs(x = "UMAP 1", y = "UMAP 2", title = "Slingshot on the Harmony-corrected map, T0-T4",
       subtitle = "one map per genotype; groups: CellTypist identity, split by run when present in both; root: stem cells") + th
ggsave(file.path(h_path, "harmony_slingshot_UMAP_pseudotime.png"), p1, width = 9, height = 6, dpi = 200, bg = "white")

p2 <- ggplot(pt, aes(U1, U2, colour = day)) +
  geom_point(size = 0.15, alpha = 0.8) +
  geom_path(data = cu, aes(x, y, group = lineage), inherit.aes = FALSE, linewidth = 0.6, colour = "black") +
  facet_wrap(~ genotype, scales = "free") +
  scale_colour_manual(values = day_pal, name = NULL) +
  guides(colour = guide_legend(ncol = 1, override.aes = list(size = 2))) +
  labs(x = "UMAP 1", y = "UMAP 2", title = "Slingshot curves and timepoints, Harmony-corrected map",
       subtitle = "one map per genotype") + th
ggsave(file.path(h_path, "harmony_slingshot_UMAP_day.png"), p2, width = 9, height = 6, dpi = 200, bg = "white")
message("=== slingshot on the Harmony maps: done ===")
