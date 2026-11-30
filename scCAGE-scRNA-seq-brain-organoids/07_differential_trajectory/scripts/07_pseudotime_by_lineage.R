# =============================================================================
# Pseudotime maps, one panel per lineage
# Author: Gaia Cocconcelli
# Why. In the first figures each cell was coloured by the mean of its pseudotime
# over all the lineages (rowMeans, as in OSCA). With one lineage that is exact,
# but at T3 and T4 slingshot finds three to five of them and, as always in
# slingshot, a cell gets a pseudotime on every branch it belongs to before the
# bifurcation: at T4 each of the five CTT curves claims between 8,509 and 10,328
# of the 13,330 cells. Averaging mixes curves of different length (the maxima at
# T4 CTT range from 62.6 to 96.9), so the colours match none of the curves drawn
# on top and the map looks tangled.
# Here each panel shows one lineage: the colour is the pseudotime of that
# lineage and the only curve drawn is that lineage's own. Cells that the lineage
# does not reach (NA) are grey, so the panel also shows which cells the branch
# actually describes.
# A second thing to keep in mind when reading these maps: the curves are fitted
# on the 50 PCs and only projected onto UMAP_A with embedCurves(), as in
# OSCA.advanced 10.2.3. A curve that is straight in 50 dimensions can fold onto
# itself in two, which is why a single lineage can look like two branches
# meeting - PAT3, which has exactly one lineage, is the clearest example.
# Nothing is refitted: the script only reads the objects saved by
# 01_slingshot_per_genotype.R.
# Run from the project folder, one timepoint per argument:
#   Rscript 07_differential_trajectory/scripts/07_pseudotime_by_lineage.R 3 4
# Output, in results/condiments/joint_T<t>/ :
#   T<t>_pseudotime_by_lineage_<genotype>.png
#   T<t>_lineage_summary.csv  cells per lineage, range, identities crossed
# =============================================================================

suppressMessages({library(slingshot); library(ggplot2)})

source("config.R")
genotypes <- c("CTT", "PAT")

args <- commandArgs(trailingOnly = TRUE)
tps <- as.integer(args)
if (length(tps) == 0) tps <- 0:4

for (tp in tps) {
  tp_dir <- file.path(cond_path, paste0("joint_T", tp))
  pt <- read.csv(file.path(tp_dir, paste0("T", tp, "_pseudotime_per_genotype.csv")))
  curves <- read.csv(file.path(tp_dir, paste0("T", tp, "_curves_per_genotype.csv")))
  summ <- list()

  for (g in genotypes) {
    f <- file.path(tp_dir, paste0("T", tp, "_slingshot_", g, ".rds"))
    if (!file.exists(f)) { cat("T", tp, g, ": fit not found, skipped\n"); next }
    sds <- readRDS(f)
    pst <- slingPseudotime(sds)
    lin <- slingLineages(sds)
    cat("\n=== T", tp, " ", g, ": ", ncol(pst), " lineage(s)\n", sep = "")

    # one row per cell and per lineage, so each panel keeps its own pseudotime
    df <- do.call(rbind, lapply(seq_len(ncol(pst)), function(k) {
      i <- match(rownames(pst), pt$cell)
      data.frame(lineage = paste0("Lineage", k), u1 = pt$u1[i], u2 = pt$u2[i],
                 pseudotime = pst[, k])
    }))
    # the cells of the genotype that no lineage reaches, drawn grey in every panel
    bg <- pt[pt$genotype == g, c("u1", "u2")]

    cu <- curves[curves$basis == "UMAP_A" & curves$genotype == g, ]
    cu$lineage <- sub(paste0("^", g, "_"), "", cu$lineage)

    p <- ggplot(df, aes(u1, u2)) +
      geom_point(data = bg, colour = "grey88", size = 0.2) +
      geom_point(aes(colour = pseudotime), size = 0.25, alpha = 0.85, na.rm = FALSE) +
      geom_path(data = cu, aes(x, y), inherit.aes = FALSE, linewidth = 0.7) +
      facet_wrap(~ lineage) +
      scale_colour_viridis_c(name = "Pseudotime", na.value = "grey88") +
      labs(x = "UMAP_A 1", y = "UMAP_A 2",
           title = paste0("T", tp, " ", g, " - pseudotime of each lineage separately"),
           subtitle = "grey: cells the lineage does not reach; curves fitted on 50 PCs, projected on UMAP") +
      theme_classic(base_size = 10) +
      theme(legend.text = element_text(size = 7), legend.title = element_text(size = 7),
            legend.key.width = unit(0.3, "cm"), strip.background = element_blank(),
            plot.subtitle = element_text(size = 8))
    ggsave(file.path(tp_dir, paste0("T", tp, "_pseudotime_by_lineage_", g, ".png")),
           p, width = 9, height = 6, dpi = 200, bg = "white")

    summ[[g]] <- data.frame(
      timepoint = paste0("T", tp), genotype = g,
      lineage = paste0("Lineage", seq_len(ncol(pst))),
      cells_on_lineage = colSums(!is.na(pst)),
      pst_min = round(apply(pst, 2, min, na.rm = TRUE), 1),
      pst_max = round(apply(pst, 2, max, na.rm = TRUE), 1),
      identities = vapply(lin, paste, character(1), collapse = " > "))
    print(summ[[g]], row.names = FALSE)
    rm(sds); invisible(gc())
  }
  if (length(summ)) {
    out <- do.call(rbind, summ); rownames(out) <- NULL
    write.csv(out, file.path(tp_dir, paste0("T", tp, "_lineage_summary.csv")), row.names = FALSE)
  }
  message("=== T", tp, ": per-lineage figures saved ===")
}
