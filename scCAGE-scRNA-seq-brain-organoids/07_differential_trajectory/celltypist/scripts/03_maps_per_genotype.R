# =============================================================================
# Maps of the fits per genotype (01_slingshot_per_genotype.R), CellTypist identities
# Author: Gaia Cocconcelli
# Colour: slingPseudotime of each cell on the lineage where it has the largest
# normalised weight (slingCurveWeights, as.probs = TRUE), the pseudotime of
# slingshot itself. Before the split the lineages give the same value; with one
# lineage it is the pseudotime itself. Curves: the embedCurves() curves saved by
# 01_slingshot_per_genotype.R. Cells left out of the fits in grey.
# Run: Rscript 07_differential_trajectory/celltypist/scripts/03_maps_per_genotype.R
# Output: results/condiments/joint_T<t>/celltypist_by_genotype/T<t>_UMAP_A_slingshot_celltypist_by_genotype.png
# =============================================================================

suppressMessages({library(slingshot); library(ggplot2); library(patchwork)})
source("config.R")
pt_path <- cond_path
labs_run <- "celltypist"
genotypes <- c("CTT", "PAT")
min_cells <- 20
lab_name <- c(celltypist = "CellTypist")

pt_main <- function(x) {
  P <- slingPseudotime(x, na = FALSE); W <- slingCurveWeights(x, as.probs = TRUE)
  setNames(P[cbind(seq_len(nrow(P)), max.col(W, ties.method = "first"))], rownames(P))
}

for (lb in labs_run) for (tp in 0:4) {
  tp_out <- file.path(pt_path, paste0("joint_T", tp), paste0(lb, "_by_genotype"))
  pt <- read.csv(file.path(tp_out, paste0("T", tp, "_pseudotime_", lb, "_by_genotype.csv")))
  curves <- read.csv(file.path(tp_out, paste0("T", tp, "_curves_", lb, "_by_genotype.csv")))
  lin_info <- read.csv(file.path(tp_out, paste0("T", tp, "_lineages_", lb, "_by_genotype.csv")))
  pt$pseudotime <- NA_real_
  for (g in genotypes) {
    sds <- readRDS(file.path(tp_out, paste0("T", tp, "_slingshot_", g, "_", lb, ".rds")))
    v <- pt_main(sds)
    i <- match(names(v), pt$cell); stopifnot(!any(is.na(i)), all(pt$in_fit[i]))
    pt$pseudotime[i] <- v
  }
  stopifnot(sum(!is.na(pt$pseudotime)) == sum(pt$in_fit))

  panel <- function(g) {
    df <- pt[pt$genotype == g, ]
    set.seed(101010)
    df <- df[sample(nrow(df)), ]
    df <- df[order(df$in_fit), ] # cells left out (grey) first, so they stay below
    ends <- lin_info$end_identity[lin_info$genotype == g]
    root <- lin_info$root[lin_info$genotype == g][1]
    ggplot(df, aes(u1, u2, colour = pseudotime)) +
      geom_point(size = 0.25, alpha = 0.8) +
      geom_path(data = curves[curves$genotype == g, ], aes(x, y, group = lineage),
                inherit.aes = FALSE, linewidth = 0.7) +
      scale_colour_viridis_c(name = paste("Pseudotime", g), na.value = "grey85") +
      coord_cartesian(xlim = range(pt$u1), ylim = range(pt$u2)) +
      labs(x = "UMAP_A 1", y = "UMAP_A 2",
           subtitle = paste0(g, " - root: ", root, "; ", length(ends),
                             if (length(ends) == 1) " lineage" else " lineages")) +
      theme_classic(base_size = 10) +
      theme(legend.text = element_text(size = 7), legend.title = element_text(size = 7),
            axis.title = element_text(size = 8), legend.key.width = unit(0.3, "cm"),
            plot.subtitle = element_text(size = 8, hjust = 0.5))
  }
  ends_txt <- vapply(genotypes, function(g)
    paste0(g, " curves end in ", paste(unique(lin_info$end_identity[lin_info$genotype == g]),
                                       collapse = ", ")), character(1))
  p <- (panel("CTT") | panel("PAT")) +
    plot_annotation(
      title = paste0("T", tp, " - slingshot on the ", lab_name[lb], " identities, one fit per genotype"),
      caption = paste0(paste(ends_txt, collapse = "\n"),
                       "\ncolour: slingPseudotime on the lineage with the largest weight",
                       "\nseparate fits, so the two colour scales are not comparable; grey: ",
                       "Unassigned cells and ",
                       "identities below ", min_cells, " cells, left out of the fit"),
      theme = theme(plot.title = element_text(size = 12),
                    plot.caption = element_text(size = 7, hjust = 0)))
  f <- file.path(tp_out, paste0("T", tp, "_UMAP_A_slingshot_", lb, "_by_genotype.png"))
  ggsave(f, p, width = 9, height = 6, dpi = 200, bg = "white")
  cat("written", f, "\n")
}
