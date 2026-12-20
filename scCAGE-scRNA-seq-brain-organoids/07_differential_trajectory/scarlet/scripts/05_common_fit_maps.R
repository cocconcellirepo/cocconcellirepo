# =============================================================================
# Maps of the common slingshot fit (02_common_fit.R), SCARLET identities, T0-T4
# Author: Gaia Cocconcelli
# Two panels CTT | PAT with the same curves and the same colour scale, since
# the fit is one. Colour: slingPseudotime on the lineage with the largest weight,
# as in 03_maps_per_genotype.R. Cells left out of the fit in grey.
# Run: Rscript 07_differential_trajectory/scarlet/scripts/05_common_fit_maps.R 0
#   (only T0 is drawn: from T1 the topologyTest rejects one common trajectory, so the
#   same curves on both genotypes would be misleading; any timepoint can still be given)
# Output: results/condiments/joint_T<t>/scarlet/T<t>_UMAP_A_slingshot_scarlet_rootstem.png
# =============================================================================

suppressMessages({library(SingleCellExperiment); library(slingshot)
                  library(ggplot2); library(patchwork)})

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
tps <- as.integer(commandArgs(trailingOnly = TRUE))
if (!length(tps)) tps <- 0:4
min_cells <- 20

for (tp in tps) {
  tp_out <- file.path(pt_path, paste0("joint_T", tp), "scarlet")
  f_out <- file.path(tp_out, paste0("T", tp, "_UMAP_A_slingshot_scarlet_rootstem.png"))
  sds <- readRDS(file.path(tp_out, paste0("T", tp, "_slingshot_joint_scarlet_rootstem.rds")))
  pst <- slingPseudotime(sds)
  lins <- slingLineages(sds)
  ends <- unique(vapply(lins, function(x) tail(x, 1), character(1)))
  root <- lins[[1]][1]

  sce <- readRDS(file.path(joint_path, paste0("joint_T", tp), paste0("T", tp, "_joint.rds")))
  um <- as.matrix(reducedDim(sce, "UMAP_A"))
  rm(sce); invisible(gc())
  # all cells of the day; cells left out of the fit (unassigned, identities below 20 cells) in grey
  pt <- data.frame(u1 = um[, 1], u2 = um[, 2], genotype = substr(rownames(um), 1, 3),
                   pseudotime = NA_real_, in_fit = FALSE)
  i <- match(rownames(pst), rownames(um)); stopifnot(!any(is.na(i)))
  pt$pseudotime[i] <- pt_main(sds); pt$in_fit[i] <- TRUE

  emb <- slingCurves(embedCurves(as.PseudotimeOrdering(sds), um[i, ]))
  curves <- do.call(rbind, lapply(seq_along(emb), function(k) {
    s <- emb[[k]]$s[emb[[k]]$ord, ]
    data.frame(lineage = paste0("Lineage", k), x = s[, 1], y = s[, 2])
  }))
  lim <- range(pt$pseudotime, na.rm = TRUE)

  panel <- function(g) {
    df <- pt[pt$genotype == g, ]
    set.seed(101010)
    df <- df[sample(nrow(df)), ]
    df <- df[order(df$in_fit), ] # cells left out (grey) first, so they stay below
    ggplot(df, aes(u1, u2, colour = pseudotime)) +
      geom_point(size = 0.25, alpha = 0.8) +
      geom_path(data = curves, aes(x, y, group = lineage), inherit.aes = FALSE, linewidth = 0.7) +
      scale_colour_viridis_c(name = "Pseudotime", limits = lim, na.value = "grey85") +
      coord_cartesian(xlim = range(pt$u1), ylim = range(pt$u2)) +
      labs(x = "UMAP_A 1", y = "UMAP_A 2",
           subtitle = paste0(g, " - n = ", format(sum(df$in_fit), big.mark = ","))) +
      theme_classic(base_size = 10) +
      theme(legend.text = element_text(size = 7), legend.title = element_text(size = 7),
            axis.title = element_text(size = 8), legend.key.width = unit(0.3, "cm"),
            plot.subtitle = element_text(size = 8, hjust = 0.5))
  }
  p <- (panel("CTT") | panel("PAT")) + plot_layout(guides = "collect") +
    plot_annotation(
      title = paste0("T", tp, " - slingshot on the SCARLET identities, common fit"),
      caption = paste0("root: ", root, "; ", length(lins), if (length(lins) == 1) " lineage" else " lineages",
                       ", curves end in ", paste(ends, collapse = ", "),
                       "\ncolour: slingPseudotime on the lineage with the largest weight",
                       "\none fit for CTT and PAT together: same curves and same colour scale on both panels",
                       "; grey: unassigned cells and identities below ", min_cells, " cells, left out of the fit"),
      theme = theme(plot.title = element_text(size = 12),
                    plot.caption = element_text(size = 7, hjust = 0)))
  ggsave(f_out, p, width = 9, height = 6, dpi = 200, bg = "white")
  cat("written", f_out, "\n")
}
