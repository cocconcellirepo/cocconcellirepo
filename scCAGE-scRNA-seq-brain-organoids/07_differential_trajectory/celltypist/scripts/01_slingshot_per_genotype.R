# =============================================================================
# Slingshot on the CellTypist identities, one fit per genotype, T0-T4
# Author: Gaia Cocconcelli
# Labels: CellTypist, the two retrained models with the stem-cell threshold 0.1
# (02_celltypeannotation/celltypist, T<t>_CellTypist_labels_2models_stemthr0.1.csv,
# column type); cells below the threshold are "Unassigned".
# Each genotype gets its own skeleton and curves: with the CellTypist labels the
# topologyTest of condiments rejects one common trajectory from T1 on (see the
# README of step 7). T0 is fitted in the
# same way, so that the five days follow the same rules.
# Rules: fit on the 50 PCs of the joint object of the day, curves only drawn on
# UMAP_A with embedCurves(); Unassigned cells and identities with fewer than 20 cells
# in that genotype left out; root = the earliest of stem cells >
# neuroectodermal-like cells > NSC with at least 20 cells, within each genotype;
# seed 101010.
# The pseudotime of two separate fits is not on the same scale (each curve has
# its own origin and length), so the two panels have their own colour scale.
# "test" fits a random subset of 1,500 cells per genotype.
# Run: Rscript 07_differential_trajectory/celltypist/scripts/01_slingshot_per_genotype.R 0 1 2 3 4
# Output, in results/condiments/joint_T<t>/celltypist_by_genotype/:
#   T<t>_slingshot_CTT_celltypist.rds, T<t>_slingshot_PAT_celltypist.rds   the two fits
#   T<t>_pseudotime_celltypist_by_genotype.csv   one row per cell
#   T<t>_curves_celltypist_by_genotype.csv       curves of both fits on UMAP_A
#   T<t>_lineages_celltypist_by_genotype.csv     lineages, end identity, cells per lineage
# =============================================================================

## ---- Step 0: setup ----
suppressMessages({library(SingleCellExperiment); library(slingshot)
                  library(ggplot2); library(patchwork)})
cat("slingshot", as.character(packageVersion("slingshot")), "\n")

source("config.R")
sc_path <- ct2_path
out_path <- cond_path
min_cells <- 20
genotypes <- c("CTT", "PAT")
root_order <- c("stem cells", "neuroectodermal-like cells", "NSC")

args <- commandArgs(trailingOnly = TRUE)
test <- "test" %in% args
tps <- as.integer(setdiff(args, "test"))
if (length(tps) == 0) tps <- 0:4
sub_dir <- if (test) "celltypist_by_genotype_test" else "celltypist_by_genotype"

for (tp in tps) {
  tp_out <- file.path(out_path, paste0("joint_T", tp), sub_dir)
  f_rds <- file.path(tp_out, paste0("T", tp, "_slingshot_", genotypes, "_celltypist.rds"))
  if (any(file.exists(f_rds))) stop("T", tp, ": fits already in ", tp_out, ", not overwritten")
  dir.create(tp_out, showWarnings = FALSE, recursive = TRUE)

  sce <- readRDS(file.path(joint_path, paste0("joint_T", tp), paste0("T", tp, "_joint.rds")))
  lab <- read.csv(file.path(sc_path, paste0("T", tp, "_CellTypist_labels_2models_stemthr0.1.csv"))); lab <- lab[match(colnames(sce), lab$barcode), ]; lab$cell <- lab$barcode; lab$label <- lab$type
  stopifnot(nrow(lab) == ncol(sce), all(lab$cell == colnames(sce)))
  sce$celltypist <- lab$label
  sce$genotype <- substr(as.character(sce$sample), 1, 3)
  stopifnot(all(sce$genotype %in% genotypes))
  if (test) {
    set.seed(101010)
    sce <- sce[, unlist(lapply(genotypes, function(g)
      sample(which(sce$genotype == g), min(1500, sum(sce$genotype == g)))))]
  }
  cat("\n################ T", tp, if (test) " (TEST)", " ################\n", sep = "")

  um <- as.matrix(reducedDim(sce, "UMAP_A"))
  pt <- data.frame(cell = colnames(sce), sample = sce$sample, genotype = sce$genotype,
                   identity = sce$celltypist, in_fit = FALSE, pseudotime = NA_real_,
                   u1 = um[, 1], u2 = um[, 2], stringsAsFactors = FALSE)
  curves <- list(); lin_info <- list(); roots <- character()

  ## ---- Step 1: one fit per genotype ----
  for (g in genotypes) {
    sce_g <- sce[, sce$genotype == g]
    n_type <- table(sce_g$celltypist[sce_g$celltypist != "Unassigned"])
    keep <- names(n_type)[n_type >= min_cells]
    root <- root_order[root_order %in% keep][1]
    if (is.na(root)) stop("T", tp, " ", g, ": no root identity reaches ", min_cells, " cells")
    roots[g] <- root
    cat("\n--- ", g, ": ", ncol(sce_g), " cells, root: ", root, "\nidentities in the fit:\n", sep = "")
    print(n_type[keep])
    cat("left out (< ", min_cells, " cells): ",
        paste(paste0(setdiff(names(n_type), keep), " (", n_type[setdiff(names(n_type), keep)], ")"),
              collapse = ", "), "\n", sep = "")

    sub <- sce_g[, sce_g$celltypist %in% keep]
    set.seed(101010)
    sub <- slingshot(sub, clusterLabels = sub$celltypist, reducedDim = "PCA", start.clus = root)
    sds <- SlingshotDataSet(sub)
    cat("lineages of", g, ":\n"); print(slingLineages(sds))
    saveRDS(sds, f_rds[match(g, genotypes)])

    i <- match(colnames(sub), pt$cell)
    pt$in_fit[i] <- TRUE
    # pseudotime averaged over the lineages with the weights normalised to sum 1
    # (with one lineage it is the pseudotime itself); the maps are coloured again
    # by 03_maps_per_genotype.R with slingPseudotime
    pt$pseudotime[i] <- slingAvgPseudotime(sds)

    # cells per lineage: slingBranchID (raw weight >= 1/L), cells on that lineage only
    br_id <- as.character(slingBranchID(sds))
    lins <- slingLineages(sds)
    lin_info[[g]] <- data.frame(day = paste0("T", tp), genotype = g, root = root,
      lineage = seq_along(lins),
      branch = unname(vapply(lins, paste, character(1), collapse = " > ")),
      end_identity = unname(vapply(lins, function(x) tail(x, 1), character(1))),
      cells_on_lineage = colSums(slingCurveWeights(sds) > 0),
      cells_only_this_lineage = vapply(seq_along(lins), function(k) sum(br_id == as.character(k)), 0L),
      curve_length = vapply(slingCurves(sds), function(cv) max(cv$lambda), 0))

    # curves drawn on UMAP_A (embedCurves, as in OSCA 10.2.3)
    emb <- slingCurves(embedCurves(sub, "UMAP_A"))
    curves[[g]] <- do.call(rbind, lapply(seq_along(emb), function(k) {
      s <- emb[[k]]$s[emb[[k]]$ord, ]
      data.frame(genotype = g, lineage = paste0(g, "_Lineage", k), x = s[, 1], y = s[, 2])
    }))
    rm(sce_g, sub); invisible(gc())
  }

  curves <- do.call(rbind, curves)
  lin_info <- do.call(rbind, lin_info)
  write.csv(curves, file.path(tp_out, paste0("T", tp, "_curves_celltypist_by_genotype.csv")), row.names = FALSE)
  write.csv(pt, file.path(tp_out, paste0("T", tp, "_pseudotime_celltypist_by_genotype.csv")), row.names = FALSE)
  write.csv(lin_info, file.path(tp_out, paste0("T", tp, "_lineages_celltypist_by_genotype.csv")), row.names = FALSE)
  cat("\nlineages:\n"); print(lin_info[, -1], row.names = FALSE)
  cat("\nmedian pseudotime per genotype and identity (within each fit only):\n")
  print(aggregate(pseudotime ~ genotype + identity, pt, median))

  ## ---- Step 2: the figure, each genotype with its own curves and colour scale ----
  panel <- function(g) {
    df <- pt[pt$genotype == g, ]
    set.seed(101010)
    df <- df[sample(nrow(df)), ]
    df <- df[order(df$in_fit), ] # cells left out (grey) first, so they stay below
    ends <- lin_info$end_identity[lin_info$genotype == g]
    ggplot(df, aes(u1, u2, colour = pseudotime)) +
      geom_point(size = 0.25, alpha = 0.8) +
      geom_path(data = curves[curves$genotype == g, ], aes(x, y, group = lineage),
                inherit.aes = FALSE, linewidth = 0.7) +
      scale_colour_viridis_c(name = paste("Pseudotime", g), na.value = "grey85") +
      coord_cartesian(xlim = range(pt$u1), ylim = range(pt$u2)) +
      labs(x = "UMAP_A 1", y = "UMAP_A 2",
           subtitle = paste0(g, " - root: ", roots[g], "; ", length(ends),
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
      title = paste0("T", tp, " - slingshot on the CellTypist identities, one fit per genotype"),
      caption = paste0(paste(ends_txt, collapse = "\n"),
                       "\ncolour: pseudotime averaged over the lineages with normalised weights (slingAvgPseudotime)",
                       "\nseparate fits, so the two colour scales are not comparable; grey: identities below ",
                       min_cells, " cells, left out of the fit"),
      theme = theme(plot.title = element_text(size = 12),
                    plot.caption = element_text(size = 7, hjust = 0)))
  ggsave(file.path(tp_out, paste0("T", tp, "_UMAP_A_slingshot_celltypist_by_genotype.png")),
         p, width = 9, height = 6, dpi = 200, bg = "white")
  message("=== T", tp, ": fits per genotype saved in ", tp_out, " ===")
  rm(sce, pt, curves); invisible(gc())
}
