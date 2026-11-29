# =============================================================================
# Slingshot, one trajectory per genotype, one timepoint at a time
# Author: Gaia Cocconcelli
# Each genotype gets its own skeleton and its own curves. These are the fits used
# wherever the topologyTest (02_common_fit_topologyTest.R) rejects a common
# trajectory, and the per-genotype maps of the README.
# The fits are fully independent: within each genotype, every identity with at
# least 20 cells enters the trajectory (Unassigned is always left out), so CTT and
# PAT can end up with different groups and a different number of branches. At T3
# mesenchymal-like cells are 1,585 in CTT and 0 in PAT, midbrain/hindbrain 2,662
# against 15: a shared skeleton would draw branches, for PAT, towards groups where
# PAT has no cells.
# Identities: CellTypist labels of the two retrained models (column `type`):
# stem cells, neuroectodermal-like cells and NSC at T0-T2, eight classes at T3-T4.
# Root, fixed by us: stem cells at T0-T2, the origin of the differentiation. At T3
# there are fewer than 20 stem cells and at T4 none, so the root is NSC, the most
# represented identity at both timepoints and in both genotypes.
# The curve is fitted on the 50 PCs of the joint object, as in OSCA.advanced
# (slingshot section), and only drawn on UMAP_A and on the t-SNE with
# embedCurves(), because UMAP and t-SNE distort the distances between groups.
# If a genotype has more than one lineage, the pseudotime of a cell is the mean
# over its lineages (rowMeans, as in OSCA); this value is used only for the maps.
# Pseudotime from two separate fits is not directly comparable between genotypes:
# each curve has its own length. The comparison is done in scripts 03-05.
# Run from the project folder, timepoints as arguments:
#   Rscript 07_differential_trajectory/scripts/01_slingshot_per_genotype.R 0 1 2 3 4
# Output, in results/condiments/joint_T<t>/ :
#   T<t>_pseudotime_per_genotype.csv   one row per cell: genotype, identity,
#                                      pseudotime, UMAP_A and t-SNE coordinates
#   T<t>_curves_per_genotype.csv       curves of both genotypes on UMAP_A and t-SNE
#   T<t>_slingshot_CTT.rds, T<t>_slingshot_PAT.rds
#   T<t>_slingshot_per_genotype_UMAP_A.png
# =============================================================================

## ---- Step 0: setup ----
suppressMessages({library(SingleCellExperiment); library(slingshot); library(ggplot2)})

source("config.R")
min_cells <- 20
genotypes <- c("CTT", "PAT")

args <- commandArgs(trailingOnly = TRUE)
tps <- as.integer(args)
if (length(tps) == 0) tps <- 0:4

for (tp in tps) {
  tp_out <- file.path(cond_path, paste0("joint_T", tp))
  dir.create(tp_out, showWarnings = FALSE, recursive = TRUE)

  sce <- readRDS(file.path(joint_path, paste0("joint_T", tp), paste0("T", tp, "_joint.rds")))
  ct <- read.csv(file.path(ct2_path, paste0("T", tp, "_CellTypist_labels_2models_stemthr0.1.csv")))
  # the export wrote one row per cell, in the order of the joint object
  stopifnot(nrow(ct) == ncol(sce), all(ct$cell_index == seq_len(ncol(sce))),
            all(ct$barcode == colnames(sce)))
  ts <- readRDS(file.path(tsne_path, paste0("joint_T", tp), paste0("T", tp, "_tSNE.rds")))
  stopifnot(identical(ts$cell, colnames(sce)))
  reducedDim(sce, "TSNE") <- as.matrix(ts[, c("tsne1", "tsne2")])
  sce$celltypist <- ct$type
  sce$genotype <- substr(as.character(sce$sample), 1, 3)
  stopifnot(all(sce$genotype %in% genotypes))

  root <- if (tp <= 2) "stem cells" else "NSC"
  cat("\n################ T", tp, " (root: ", root, ") ################\n", sep = "")

  pt <- data.frame(cell = colnames(sce), sample = sce$sample, genotype = sce$genotype,
                   celltypist = sce$celltypist, traj = NA_character_,
                   pseudotime = NA_real_,
                   u1 = reducedDim(sce, "UMAP_A")[, 1], u2 = reducedDim(sce, "UMAP_A")[, 2],
                   tsne1 = ts$tsne1, tsne2 = ts$tsne2, stringsAsFactors = FALSE)
  curves <- list()

  ## ---- Step 1: one fit per genotype ----
  for (g in genotypes) {
    sce_g <- sce[, sce$genotype == g]
    n_type <- table(sce_g$celltypist)
    keep <- setdiff(names(n_type)[n_type >= min_cells], "Unassigned")
    cat("\n--- ", g, ": ", ncol(sce_g), " cells, identities in the trajectory:\n", sep = "")
    print(n_type[keep])
    cat("left out:", paste(setdiff(names(n_type), keep), collapse = ", "), "\n")
    # the root must be one of the groups kept, otherwise slingshot has no start
    if (!root %in% keep) stop("T", tp, " ", g, ": the root '", root,
                              "' has fewer than ", min_cells, " cells, choose another one")

    sub <- sce_g[, sce_g$celltypist %in% keep]
    set.seed(101010)
    sub <- slingshot(sub, clusterLabels = sub$celltypist, reducedDim = "PCA", start.clus = root)
    sds <- SlingshotDataSet(sub)
    cat("lineages found in", g, ":\n"); print(slingLineages(sds))
    saveRDS(sds, file.path(tp_out, paste0("T", tp, "_slingshot_", g, ".rds")))

    i <- match(colnames(sub), pt$cell)
    pt$traj[i] <- sub$celltypist
    pt$pseudotime[i] <- rowMeans(slingPseudotime(sub), na.rm = TRUE)

    # curves drawn on UMAP_A and on the t-SNE (embedCurves, as in OSCA)
    curve_df <- function(dr) {
      emb <- slingCurves(embedCurves(sub, dr))
      do.call(rbind, lapply(seq_along(emb), function(k) {
        s <- emb[[k]]$s[emb[[k]]$ord, ]
        data.frame(basis = dr, genotype = g, sample = paste0(g, tp),
                   lineage = paste0(g, "_Lineage", k), x = s[, 1], y = s[, 2])
      }))
    }
    curves[[g]] <- rbind(curve_df("UMAP_A"), curve_df("TSNE"))
    rm(sce_g, sub); invisible(gc())
  }

  curves <- do.call(rbind, curves)
  write.csv(curves, file.path(tp_out, paste0("T", tp, "_curves_per_genotype.csv")), row.names = FALSE)
  write.csv(pt, file.path(tp_out, paste0("T", tp, "_pseudotime_per_genotype.csv")), row.names = FALSE)
  cat("\nmedian pseudotime per genotype and identity:\n")
  print(aggregate(pseudotime ~ genotype + traj, pt, median))

  ## ---- Step 2: map, each genotype with its own curves ----
  set.seed(101010)
  df <- pt[sample(nrow(pt)), ]
  df <- df[order(!is.na(df$pseudotime)), ] # grey cells first, so they stay below
  cu <- curves[curves$basis == "UMAP_A", ]
  p <- ggplot(df, aes(u1, u2, colour = pseudotime)) +
    geom_point(size = 0.25, alpha = 0.8) +
    facet_wrap(~ sample) +
    geom_path(data = cu, aes(x, y, group = lineage), inherit.aes = FALSE, linewidth = 0.7) +
    scale_colour_viridis_c(name = "Pseudotime", na.value = "grey85") +
    labs(x = "UMAP_A 1", y = "UMAP_A 2",
         title = paste0("T", tp, " - slingshot pseudotime, one trajectory per genotype"),
         subtitle = paste0("CellTypist labels of the retrained models, root: ", root)) +
    theme_classic(base_size = 10) +
    theme(legend.text = element_text(size = 7), legend.title = element_text(size = 7),
          legend.key.width = unit(0.3, "cm"), strip.background = element_blank(),
          plot.subtitle = element_text(size = 8))
  ggsave(file.path(tp_out, paste0("T", tp, "_slingshot_per_genotype_UMAP_A.png")),
         p, width = 9, height = 6, dpi = 200, bg = "white")
  message("=== T", tp, ": fits per genotype saved ===")
  rm(sce, pt, curves); invisible(gc())
}
