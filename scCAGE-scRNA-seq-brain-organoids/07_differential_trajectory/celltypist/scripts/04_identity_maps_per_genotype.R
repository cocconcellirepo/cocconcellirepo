# =============================================================================
# CellTypist identities on UMAP_A with the curves of the fits per genotype, T1-T4
# Author: Gaia Cocconcelli
# One panel per sample, colour = identity; each panel carries the curves of the
# fit of its own genotype (01_slingshot_per_genotype.R), so the branches are the
# ones slingshot found in that genotype and can differ between CTT and PAT.
# Open circle = start of the curves (root side); numbers = end of each lineage,
# listed in the caption.
# Run: Rscript 07_differential_trajectory/celltypist/scripts/04_identity_maps_per_genotype.R 1 2 3 4
# Output: results/condiments/joint_T<t>/celltypist_by_genotype/T<t>_UMAP_A_CellTypist_by_genotype.png
# =============================================================================

suppressMessages({library(SingleCellExperiment); library(slingshot); library(ggplot2)})
source("config.R")
pt_path <- cond_path
sc_path <- ct2_path
tps <- as.integer(commandArgs(trailingOnly = TRUE))
if (!length(tps)) tps <- 1:4

# colours of 02_celltypeannotation/celltypist/scripts/03_celltypist_plots.R, the same as in the SCARLET figures
pal <- c("stem cells" = "#1f77b4", "neuroectodermal-like cells" = "#2ca02c",
         "NSC" = "#d62728", "radial glia" = "#0000CD",
         "midbrain/hindbrain" = "#E68FAC", "G2M/S NPCs" = "#654522",
         "mesenchymal-like cells" = "#8DB600",
         "ventral progenitors and neurons" = "#4B0082", "Unassigned" = "grey80")

for (tp in tps) {
  tp_out <- file.path(pt_path, paste0("joint_T", tp), "celltypist_by_genotype")
  f_out <- file.path(tp_out, paste0("T", tp, "_UMAP_A_CellTypist_by_genotype.png"))
  if (file.exists(f_out)) stop(f_out, " already exists, not overwritten")

  sce <- readRDS(file.path(joint_path, paste0("joint_T", tp), paste0("T", tp, "_joint.rds")))
  lab <- read.csv(file.path(sc_path, paste0("T", tp, "_CellTypist_labels_2models_stemthr0.1.csv"))); lab <- lab[match(colnames(sce), lab$barcode), ]; lab$cell <- lab$barcode; lab$label <- lab$type
  um <- as.matrix(reducedDim(sce, "UMAP_A"))
  i <- match(colnames(sce), lab$cell); stopifnot(!anyNA(i))
  df <- data.frame(u1 = um[, 1], u2 = um[, 2], sample = as.character(sce$sample), genotype = substr(colnames(sce), 1, 3),
                   call = factor(lab$label[i], levels = names(pal)[names(pal) %in% lab$label]))
  rm(sce); invisible(gc())
  smp <- tapply(df$sample, df$genotype, function(x) x[1])

  curves <- list(); starts <- list(); stops <- list(); cap <- c()
  for (g in c("CTT", "PAT")) {
    x <- readRDS(file.path(tp_out, paste0("T", tp, "_slingshot_", g, "_celltypist.rds")))
    if (is(x, "SlingshotDataSet")) x <- as.PseudotimeOrdering(x)
    pst <- slingPseudotime(x)
    j <- match(rownames(pst), rownames(um)); stopifnot(!anyNA(j))
    lins <- slingLineages(x)
    emb <- slingCurves(embedCurves(x, um[j, ]))
    cu <- do.call(rbind, lapply(seq_along(emb), function(k) {
      s <- emb[[k]]$s[emb[[k]]$ord, ]
      data.frame(sample = smp[g], lineage = paste(g, k), num = k, x = s[, 1], y = s[, 2])
    }))
    curves[[g]] <- cu
    starts[[g]] <- cu[1, ]
    stops[[g]] <- do.call(rbind, lapply(unique(cu$lineage), function(l) tail(cu[cu$lineage == l, ], 1)))
    len <- apply(pst, 2, max, na.rm = TRUE)
    cap <- c(cap, paste0(g, " (root: ", lins[[1]][1], "): ",
                         paste0(seq_along(lins), " = ", vapply(lins, function(l) tail(l, 1), character(1)),
                                " (length ", round(len, 1), ")", collapse = "; ")))
  }
  curves <- do.call(rbind, curves); starts <- do.call(rbind, starts); stops <- do.call(rbind, stops)

  set.seed(101010)
  df <- df[sample(nrow(df)), ]
  p <- ggplot(df, aes(u1, u2, colour = call)) +
    geom_point(size = 0.25, alpha = 0.8) +
    geom_path(data = curves, aes(x, y, group = lineage), inherit.aes = FALSE,
              linewidth = 0.7, colour = "black") +
    geom_point(data = starts, aes(x, y), inherit.aes = FALSE,
               shape = 21, size = 3, stroke = 0.9, colour = "black", fill = "white") +
    geom_label(data = stops, aes(x, y, label = num), inherit.aes = FALSE,
               size = 2.6, label.padding = unit(0.12, "lines")) +
    facet_wrap(~ sample) +
    scale_colour_manual(values = pal, name = NULL) +
    guides(colour = guide_legend(ncol = 1, override.aes = list(size = 1.5, alpha = 1))) +
    labs(x = "UMAP_A 1", y = "UMAP_A 2",
         title = paste0("T", tp, " - CellTypist identities, one slingshot fit per genotype"),
         caption = paste0("open circle: start of the curves; numbers: end of each lineage (curve lengths in PC units)\n",
                          paste(strwrap(cap, width = 150, exdent = 4), collapse = "\n"))) +
    theme_classic(base_size = 10) +
    theme(legend.text = element_text(size = 7), legend.key.size = unit(0.35, "cm"),
          plot.caption = element_text(size = 7, hjust = 0))
  ggsave(f_out, p, width = 9, height = 6, dpi = 200, bg = "white")
  cat("written", f_out, "\n")
}
