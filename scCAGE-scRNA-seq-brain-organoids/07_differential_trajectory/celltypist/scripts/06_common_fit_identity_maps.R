# =============================================================================
# CellTypist identities on UMAP_A with the curves of the common slingshot fit, T0-T4
# Author: Gaia Cocconcelli
# One panel per sample, colour = identity, the curves of 02_common_fit.R drawn on
# top with embedCurves(), to see where each lineage starts and ends. Open circle
# = start of the curves (root side); numbers = end of each lineage, listed in
# the caption.
# Run: Rscript 07_differential_trajectory/celltypist/scripts/06_common_fit_identity_maps.R 0
#   (only T0 is drawn: from T1 the topologyTest rejects one common trajectory, so the
#   same curves on both genotypes would be misleading; any timepoint can still be given)
# Output: results/condiments/joint_T<t>/celltypist/T<t>_UMAP_A_CellTypist_common_fit_rootstem.png
# =============================================================================

suppressMessages({library(SingleCellExperiment); library(slingshot); library(ggplot2)})
source("config.R")
pt_path <- cond_path
sc_path <- ct2_path
tps <- as.integer(commandArgs(trailingOnly = TRUE))
if (!length(tps)) tps <- 0:4

# colours of 02_celltypeannotation/celltypist/scripts/03_celltypist_plots.R, the same as in the SCARLET figures
pal <- c("stem cells" = "#1f77b4", "neuroectodermal-like cells" = "#2ca02c",
         "NSC" = "#d62728", "radial glia" = "#0000CD",
         "midbrain/hindbrain" = "#E68FAC", "G2M/S NPCs" = "#654522",
         "mesenchymal-like cells" = "#8DB600",
         "ventral progenitors and neurons" = "#4B0082", "Unassigned" = "grey80")

for (tp in tps) {
  tp_out <- file.path(pt_path, paste0("joint_T", tp), "celltypist")
  f_out <- file.path(tp_out, paste0("T", tp, "_UMAP_A_CellTypist_common_fit_rootstem.png"))
  if (file.exists(f_out)) stop(f_out, " already exists, not overwritten")
  sds <- readRDS(file.path(tp_out, paste0("T", tp, "_slingshot_joint_celltypist_rootstem.rds")))
  pst <- slingPseudotime(sds)
  lins <- slingLineages(sds)
  ends <- vapply(lins, function(x) tail(x, 1), character(1))
  len <- apply(pst, 2, max, na.rm = TRUE)

  sce <- readRDS(file.path(joint_path, paste0("joint_T", tp), paste0("T", tp, "_joint.rds")))
  lab <- read.csv(file.path(sc_path, paste0("T", tp, "_CellTypist_labels_2models_stemthr0.1.csv"))); lab <- lab[match(colnames(sce), lab$barcode), ]; lab$cell <- lab$barcode; lab$label <- lab$type
  um <- as.matrix(reducedDim(sce, "UMAP_A"))
  i <- match(colnames(sce), lab$cell); stopifnot(!anyNA(i))
  df <- data.frame(u1 = um[, 1], u2 = um[, 2], sample = sce$sample,
                   call = factor(lab$label[i], levels = names(pal)[names(pal) %in% lab$label]))
  rm(sce); invisible(gc())

  j <- match(rownames(pst), rownames(um)); stopifnot(!anyNA(j))
  emb <- slingCurves(embedCurves(as.PseudotimeOrdering(sds), um[j, ]))
  curves <- do.call(rbind, lapply(seq_along(emb), function(k) {
    s <- emb[[k]]$s[emb[[k]]$ord, ]
    data.frame(lineage = k, x = s[, 1], y = s[, 2])
  }))
  starts <- do.call(rbind, lapply(seq_along(emb), function(k) curves[curves$lineage == k, ][1, ]))
  stops <- do.call(rbind, lapply(seq_along(emb), function(k) tail(curves[curves$lineage == k, ], 1)))
  # same curves in both panels
  samples <- levels(factor(df$sample))
  rep_s <- function(d) do.call(rbind, lapply(samples, function(s) cbind(d, sample = s)))

  set.seed(101010)
  df <- df[sample(nrow(df)), ]
  p <- ggplot(df, aes(u1, u2, colour = call)) +
    geom_point(size = 0.25, alpha = 0.8) +
    geom_path(data = rep_s(curves), aes(x, y, group = lineage), inherit.aes = FALSE,
              linewidth = 0.7, colour = "black") +
    geom_point(data = rep_s(starts[1, ]), aes(x, y), inherit.aes = FALSE,
               shape = 21, size = 3, stroke = 0.9, colour = "black", fill = "white") +
    geom_label(data = rep_s(stops), aes(x, y, label = lineage), inherit.aes = FALSE,
               size = 2.6, label.padding = unit(0.12, "lines"), label.size = 0.3) +
    facet_wrap(~ sample) +
    scale_colour_manual(values = pal, name = NULL) +
    guides(colour = guide_legend(ncol = 1, override.aes = list(size = 1.5, alpha = 1))) +
    labs(x = "UMAP_A 1", y = "UMAP_A 2",
         title = paste0("T", tp, " - CellTypist identities and the common slingshot fit"),
         caption = paste0("open circle: start of the curves (root: ", lins[[1]][1], "); numbers: end of each lineage\n",
                          paste0(seq_along(lins), " = ", vapply(lins, paste, character(1), collapse = " > "),
                                 " (length ", round(len, 1), ")", collapse = "\n"))) +
    theme_classic(base_size = 10) +
    theme(legend.text = element_text(size = 7), legend.key.size = unit(0.35, "cm"),
          plot.caption = element_text(size = 7, hjust = 0))
  ggsave(f_out, p, width = 9, height = 6, dpi = 200, bg = "white")
  cat("written", f_out, "\n")
}
