# =============================================================================
# CellTypist cell types on the shared UMAP_A (CTT | PAT) and composition, T0-T4
# Author: Gaia Cocconcelli
# Labels from 02_celltypist_annotation.py, one model per sampling window:
# T0-T2: model pre1M (Kanton stages before 1 month), 3 cell types - stem cells,
#        neuroectodermal-like cells, NSC
# T3-T4: model early1M (Kanton stages up to 1 month), 8 cell types
# Final label (column "type"): best match, Unassigned when no type reaches 0.5
# (the prob match column written by CellTypist). At T0-T2 the stem threshold
# thr = 0.1 is applied on top: a cell is "stem cells" when its probability for
# that class is >= thr, even if another type is higher (Unassigned cells too).
# No new embedding: every cell keeps its UMAP_A coordinates (T<t>_joint.rds, only read).
# Output: results/celltypist/labels_2models/
#   T<t>_CellTypist_labels_2models_<tag>.csv
#   T<t>_shared_UMAP_A_CellTypist_2models_<tag>.png (+ _overlay, CTT and PAT in one panel)
#   Composition_10samples_CellTypist_2models_<tag>.png
# =============================================================================

suppressMessages({library(SingleCellExperiment); library(ggplot2)})

source("config.R")
out_path <- file.path(ct_path, "labels_2models")
dir.create(out_path, showWarnings = FALSE, recursive = TRUE)
samp_lev <- paste0(c("CTT", "PAT"), rep(0:4, each = 2))

thr <- 0.1 # stem threshold, T0-T2 only
tag <- paste0("stemthr", thr)

# which model labelled each timepoint
model_of <- function(tp) if (tp <= 2) "pre1M" else "early1M"

# one colour per cell type, the same in every figure; at T0-T2 only the first
# three plus Unassigned appear
pal <- c("stem cells" = "#1f77b4", "neuroectodermal-like cells" = "#2ca02c",
         "NSC" = "#d62728", "radial glia" = "#0000CD",
         "midbrain/hindbrain" = "#E68FAC", "G2M/S NPCs" = "#654522",
         "mesenchymal-like cells" = "#8DB600",
         "ventral progenitors and neurons" = "#4B0082", "Unassigned" = "grey80")

# CellTypist output of one timepoint, checked against the joint object
read_ct <- function(tp, sce) {
  mdl <- model_of(tp)
  p <- file.path(ct_path, mdl)
  ct <- read.csv(file.path(p, paste0("T", tp, "_CellTypist_Cluster_labels_", mdl, ".csv")))
  pr <- read.csv(file.path(p, paste0("T", tp, "_CellTypist_Cluster_probabilities_", mdl, ".csv")),
                 row.names = 1, check.names = FALSE)
  stopifnot(nrow(pr) == nrow(ct), all(rownames(pr) == as.character(ct$cell_index)))
  # the export wrote one row per cell, in the order of the joint object
  stopifnot(nrow(ct) == ncol(sce), all(ct$cell_index == seq_len(ncol(sce))),
            all(ct$sample == as.character(sce$sample)))
  stopifnot("stem cells" %in% colnames(pr))
  ct$p_stem <- round(pr[, "stem cells"], 3)
  ct
}

# shared UMAP_A, one panel per sample on the same axes; the same map is also
# saved with CTT and PAT in one panel (file name + "_overlay")
plot_map <- function(sce, type, title, file) {
  lab <- factor(type, levels = names(pal)[names(pal) %in% type])
  df <- data.frame(u1 = reducedDim(sce, "UMAP_A")[, 1],
                   u2 = reducedDim(sce, "UMAP_A")[, 2],
                   sample = sce$sample, type = lab)
  set.seed(101010)
  df <- df[sample(nrow(df)), ] # random plotting order, so no group is always on top
  p <- ggplot(df, aes(u1, u2, colour = type)) +
    geom_point(size = 0.25, alpha = 0.8) + facet_wrap(~ sample) +
    scale_colour_manual(values = pal, name = NULL) +
    guides(colour = guide_legend(ncol = 1, override.aes = list(size = 1.5, alpha = 1))) +
    labs(x = "UMAP_A 1", y = "UMAP_A 2", title = title) +
    theme_classic(base_size = 10) +
    theme(legend.text = element_text(size = 7), legend.key.size = unit(0.35, "cm"))
  ggsave(file, p, width = 9, height = 6, dpi = 200, bg = "white")
  ggsave(sub("\\.png$", "_overlay.png", file), p + facet_null(),
         width = 9, height = 6, dpi = 200, bg = "white")
}

all_labels <- list() # sample + type of every cell, for the composition

for (tp in 0:4) {
  sce <- readRDS(file.path(joint_path, paste0("joint_T", tp), paste0("T", tp, "_joint.rds")))
  ct <- read_ct(tp, sce)

  # Unassigned is the same rule at every timepoint; at T0-T2 the stem
  # threshold is applied on top of it
  ct$type <- ifelse(ct$CellTypist_probmatch == "Unassigned", "Unassigned", ct$CellTypist)
  if (tp <= 2) ct$type <- ifelse(ct$p_stem >= thr, "stem cells", ct$type)
  stopifnot(all(ct$type %in% names(pal)))

  write.csv(ct, file.path(out_path, paste0("T", tp, "_CellTypist_labels_2models_", tag, ".csv")),
            row.names = FALSE)
  print(table(type = factor(ct$type, levels = names(pal)), sample = sce$sample))

  ref_txt <- if (tp <= 2) "reference before 1 month" else "reference up to 1 month"
  plot_map(sce, ct$type,
           paste0("T", tp, " - shared UMAP, CellTypist, ", ref_txt,
                  if (tp <= 2) paste0(", stem threshold ", thr) else ""),
           file.path(out_path, paste0("T", tp, "_shared_UMAP_A_CellTypist_2models_", tag, ".png")))
  all_labels[[paste0("T", tp)]] <- ct[, c("sample", "type")]
  rm(sce); invisible(gc())
}

## =====================================================================
## Composition of the CellTypist cell types in all 10 samples
## =====================================================================
# Every cell counts once, whatever its number of UMIs. T0-T2 and T3-T4 come from
# two models, so the bars are read within a sampling window, not across the two.
comp <- do.call(rbind, all_labels)
stopifnot(all(comp$sample %in% samp_lev), all(comp$type %in% names(pal)))

comp_tab <- as.data.frame(table(sample = factor(comp$sample, levels = samp_lev),
                                type = factor(comp$type, levels = names(pal))))
comp_tab <- comp_tab[comp_tab$Freq > 0, ]
comp_tab$frac <- comp_tab$Freq / ave(comp_tab$Freq, comp_tab$sample, FUN = sum)
comp_tab$timepoint <- paste0("T", sub("^[A-Z]+", "", comp_tab$sample))
comp_tab$lab <- ifelse(comp_tab$frac >= 0.03, paste0(round(100 * comp_tab$frac), "%"), "")
print(xtabs(Freq ~ sample + type, comp_tab)) # cell counts, to check the bars

n_tab <- aggregate(Freq ~ sample + timepoint, comp_tab, sum)

p_comp <- ggplot(comp_tab, aes(sample, frac, fill = type, group = type)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = lab), position = position_stack(vjust = 0.5), size = 2.4) +
  # n on two lines, so the labels of neighbouring bars do not overlap
  geom_text(data = n_tab, aes(sample, 1.05, label = paste0("n =\n", formatC(Freq, format = "d", big.mark = ","))),
            inherit.aes = FALSE, size = 2.2, lineheight = 0.9) +
  facet_grid(~ timepoint, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = pal, name = NULL) +
  scale_y_continuous(labels = scales::percent, breaks = seq(0, 1, 0.25),
                     expand = expansion(mult = c(0, 0.1))) +
  labs(x = NULL, y = "Cells",
       title = paste0("CellTypist cell types (T0-T2 reference before 1 month, stem threshold ", thr,
                      "; T3-T4 reference up to 1 month)")) +
  theme_classic(base_size = 10) +
  theme(legend.text = element_text(size = 7), legend.key.size = unit(0.35, "cm"),
        plot.title = element_text(size = 9))
ggsave(file.path(out_path, paste0("Composition_10samples_CellTypist_2models_", tag, ".png")),
       p_comp, width = 9, height = 6, dpi = 200, bg = "white")
