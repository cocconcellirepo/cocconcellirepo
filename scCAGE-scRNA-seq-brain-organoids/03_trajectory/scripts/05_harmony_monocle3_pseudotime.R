# =============================================================================
# monocle3 pseudotime on the Harmony-corrected map (sensitivity analysis)
# Author: Gaia Cocconcelli
# Second step of the Harmony sensitivity analysis. monocle3 learns the principal
# graph and measures pseudotime on the UMAP, so replacing the UMAP with the one
# computed from the Harmony embedding is the direct way to ask whether the
# ordering of the cells survives the correction.
# The UMAP comes from 04_harmony_joint_map.R (<geno>_harmony_coords.csv); nothing
# is recomputed here, so the two analyses use exactly the same coordinates.
# The same script is run on the uncorrected rows of that file as the control.
# Root: the principal graph node closest to most of the T0 stem cells, with the
# root helper of the monocle3 documentation and the labels of the two retrained
# CellTypist models (type = "stem cells").
# The joint cds and its pseudotime are only read, never overwritten.
# Input : results/monocle3/<geno>/<geno>_monocle3_cds.rds, _monocle3_pseudotime.csv
#         results/harmony/<geno>_harmony_coords.csv
# Output: results/harmony/<geno>_<tag>_monocle3_pseudotime.csv,
#         <geno>_<tag>_monocle3_UMAP_pseudotime.png, _type.png, _day.png
#         (tag = harmony or uncorrectedUMAP)
# Run from the project folder four times: geno "CTT" / "PAT", and for each
# emb "Harmony (run)" / "uncorrected".
# =============================================================================

suppressMessages({library(monocle3); library(SingleCellExperiment); library(ggplot2)})

source("config.R")
geno <- "CTT" # "CTT" or "PAT"
# which of the two embeddings of <geno>_harmony_coords.csv to use.
# "uncorrected" is the control: same UMAP function, same parameters, same graph
# learning as the Harmony run, so the only difference left is the correction.
emb <- "Harmony (run)" # "Harmony (run)" or "uncorrected"
# Which cells of T0 define the root. The root is always a single node: the
# helper takes these cells, looks at the graph node each one is closest to and
# keeps the most voted node, so widening the set moves the vote, it does not
# create a second origin.
#   NULL  = every cell of T0, independent of the labels
#   c("stem cells") = the T0 stem cells (used here)
#   c("stem cells", "neuroectodermal-like cells") = both early identities
root_types <- c("stem cells")
tag <- if (emb == "uncorrected") "uncorrectedUMAP" else "harmony"
map_label <- if (emb == "uncorrected") "uncorrected map (same UMAP pipeline)" else "Harmony-corrected map"
cds_path <- file.path(pt_path, geno)
out_path <- harmony_path

# same five colours as monocle3_trajectory.R, light to dark
day_pal <- c(T0 = "#c7e9b4", T1 = "#7fcdbb", T2 = "#41b6c4", T3 = "#225ea8", T4 = "#0c2c84")
type_pal <- c("stem cells" = "#1f77b4", "neuroectodermal-like cells" = "#2ca02c",
              "NSC" = "#d62728", "radial glia" = "#0000CD",
              "midbrain/hindbrain" = "#E68FAC", "G2M/S NPCs" = "#654522",
              "mesenchymal-like cells" = "#8DB600",
              "ventral progenitors and neurons" = "#4B0082", "Unassigned" = "grey80")

# helper of the monocle3 documentation ("Constructing single-cell trajectories"),
# the same one used in monocle3_trajectory.R
get_earliest_principal_node <- function(cds, cells) {
  closest_vertex <- cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex
  closest_vertex <- as.matrix(closest_vertex[colnames(cds), ])
  igraph::V(principal_graph(cds)[["UMAP"]])$name[as.numeric(names(which.max(table(closest_vertex[cells, ]))))]
}

## ---- Step 1: the cds, with the Harmony UMAP in place of the original one ----
cat("=== ", geno, " | embedding: ", emb, " | output tag: ", tag, " ===\n", sep = "")
cds <- readRDS(file.path(cds_path, paste0(geno, "_monocle3_cds.rds")))
co <- read.csv(file.path(out_path, paste0(geno, "_harmony_coords.csv")))
co <- co[co$embedding == emb, ]
stopifnot(nrow(co) == ncol(cds), !any(duplicated(co$cell)))
co <- co[match(colnames(cds), co$cell), ] # same order as the cells of the cds
stopifnot(identical(co$cell, colnames(cds)))

u <- as.matrix(co[, c("U1", "U2")])
rownames(u) <- co$cell
colnames(u) <- c("UMAP_1", "UMAP_2")
reducedDims(cds)[["UMAP"]] <- u
cds$type <- co$type # current labels, for the root and for the colours
cat("cells:", ncol(cds), "| UMAP replaced with the one of:", emb, "\n")

## ---- Step 2: clusters, principal graph and pseudotime ----
# Same settings as monocle3_trajectory.R: one graph for the whole map
# (use_partition = FALSE), root fixed in the code.
set.seed(101010)
cds <- cluster_cells(cds, reduction_method = "UMAP")
cds <- learn_graph(cds, use_partition = FALSE)
root_cells <- if (is.null(root_types)) which(cds$day == "T0") else
  which(cds$day == "T0" & cds$type %in% root_types)
cat("root: T0 cells of", if (is.null(root_types)) "any identity" else paste(root_types, collapse = " + "),
    "->", length(root_cells), "cells\n")
stopifnot(length(root_cells) > 0)
cds <- order_cells(cds, root_pr_nodes = get_earliest_principal_node(cds, root_cells))

pt <- data.frame(cell = colnames(cds), sample = cds$sample, day = cds$day,
                 type = cds$type, pseudotime = pseudotime(cds),
                 umap1 = u[, 1], umap2 = u[, 2])
write.csv(pt, file.path(out_path, paste0(geno, "_", tag, "_monocle3_pseudotime.csv")), row.names = FALSE)
cat("\nmedian pseudotime per day\n")
print(round(tapply(pt$pseudotime, pt$day, median), 1))

## ---- Step 3: does the ordering change? ----
# The pseudotime of the joint map (Seurat UMAP), on the same cells. The two values are on
# different scales, so they are compared by rank (Spearman): what matters is
# whether the cells are put in the same order, not whether the numbers match.
old <- read.csv(file.path(cds_path, paste0(geno, "_monocle3_pseudotime.csv")))
i <- match(pt$cell, old$cell)
stopifnot(!any(is.na(i)))
ok <- is.finite(pt$pseudotime) & is.finite(old$pseudotime[i])
cat("\ncells with a finite pseudotime in both maps:", sum(ok), "of", nrow(pt), "\n")
cat("Spearman correlation between the two pseudotimes:",
    round(cor(pt$pseudotime[ok], old$pseudotime[i][ok], method = "spearman"), 3), "\n")

## ---- Step 4: figures, with the principal graph drawn on top ----
# Same approach as monocle3_trajectory.R: the graph is taken from the cds and
# drawn with geom_segment instead of calling plot_cells(), which puts a black
# point under every cell. Two segments, white below and dark on top, so the path
# is visible both on light and on dark cells.
g_full <- principal_graph(cds)[["UMAP"]]
Y_full <- t(cds@principal_graph_aux[["UMAP"]]$dp_mst)
el_full <- igraph::ends(g_full, igraph::E(g_full))
graph_df <- data.frame(x = Y_full[el_full[, 1], 1], y = Y_full[el_full[, 1], 2],
                       xend = Y_full[el_full[, 2], 1], yend = Y_full[el_full[, 2], 2])

set.seed(101010)
d <- pt[sample(nrow(pt)), ] # random plotting order
base_map <- function(colour_by) {
  ggplot(d, aes(umap1, umap2, colour = .data[[colour_by]])) +
    geom_point(size = 0.3) +
    labs(x = "UMAP 1", y = "UMAP 2") +
    theme_classic() +
    theme(legend.text = element_text(size = 7), legend.key.size = unit(0.35, "cm"))
}
trajectory <- list(
  geom_segment(data = graph_df, aes(x, y, xend = xend, yend = yend), inherit.aes = FALSE,
               colour = "white", linewidth = 1.1),
  geom_segment(data = graph_df, aes(x, y, xend = xend, yend = yend), inherit.aes = FALSE,
               colour = "grey15", linewidth = 0.45))

p_pt <- base_map("pseudotime") +
  scale_colour_viridis_c(option = "plasma", name = "pseudotime", na.value = "grey90") +
  trajectory +
  ggtitle(paste(geno, "- pseudotime on the", map_label))
p_type <- base_map("type") +
  scale_colour_manual(values = type_pal, name = NULL, drop = FALSE) +
  guides(colour = guide_legend(ncol = 1, override.aes = list(size = 1.5))) +
  trajectory +
  ggtitle(paste(geno, "- cell types on the", map_label))
p_day <- base_map("day") +
  scale_colour_manual(values = day_pal, name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 1.5))) +
  trajectory +
  ggtitle(paste(geno, "- timepoint on the", map_label))

# 9 x 7 at 300 dpi, the size of the joint-map figures, so the maps can be put
# side by side
for (x in list(list("pseudotime", p_pt), list("type", p_type), list("day", p_day))) {
  ggsave(file.path(out_path, paste0(geno, "_", tag, "_monocle3_UMAP_", x[[1]], ".png")),
         x[[2]], width = 9, height = 7, dpi = 300, bg = "white")
}
message("=== ", geno, ": maps saved ===")

## ---- Step 5: order of the two late timepoints ----
# Ad hoc summary, not a published metric: the share of T4 cells whose
# pseudotime is lower than the median of the T3 cells. Low values mean that
# most T4 cells come after T3 along the graph; above 50% the two days are
# inverted. Compared between the corrected and the uncorrected map of one
# genotype only.
t3_med <- median(pt$pseudotime[pt$day == "T3" & is.finite(pt$pseudotime)])
t4 <- pt$pseudotime[pt$day == "T4" & is.finite(pt$pseudotime)]
cat("\nT4 cells below the T3 median:", round(100 * mean(t4 < t3_med), 1), "%\n")
