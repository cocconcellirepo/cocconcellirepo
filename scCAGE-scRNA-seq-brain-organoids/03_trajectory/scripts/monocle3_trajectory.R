# =============================================================================
# Trajectory and pseudotime with monocle3, one genotype and one sequencing run
# at a time
# Author: Gaia Cocconcelli
# A single merged map of the five days would put the five days of a genotype in one
# space. Days 0-8 and days 13-20 were sequenced in two different runs, seven
# months apart, on organoids of two different differentiation batches, and no
# timepoint was sequenced in both runs. Run and stage are therefore the same
# split of the cells, and the gap between day 8 and day 13 on that map cannot be
# read as development alone. Here each run gets its own map and its own
# pseudotime, so that only days that share a run are compared.
# Steps of the Sanbomics monocle3 tutorial: merge with
# no integration -> NormalizeData -> 2,000 variable genes (vst) -> ScaleData ->
# PCA (30 PCs) -> UMAP (dims 1:30) -> cluster_cells -> learn_graph -> order_cells.
# Root: run 1 = the T0 stem cells; run 2 = the T3 NSC, the
# same starting identity chosen for slingshot at T3-T4 (there are almost no stem
# cells left after day 8).
# Pseudotime values are distances on each map: they are not comparable between
# the two runs, and not between genotypes.
# Input : results/preprocessing/<LAB>_filtered.rds
#         results/celltypist/T<t>_CellTypist_Cluster_labels_<tag>.csv
# Output: results/monocle3/<geno>_run<run>/
#         <geno>_run<run>_monocle3_UMAP_day.png, _CellTypist.png, _pseudotime.png
#         <geno>_run<run>_monocle3_pseudotime.csv, _monocle3_cds.rds
# Run from the project folder:
#   Rscript 03_trajectory/scripts/monocle3_trajectory.R
# =============================================================================

suppressMessages({library(SingleCellExperiment); library(Seurat); library(monocle3)
  library(ggplot2)})

source("config.R")
ct_tag  <- c("stemthr0.1", "stemthr0.1", "stemthr0.1", "nothr_p0.4", "nothr_p0.4") # T0 ... T4

# the two sequencing runs, with the day and the identity used as the root
runs <- list(
  list(run = 1, days = 0:2, root_day = "T0", root_types = c("stem cells 1", "stem cells 2")),
  list(run = 2, days = 3:4, root_day = "T3", root_types = "NSC"))

## ---- palette: the same as 02_celltypist/scripts/03_celltypist_plots.R ----
early_types <- c("stem cells 1", "stem cells 2", "stem cells 3", "neuroectodermal-like cells", "NSC")
pal_early <- c("stem cells 1" = "#1f77b4", "stem cells 2" = "#17becf", "stem cells 3" = "#9467bd",
               "neuroectodermal-like cells" = "#2ca02c", "NSC" = "#d62728")
kanton_stage <- read.csv(file.path(ct_path, "Kanton_Cluster_by_stage.csv"), row.names = 1, check.names = FALSE)
org_types <- setdiff(rownames(kanton_stage), early_types)
org_cols <- c("NSC/radial glia" = "#F3C300", "G2M/S NPCs" = "#654522",
              "G2M/S dorsal progenitors 1" = "#C51B7D", "mesenchymal-like cells" = "#8DB600",
              "midbrain/hindbrain" = "#E68FAC", "radial glia 2" = "#0000CD",
              "ventral progenitors and neurons 1" = "#4B0082", "ventral progenitors and neurons 4" = "#C2B280",
              "G2M/S ventral progenitors and IPs" = "#F99379", "choroid plexus" = "#FF00FF",
              "cortical neurons 1" = "#00FF00", "cortical neurons 2" = "#00FFCC",
              "G2M/S dorsal progenitors 2" = "#0066FF", "gliogenic/outer radial glia" = "#336633",
              "IPs and early cortical neurons" = "#CC66FF", "radial glia 1" = "#110022",
              "ventral progenitors and neurons 2" = "#993333", "ventral progenitors and neurons 3" = "#FF0066")
stopifnot(all(org_types %in% names(org_cols)))
pal <- c(pal_early, "organoid-only types" = "#ff7f0e", org_cols[org_types], "Unassigned" = "grey80")
day_pal <- c(T0 = "#c7e9b4", T1 = "#7fcdbb", T2 = "#41b6c4", T3 = "#225ea8", T4 = "#0c2c84")

## ---- CellTypist labels of the five timepoints, by cell name (<LAB>_<barcode>) ----
ct <- do.call(rbind, lapply(0:4, function(tp)
  read.csv(file.path(ct_path, paste0("T", tp, "_CellTypist_Cluster_labels_", ct_tag[tp + 1], ".csv")))[, c("barcode", "type")]))
ct_type <- setNames(ct$type, ct$barcode)

## ---- the root helper of the monocle3 documentation ----
get_earliest_principal_node <- function(cds, cells) {
  closest_vertex <- cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex
  closest_vertex <- as.matrix(closest_vertex[colnames(cds), ])
  igraph::V(principal_graph(cds)[["UMAP"]])$name[as.numeric(names(which.max(table(closest_vertex[cells, ]))))]
}

trajectory_one_run <- function(geno, cfg) {
  tag <- paste0(geno, "_run", cfg$run)
  out_path <- file.path(pt_path, tag)
  dir.create(out_path, showWarnings = FALSE, recursive = TRUE)
  message("\n=============== ", tag, ": days ", paste0("T", cfg$days, collapse = " "), " ===============")

  ## one Seurat object per sample, then merge (no integration)
  obj_list <- lapply(cfg$days, function(tp) {
    lab <- paste0(geno, tp)
    s <- readRDS(file.path(pp_path, paste0(lab, "_filtered.rds")))
    m <- counts(s)
    colnames(m) <- paste0(lab, "_", colnames(s)) # same cell names as the joint objects
    o <- CreateSeuratObject(m, project = lab, min.cells = 0, min.features = 200)
    o$sample <- lab
    o$day <- paste0("T", tp)
    o
  })
  data <- if (length(obj_list) == 1) obj_list[[1]] else merge(obj_list[[1]], y = obj_list[-1])
  data <- JoinLayers(data)
  rm(obj_list); invisible(gc())
  stopifnot(all(colnames(data) %in% names(ct_type)))
  data$celltypist <- unname(ct_type[colnames(data)])
  stopifnot(all(data$celltypist %in% names(pal)))
  print(table(celltypist = data$celltypist, day = data$day))

  ## Seurat workflow of the tutorial
  data <- NormalizeData(data, verbose = FALSE)
  data <- FindVariableFeatures(data, nfeatures = 2000, selection.method = "vst", verbose = FALSE)
  data <- ScaleData(data, verbose = FALSE)
  data <- RunPCA(data, npcs = 30, verbose = FALSE)
  data <- FindNeighbors(data, dims = 1:30)
  data <- RunUMAP(data, reduction = "pca", dims = 1:30, verbose = FALSE)

  ## monocle3 object (counts, PCA and UMAP from Seurat)
  counts_m <- LayerData(data, assay = "RNA", layer = "counts")
  cds <- new_cell_data_set(counts_m, cell_metadata = data@meta.data,
                           gene_metadata = data.frame(gene_short_name = rownames(counts_m),
                                                      row.names = rownames(counts_m)))
  reducedDim(cds, "PCA")  <- Embeddings(data, "pca")[colnames(cds), ]
  reducedDim(cds, "UMAP") <- Embeddings(data, "umap")[colnames(cds), ]
  rm(data, counts_m); invisible(gc())

  ## clusters, principal graph, pseudotime
  cds <- cluster_cells(cds)
  cds <- learn_graph(cds, use_partition = FALSE)
  root_cells <- which(cds$day == cfg$root_day & cds$celltypist %in% cfg$root_types)
  message(tag, ": root from ", length(root_cells), " cells (", cfg$root_day, ", ",
          paste(cfg$root_types, collapse = " + "), ")")
  stopifnot(length(root_cells) > 0)
  root_node <- get_earliest_principal_node(cds, root_cells)
  cds <- order_cells(cds, root_pr_nodes = root_node)

  pt <- data.frame(cell = colnames(cds), sample = cds$sample, day = cds$day,
                   celltypist = cds$celltypist, pseudotime = pseudotime(cds),
                   umap1 = reducedDim(cds, "UMAP")[, 1], umap2 = reducedDim(cds, "UMAP")[, 2])
  print(aggregate(pseudotime ~ day, pt, median))
  write.csv(pt, file.path(out_path, paste0(tag, "_monocle3_pseudotime.csv")), row.names = FALSE)

  ## maps, drawn with ggplot from the table of the cells
  g_full <- principal_graph(cds)[["UMAP"]]
  Y_full <- t(cds@principal_graph_aux[["UMAP"]]$dp_mst)
  el_full <- igraph::ends(g_full, igraph::E(g_full))
  graph_df <- data.frame(x = Y_full[el_full[, 1], 1], y = Y_full[el_full[, 1], 2],
                         xend = Y_full[el_full[, 2], 1], yend = Y_full[el_full[, 2], 2])
  set.seed(101010)
  df <- pt[sample(nrow(pt)), ] # random plotting order, so no group is always on top
  df$celltypist <- factor(df$celltypist, levels = names(pal)[names(pal) %in% df$celltypist])
  map <- function(colour_by) {
    ggplot(df, aes(umap1, umap2, colour = .data[[colour_by]])) +
      geom_point(size = 0.3) +
      labs(x = "UMAP 1", y = "UMAP 2") +
      theme_classic() +
      theme(legend.text = element_text(size = 7), legend.key.size = unit(0.35, "cm"))
  }
  ttl <- paste0(geno, " - run ", cfg$run, " (days ", paste(c("0","5","8","13","20")[cfg$days + 1], collapse = ", "), ")")
  p_day <- map("day") + scale_colour_manual(values = day_pal, name = NULL) +
    guides(colour = guide_legend(override.aes = list(size = 1.5))) + ggtitle(paste(ttl, "- timepoint"))
  p_ct <- map("celltypist") + scale_colour_manual(values = pal, name = NULL) +
    guides(colour = guide_legend(ncol = 1, override.aes = list(size = 1.5))) + ggtitle(paste(ttl, "- CellTypist"))
  p_pt <- map("pseudotime") + scale_colour_viridis_c(option = "plasma", name = "pseudotime") +
    geom_segment(data = graph_df, aes(x, y, xend = xend, yend = yend), inherit.aes = FALSE,
                 colour = "white", linewidth = 1.1) +
    geom_segment(data = graph_df, aes(x, y, xend = xend, yend = yend), inherit.aes = FALSE,
                 colour = "grey15", linewidth = 0.45) +
    ggtitle(paste(ttl, "- pseudotime"))
  for (x in list(list("day", p_day), list("CellTypist", p_ct), list("pseudotime", p_pt))) {
    ggsave(file.path(out_path, paste0(tag, "_monocle3_UMAP_", x[[1]], ".png")), x[[2]],
           width = 9, height = 7, dpi = 300, bg = "white")
  }

  saveRDS(cds, file.path(out_path, paste0(tag, "_monocle3_cds.rds")))
  message("=== ", tag, ": ", ncol(cds), " cells, maximum pseudotime ",
          round(max(pt$pseudotime[is.finite(pt$pseudotime)]), 1), ", saved ===")
  data.frame(map = tag, cells = ncol(cds), root_cells = length(root_cells),
             max_pseudotime = round(max(pt$pseudotime[is.finite(pt$pseudotime)]), 1))
}

summary_tab <- do.call(rbind, lapply(c("CTT", "PAT"), function(geno)
  do.call(rbind, lapply(runs, function(cfg) {
    res <- trajectory_one_run(geno, cfg)
    invisible(gc())
    res
  }))))
print(summary_tab, row.names = FALSE)
write.csv(summary_tab, file.path(pt_path, "trajectory_by_run_summary.csv"), row.names = FALSE)
