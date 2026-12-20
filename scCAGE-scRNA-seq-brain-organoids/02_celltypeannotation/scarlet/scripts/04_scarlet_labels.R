# =============================================================================
# SCARLET labels of the per-sample transfers and composition of the ten libraries
# Author: Gaia Cocconcelli
# Two calls of 02_scarlet_transfer.sh, both after 10 draws:
#   best    scarlet_best: the most likely identity, refused when the background
#           explains the cell at least as well or the draws do not agree;
#           the labels used for the trajectories (step 7)
#   unique  scarlet_unique: the best call, kept only when the likelihood-ratio
#           test separates it from the next identity and from the background
#           (BH-adjusted, alpha 0.01), with the same 10-draw consensus; the
#           strictest call, shown to see how many cells stay unassigned
# Refused cells stay "unassigned", with their reason. CTT and PAT of the same
# timepoint are written in one file, in the cell order of the joint object
# T<t>_joint.rds (step 1), so that the next steps can match them to the shared map.
# Run from the project folder (both calls, or one of them):
#   Rscript 02_celltypeannotation/scarlet/scripts/04_scarlet_labels.R best unique
# Output (results/celltypist/scarlet/), for each call:
#   labels/T<t>_SCARLET_<call>_labels.csv   cell, sample, label, reason
#   Composition_10samples_SCARLET_<call>.png / .csv
# =============================================================================

suppressMessages({library(SingleCellExperiment); library(ggplot2)})

source("config.R")
sc_path <- file.path(ct_path, "scarlet")
calls <- commandArgs(trailingOnly = TRUE)
if (!length(calls)) calls <- c("best", "unique")
stopifnot(all(calls %in% c("best", "unique")))
samp_lev <- paste0(c("CTT", "PAT"), rep(0:4, each = 2))
# CellTypist colours (../celltypist/scripts/03_celltypist_plots.R), unassigned in grey
pal <- c("stem cells" = "#1f77b4", "neuroectodermal-like cells" = "#2ca02c",
         "NSC" = "#d62728", "radial glia" = "#0000CD",
         "midbrain/hindbrain" = "#E68FAC", "G2M/S NPCs" = "#654522",
         "mesenchymal-like cells" = "#8DB600",
         "ventral progenitors and neurons" = "#4B0082",
         "unassigned" = "#BDBDBD")
dir.create(file.path(sc_path, "labels"), showWarnings = FALSE)

for (cl in calls) {
  col_lab <- paste0("scarlet_", cl)
  col_why <- paste0("scarlet_", cl, "_reason")
  all_lab <- list()
  for (tp in 0:4) {
    f_out <- file.path(sc_path, "labels", paste0("T", tp, "_SCARLET_", cl, "_labels.csv"))
    if (file.exists(f_out)) stop(f_out, " already exists, not overwritten")
    lab <- do.call(rbind, lapply(paste0(c("CTT", "PAT"), tp), function(s) {
      x <- read.delim(file.path(sc_path, paste0(s, "_transfer"), "labels.tsv"), check.names = FALSE)
      stopifnot(all(x$origin == s))
      data.frame(cell = x$cell, sample = x$origin, label = x[[col_lab]],
                 reason = ifelse(is.na(x[[col_why]]), "", x[[col_why]]))
    }))
    sce <- readRDS(file.path(joint_path, paste0("joint_T", tp), paste0("T", tp, "_joint.rds")))
    i <- match(colnames(sce), lab$cell)
    stopifnot(!anyNA(i), nrow(lab) == ncol(sce), all(lab$label %in% names(pal)),
              all(lab$sample[i] == as.character(sce$sample)))
    lab <- lab[i, ]
    write.csv(lab, f_out, row.names = FALSE)
    all_lab[[tp + 1]] <- lab
    cat(cl, " T", tp, ": ", nrow(lab), " cells, ", sum(lab$label == "unassigned"), " unassigned\n", sep = "")
  }

  d <- do.call(rbind, all_lab)
  tab <- as.data.frame(table(sample = d$sample, call = d$label))
  tab <- tab[tab$Freq > 0, ]
  tab$pct <- ave(tab$Freq, tab$sample, FUN = function(x) 100 * x / sum(x))
  tab$sample <- factor(tab$sample, levels = samp_lev)
  tab$call <- factor(tab$call, levels = names(pal))
  tab$timepoint <- paste0("T", substr(as.character(tab$sample), 4, 4))
  write.csv(tab[order(tab$sample, tab$call), c("sample", "call", "Freq", "pct")],
            file.path(sc_path, paste0("Composition_10samples_SCARLET_", cl, ".csv")), row.names = FALSE)
  p <- ggplot(tab, aes(sample, pct, fill = call)) +
    geom_col(width = 0.7) +
    facet_grid(~ timepoint, scales = "free_x", space = "free_x") +
    scale_fill_manual(values = pal, name = NULL, drop = TRUE) +
    guides(fill = guide_legend(ncol = 1)) +
    labs(x = NULL, y = "Cells (%)",
         title = paste0("SCARLET ", cl, " call, one transfer per sample, 10 draws (pre1M T0-T2, early1M T3-T4)")) +
    theme_classic(base_size = 10) +
    theme(legend.text = element_text(size = 7), legend.key.size = unit(0.35, "cm"),
          plot.title = element_text(size = 9))
  ggsave(file.path(sc_path, paste0("Composition_10samples_SCARLET_", cl, ".png")), p,
         width = 9, height = 6, dpi = 200, bg = "white")
  cat(cl, ": figure saved\n")
}
