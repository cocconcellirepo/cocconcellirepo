# =============================================================================
# SCARLET labels for every cell, check of the forced call, composition
# Author: Gaia Cocconcelli
# Label: the best call of 02_scarlet_transfer.sh and, for the cells refused
# because the background explains them as well as any identity, their most
# likely identity (scarlet_top1, the identity with the highest likelihood once
# the background is left aside; SCARLET calls it the forced call).
# Check of the forced call: SCARLET's self-assessment on the reference
# (report/supplement_A/bundle/tables/self_assessment.tsv, cross-validated on the
# reference cells) gives for every reference cell the true label, the forced
# call and the refusal reason. For the reference cells refused as background,
# the share whose forced call equals the true label tells how often forcing is
# right where SCARLET would refuse. Measured on the reference only.
# Output (results/celltypist/scarlet/):
#   T<t>_SCARLET_best_top1_labels.csv   cell, sample, scarlet_best, label, source
#   Top1_check.csv                      per timepoint
#   Composition_10samples_SCARLET_best_top1.png / .csv
# =============================================================================

suppressMessages(library(ggplot2))

source("config.R")
sc_path <- file.path(ct_path, "scarlet")
samp_lev <- paste0(c("CTT", "PAT"), rep(0:4, each = 2))
# CellTypist colours (../celltypist/scripts/03_celltypist_plots.R)
pal <- c("stem cells" = "#1f77b4", "neuroectodermal-like cells" = "#2ca02c",
         "NSC" = "#d62728", "radial glia" = "#0000CD",
         "midbrain/hindbrain" = "#E68FAC", "G2M/S NPCs" = "#654522",
         "mesenchymal-like cells" = "#8DB600",
         "ventral progenitors and neurons" = "#4B0082")

all_lab <- list(); chk <- list()
for (tp in 0:4) {
  tdir <- file.path(sc_path, paste0("T", tp, "_transfer"))
  lab <- read.delim(file.path(tdir, "labels.tsv"), check.names = FALSE)
  refused <- lab$scarlet_best == "unassigned"
  stopifnot(all(lab$scarlet_best_reason[refused] == "background"), all(lab$scarlet_top1 %in% names(pal)))
  out <- data.frame(cell = lab$cell, sample = lab$origin, scarlet_best = lab$scarlet_best,
                    label = ifelse(refused, lab$scarlet_top1, lab$scarlet_best),
                    source = ifelse(refused, "SCARLET top1 (forced)", "SCARLET best"))
  write.csv(out, file.path(sc_path, paste0("T", tp, "_SCARLET_best_top1_labels.csv")), row.names = FALSE)
  all_lab[[tp + 1]] <- out

  sa <- read.delim(file.path(tdir, "report", "supplement_A", "bundle", "tables", "self_assessment.tsv"))
  bg <- sa$reason_best == "background"
  chk[[tp + 1]] <- data.frame(
    timepoint = paste0("T", tp), reference_cells = nrow(sa),
    forced_correct_all_pct = round(100 * mean(sa$forced == sa$truth), 1),
    reference_refused_background = sum(bg),
    forced_correct_background_pct = round(100 * mean(sa$forced[bg] == sa$truth[bg]), 1),
    query_refused = sum(refused))
}
chk <- do.call(rbind, chk)
write.csv(chk, file.path(sc_path, "Top1_check.csv"), row.names = FALSE)
print(chk, row.names = FALSE)

d <- do.call(rbind, all_lab)
tab <- as.data.frame(table(sample = d$sample, call = d$label))
tab <- tab[tab$Freq > 0, ]
tab$pct <- ave(tab$Freq, tab$sample, FUN = function(x) 100 * x / sum(x))
tab$sample <- factor(tab$sample, levels = samp_lev)
tab$call <- factor(tab$call, levels = names(pal))
tab$timepoint <- paste0("T", substr(as.character(tab$sample), 4, 4))
write.csv(tab[order(tab$sample, tab$call), c("sample", "call", "Freq", "pct")],
          file.path(sc_path, "Composition_10samples_SCARLET_best_top1.csv"), row.names = FALSE)
p <- ggplot(tab, aes(sample, pct, fill = call)) +
  geom_col(width = 0.7) +
  facet_grid(~ timepoint, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = pal, name = NULL, drop = TRUE) +
  guides(fill = guide_legend(ncol = 1)) +
  labs(x = NULL, y = "Cells (%)",
       title = "SCARLET best call (pre1M T0-T2, early1M T3-T4), refused cells given their most likely identity") +
  theme_classic(base_size = 10) +
  theme(legend.text = element_text(size = 7), legend.key.size = unit(0.35, "cm"),
        plot.title = element_text(size = 9))
ggsave(file.path(sc_path, "Composition_10samples_SCARLET_best_top1.png"), p, width = 9, height = 6, dpi = 200, bg = "white")
