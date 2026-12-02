# 2. Cell type annotation with CellTypist

Cell type annotation of single-cell 5′-end RNA-seq (scCAGE-seq, 10x Genomics 5′) of human brain
organoids with CellTypist (Domínguez Conde et al. 2022), using models trained on a public reference:
the Kanton et al. 2019 organoid timecourse (43,498 cells from iPSCs to 4-month organoids, lines
h409B2 and H9). Our samples stop at day 20, so the reference is cut to the stages each sampling
window can match, and two models are trained: one for T0-T2, one for T3-T4.

Two genotypes, a patient-derived line (PAT) and its isogenic corrected control (CTT), at five
timepoints (T0 = day 0, iPSCs; T1 = day 5; T2 = day 8; T3 = day 13; T4 = day 20). The input cells and maps come from
[step 1](../01_preprocessing).

*The labelling is being updated. Several tests are still to be done, and the labels are checked against my own
study of the markers, which constrains the final choice. All the figures below use the labels of the two
retrained models; the figures of the first labelling (stem cells 1/2/3, T3-T4 best match) are kept at the end,
under "Previous version".*

## Pipeline

```
T<t>_joint.rds + Kanton timecourse
  ├─ 01_export_for_celltypist.R    raw counts from R to MatrixMarket, genes shared with the reference
  │    └─ 02_celltypist_annotation.py   two models: stages before 1 month (T0-T2), up to 1 month (T3-T4)
  │         └─ 03_celltypist_plots.R    final labels per timepoint, maps, composition
  │              ├─ 04_marker_check.R        are the labels supported by markers and probabilities?
  │              ├─ 06_marker_dotplot.R      top 5 marker genes of each identity, CTT and PAT side by side
  │              ├─ 07_marker_background.R   T0-T2: NE-like cells against stem cells and NSC, all genes
  │              └─ 08_densSNE.R             dens-SNE of the joint PCA, coloured by the labels
  └─ 05_tsne.R                     t-SNE coordinates on the same PCA as the UMAP (used in steps 3, 5 and 7)
```

## Choices

| Choice | What | Why |
|---|---|---|
| Reference stages | T0-T2: iPSCs, EB, Neuroectoderm, Neuroepithelium (11,720 cells). T3-T4: the same plus Organoid-1M (16,790 cells) | with the whole timecourse, "best match" has no "none of the above" and many cells were given types that Kanton only has in older organoids; with the 1-month stage in the T0-T2 model, 1-month types such as midbrain/hindbrain were given to small groups of cells at T1-T2 |
| Label | Kanton `Cluster`; subclusters that differ only by a trailing number are merged (stem cells 1-3, radial glia 1-2, ventral progenitors and neurons 1-4, ...); NSC/radial glia goes to NSC | the number marks subclusters of one identity; NSC/radial glia is a cluster of its own and cannot be split. This merge is our choice, not a grouping made by Kanton |
| Minimum class size | cell types with fewer than 50 reference cells after the stage filter are not trained (5 cells left out for T0-T2, 58 for T3-T4) | a class trained on a handful of cells has unstable coefficients |
| Classes | T0-T2: 3 (stem cells, neuroectodermal-like cells, NSC), 776 features. T3-T4: 8, 1,775 features | what is left in each window after the merge and the size filter |
| Input | raw counts, scaled to 10,000 per cell and log1p in Python; 20,648 genes shared by the reference and T0-T4 | what CellTypist requires; cell cycle-regressed values cannot be used here |
| Training | same settings for both models: feature selection on (a first fit on all genes, a second on the top 300 genes of each type), majority voting off | the two models differ only in the reference stages; without majority voting each cell keeps its own label |
| Unassigned | no type reaches probability 0.5 (CellTypist "prob match", default threshold), at every timepoint | the probabilities are one-vs-rest and do not sum to 1, so a cell can have no type above 0.5 |
| Stem threshold (T0-T2) | a cell is "stem cells" when its probability for that class is ≥ 0.1, even if another type is higher; applied after the Unassigned rule, so it can also relabel Unassigned cells | stem cells are expected at these stages; 0.1 is the value chosen from the marker check with the first model, kept for the retrained one. Not applied at T3-T4 |

Effect of the stem threshold and of the Unassigned rule at T0-T2:

| Sample | Cells | Stem cells, best match | Stem cells, threshold 0.1 | Unassigned |
|---|---|---|---|---|
| CTT0 | 8,741 | 3,331 | 3,536 | 404 |
| PAT0 | 8,930 | 2,996 | 3,268 | 491 |
| CTT1 | 9,366 | 4,211 | 4,386 | 580 |
| PAT1 | 8,457 | 5,580 | 5,976 | 518 |
| CTT2 | 9,326 | 840 | 1,012 | 322 |
| PAT2 | 7,253 | 245 | 316 | 132 |

At T3-T4 the Unassigned cells are fewer than with the first model, which used the whole timecourse and
a lower threshold (0.4):

| Sample | Cells | Unassigned, this model (< 0.5) | Unassigned, first model (< 0.4) |
|---|---|---|---|
| CTT3 | 14,053 | 1,185 (8.4%) | 2,865 (20.4%) |
| PAT3 | 13,517 | 508 (3.8%) | 581 (4.3%) |
| CTT4 | 13,330 | 840 (6.3%) | 1,542 (11.6%) |
| PAT4 | 12,538 | 234 (1.9%) | 112 (0.9%) |

## Neuroectodermal-like cells at T0-T2

At T0-T2 the neuroectodermal-like (NE-like) label covers a large part of the cells, and the marker check
shows that most of them still have counts for the pluripotency genes. `07_marker_background.R` compares
them with the other labels on all detected genes: `scran::scoreMarkers` between the labels, blocked on
the genotype, Unassigned cells left out. AUC = probability that a random NE-like cell has a higher value
than a random cell of the other label (0.5 = no difference). Detected = share of NE-like cells with
expression, as estimated by `scoreMarkers` with the block (not the plain per-sample percentage of the
marker check).

| | T0 | T1 | T2 |
|---|---|---|---|
| POU5F1, percentile of mean expression in NE-like cells (all detected genes) | 98.5 | 99.7 | 99.7 |
| POU5F1, AUC NE-like vs stem cells | 0.07 | 0.21 | 0.14 |
| POU5F1, AUC NE-like vs NSC | 0.72 | 0.84 | 0.93 |
| PAX6, detected in NE-like cells | 31% | 13% | 3% |
| LHX2, detected in NE-like cells | 49% | 15% | 3% |

At T0 the genes most up in NE-like cells against stem cells are SIX3, FEZF1, HESX1, GREB1L and GPC3
(AUC 0.84-0.90).

Reading: POU5F1 is among the most expressed genes of NE-like cells at all three timepoints, but lower
than in stem cells. At T0, NE-like cells express more anterior neuroectoderm genes (SIX3, HESX1,
FEZF1) than stem cells, which fits cells leaving pluripotency towards anterior neuroectoderm. At T1-T2 they keep high pluripotency genes and PAX6 and
LHX2 are almost absent, so they are not neural progenitors; they stay distinguishable from stem cells
by lower POU5F1 and, in the marker check, by fewer cells with TDGF1 counts.

## Reading the labels

- T0-T2 and T3-T4 come from two models with different menus of cell types, so labels and bars are
  compared within a sampling window, not across the two.
- The labels are given cell by cell; the probabilities are one-vs-rest and do not sum to 1.
- At T0-T2 a "stem cells" label can come from the threshold even when another type has a higher
  probability; among the assigned labels, stem cells have the largest share of cells with a best-match
  probability below 0.6 (10.7-26.9% per sample, marker check).
- At T3 one CTT cell is still labelled stem cells, so the class appears in the T3 legend.
- Marker detection depends on sequencing depth: in the marker check, labels are compared within a
  sample, never between samples.

## Output

**Composition of the 10 samples.** Every cell counts once, whatever its number of UMIs. With one
library per condition, differences are descriptive. Each colour is one class of the retrained models,
so the Kanton subclusters that differ only by a trailing number are already one class here (stem cells
1-3 are "stem cells", radial glia 1-2 are "radial glia", ventral progenitors and neurons 1-4 are
"ventral progenitors and neurons"): the merge is made on the reference before training, not on the
bars. T0-T2 and T3-T4 come from two models with different classes, so the bars are compared within a
sampling window.

<img src="figures/Composition_10samples_CellTypist_2models_stemthr0.1.png" width="800">

**Shared UMAP_A, CTT and PAT in one panel.**

| T0 | T1 | T2 |
|---|---|---|
| <img src="figures/T0_shared_UMAP_A_CellTypist_2models_stemthr0.1_overlay.png" width="280"> | <img src="figures/T1_shared_UMAP_A_CellTypist_2models_stemthr0.1_overlay.png" width="280"> | <img src="figures/T2_shared_UMAP_A_CellTypist_2models_stemthr0.1_overlay.png" width="280"> |

| T3 | T4 |
|---|---|
| <img src="figures/T3_shared_UMAP_A_CellTypist_2models_stemthr0.1_overlay.png" width="420"> | <img src="figures/T4_shared_UMAP_A_CellTypist_2models_stemthr0.1_overlay.png" width="420"> |

**Marker genes of each identity** (`06_marker_dotplot.R`). Top 5 genes per identity by mean AUC
(`scran::scoreMarkers`, blocking on the sample), each gene shown once; dot size = % of cells where the
gene is detected, colour = mean logcounts; one column per identity and genotype with at least 20 cells.
Detection depends on the depth of each library, so columns are compared within a timepoint.

| T0 | T1 | T2 |
|---|---|---|
| <img src="figures/T0_marker_dotplot_2models.png" width="280"> | <img src="figures/T1_marker_dotplot_2models.png" width="280"> | <img src="figures/T2_marker_dotplot_2models.png" width="280"> |

| T3 | T4 |
|---|---|
| <img src="figures/T3_marker_dotplot_2models.png" width="420"> | <img src="figures/T4_marker_dotplot_2models.png" width="420"> |

**dens-SNE of the shared embedding** (`08_densSNE.R`). The same 50 PCs as UMAP_A, drawn with
dens-SNE (Narayan et al. 2021), which keeps the local density of the cells: an island that looks
larger holds more heterogeneous cells. Distances between far islands are not meaningful.

| T0 | T1 | T2 |
|---|---|---|
| <img src="figures/T0_shared_densSNE_CellTypist_2models_stemthr0.1.png" width="280"> | <img src="figures/T1_shared_densSNE_CellTypist_2models_stemthr0.1.png" width="280"> | <img src="figures/T2_shared_densSNE_CellTypist_2models_stemthr0.1.png" width="280"> |

| T3 | T4 |
|---|---|
| <img src="figures/T3_shared_densSNE_CellTypist_2models_stemthr0.1.png" width="420"> | <img src="figures/T4_shared_densSNE_CellTypist_2models_stemthr0.1.png" width="420"> |

<details>
<summary>Previous version: first labelling (one model on the whole Kanton timecourse)</summary>

T0-T2 with stem cells 1/2/3 and the organoid-only types grouped, T3-T4 best match with every Kanton type
coloured on its own and Unassigned below 0.4. Plain t-SNE of `05_tsne.R`. Kept for reference.

<img src="figures/Composition_10samples_CellTypist_nothr_p0.4.png" width="800">

| | Shared UMAP_A | t-SNE | Marker genes |
|---|---|---|---|
| T0 | <img src="figures/T0_shared_UMAP_A_CellTypist_stemthr0.1_overlay.png" width="260"> | <img src="figures/T0_shared_tSNE_CellTypist_stemthr0.1.png" width="260"> | <img src="figures/T0_marker_dotplot.png" width="260"> |
| T1 | <img src="figures/T1_shared_UMAP_A_CellTypist_stemthr0.1_overlay.png" width="260"> | <img src="figures/T1_shared_tSNE_CellTypist_stemthr0.1.png" width="260"> | <img src="figures/T1_marker_dotplot.png" width="260"> |
| T2 | <img src="figures/T2_shared_UMAP_A_CellTypist_stemthr0.1_overlay.png" width="260"> | <img src="figures/T2_shared_tSNE_CellTypist_stemthr0.1.png" width="260"> | <img src="figures/T2_marker_dotplot.png" width="260"> |
| T3 | <img src="figures/T3_shared_UMAP_A_CellTypist_nothr_p0.4_overlay.png" width="260"> | <img src="figures/T3_shared_tSNE_CellTypist_nothr_p0.4.png" width="260"> | <img src="figures/T3_marker_dotplot.png" width="260"> |
| T4 | <img src="figures/T4_shared_UMAP_A_CellTypist_nothr_p0.4_overlay.png" width="260"> | <img src="figures/T4_shared_tSNE_CellTypist_nothr_p0.4.png" width="260"> | <img src="figures/T4_marker_dotplot.png" width="260"> |

</details>

## Comparison with SCARLET

As an independent check of the CellTypist labels, the same Kanton references were used with SCARLET
(scarlet-sc v0.6.3, a public beta; [github.com/matteo14c/scarlet-sc](https://github.com/matteo14c/scarlet-sc)).
SCARLET looks only at whether the marker genes of each identity are detected in a cell, and it refuses a
call when the background (the average cell of the same library) explains the cell as well as any identity.

```
results/celltypist (01_export_for_celltypist.R)
  └─ 09_scarlet_inputs.py      queries T0-T4 and the two references, cut and merged as for CellTypist
       └─ 10_scarlet_transfer.sh   one transfer per timepoint, CTT and PAT as separate origins
            └─ 11_scarlet_labels.R     best call + most likely identity for the refused cells, composition
                 └─ 12_scarlet_umap.R      labels on UMAP_A, CTT | PAT
```

| Choice | What | Why |
|---|---|---|
| Reference | pre1M for T0-T2 (11,715 cells, 3 identities), early1M for T3-T4 (16,732 cells, 8 identities), built with the same rules as the CellTypist models | the two methods give the same identities, so the labels can be compared directly |
| Origin | each library on its own (`--origin-col sample`) | depth matching, refinement and the transfer check are done per library |
| Draws | one (`--draws 1`) | with the default 10 draws a call has to come out the same in 8 of them, and many cells were left without a call; I preferred to label as many cells as possible, giving up this stability check |
| Refused cells | given their most likely identity (`scarlet_top1`, the forced call) | cells refused because the background explains them as well as any identity: 20.1% of the cells at T0, 11.0% at T1, 10.9% at T2, 8.1% at T3, 5.5% at T4 |

How often the forced call is right, from SCARLET's own cross-validation on the reference cells
(`Top1_check.csv`; measured on the reference, not on our cells):

| Reference | Forced call correct, all cells | Reference cells refused as background | Forced call correct among them |
|---|---|---|---|
| pre1M (T0-T2) | 96.2% | 604 | 75.2% |
| early1M (T3-T4) | 91.2% | 186 | 49.5% |

At T3-T4 the forced call is therefore a weak label, but it concerns only 8.1% and 5.5% of the cells.

Other attempts, not in the scripts: the whole Kanton timecourse as reference (most refused cells were
ambiguous between subclusters of the same identity, e.g. stem cells 1/2/3), the default 10 draws, and the
HNOCA atlas (He et al. 2024) as reference, which called almost every T0-T2 cell neuroepithelium.

The composition agrees with CellTypist: at T3-T4 PAT is mostly NSC, while CTT has more identities
(radial glia, midbrain/hindbrain, G2M/S NPCs and, at T3, mesenchymal-like cells).

<img src="figures/Composition_10samples_SCARLET_best_top1.png" width="700">

| T0 | T1 | T2 |
|---|---|---|
| <img src="figures/T0_UMAP_A_SCARLET_best_top1.png" width="260"> | <img src="figures/T1_UMAP_A_SCARLET_best_top1.png" width="260"> | <img src="figures/T2_UMAP_A_SCARLET_best_top1.png" width="260"> |

| T3 | T4 |
|---|---|
| <img src="figures/T3_UMAP_A_SCARLET_best_top1.png" width="260"> | <img src="figures/T4_UMAP_A_SCARLET_best_top1.png" width="260"> |

## Run it

From the project folder, with the Kanton et al. 2019 timecourse in
`data/timecourse_human_singlecells_GRCh38.rds` (not included) and the output of step 1:

```r
source("02_celltypist/scripts/01_export_for_celltypist.R")
```
```bash
pip install -r requirements.txt
python 02_celltypist/scripts/02_celltypist_annotation.py
```
```r
source("02_celltypist/scripts/03_celltypist_plots.R")
source("02_celltypist/scripts/04_marker_check.R")
source("02_celltypist/scripts/05_tsne.R")
source("02_celltypist/scripts/07_marker_background.R")
```
```bash
Rscript 02_celltypist/scripts/06_marker_dotplot.R 0 1 2 3 4
Rscript 02_celltypist/scripts/08_densSNE.R
```

SCARLET needs Python >= 3.11, in its own environment:

```bash
pip install "scarlet-sc[report] @ git+https://github.com/matteo14c/scarlet-sc@v0.6.3"
python 02_celltypist/scripts/09_scarlet_inputs.py
bash 02_celltypist/scripts/10_scarlet_transfer.sh
```
```r
source("02_celltypist/scripts/11_scarlet_labels.R")
source("02_celltypist/scripts/12_scarlet_umap.R")
```

R with SingleCellExperiment, Seurat, Matrix, scater, scran, densvis, ggplot2.

## References

- Kanton S, et al. Organoid single-cell genomic atlas uncovers human-specific features of brain
  development. Nature 574, 418-422 (2019). https://doi.org/10.1038/s41586-019-1654-9
- Narayan A, Berger B, Cho H. Assessing single-cell transcriptomic variability through
  density-preserving data visualization. Nat Biotechnol (2021).
- Domínguez Conde C, et al. Cross-tissue immune cell analysis reveals tissue-specific features in
  humans. Science 376, eabl5197 (2022). https://doi.org/10.1126/science.abl5197
- He Z, et al. An integrated transcriptomic cell atlas of human neural organoids. Nature 635, 690-698
  (2024). https://doi.org/10.1038/s41586-024-08172-8
- SCARLET (scarlet-sc), Traversa, Kaftalli, Canevotti, Rossi, Pesole, Chiara.
  https://github.com/matteo14c/scarlet-sc (public beta, v0.6.3)

Next: [3. Trajectory](../03_trajectory)
