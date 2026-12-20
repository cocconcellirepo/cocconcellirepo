# 3. Trajectory and pseudotime with monocle3 and slingshot

One map per genotype **and per sequencing run**, with a principal graph and a pseudotime, then a
slingshot fit inside each timepoint. Cells, counts and labels come from
[step 1](../01_preprocessing) and [step 2](../02_celltypeannotation).

## Why the days are not all in one map

The ten libraries were sequenced in two runs, about seven months apart: days 0, 5 and 8 in the
first, days 13 and 20 in the second, on organoids of a different differentiation batch. No timepoint
was sequenced in both runs, so "run 1 versus run 2" and "day 8 versus day 13" are the same split of
the cells: in a merged map the step between them carries the batch, five days of development and the
change of organoid at once, and nothing in the data says how much of it is which. On such a map the
cells of the two runs sit as two islands with no bridge, and a pseudotime that crosses the gap
measures a distance that has no meaning.

Each run therefore gets its own map, so that only days that share a run are compared.
A correction of the run with Harmony does not bridge the gap either: see
[the sensitivity analysis](#sensitivity-analysis-harmony-on-the-sequencing-run) below.

## Pipeline

| Step | What | Why |
|---|---|---|
| Merge | the QC-passed cells of one genotype and one run, no integration | one object per genotype x run, so the pseudotime runs over days that are comparable |
| Map | NormalizeData, 2,000 variable genes (vst), ScaleData, PCA (30 PCs), UMAP | the Seurat workflow of the Sanbomics monocle3 tutorial |
| Graph | `cluster_cells`, `learn_graph(use_partition = FALSE)` | one connected trajectory, without separating the days into partitions |
| Root | run 1: the graph node closest to most of the day-0 stem cells; run 2: the same, on the day-13 NSC | stem cells are essentially gone after day 8 |
| Maps | drawn with ggplot from the table of the cells | small legend and no outline on the cells, so the map stays the main element |

## Reading the maps

- Pseudotime is the distance from the root along the principal graph, nothing else. It is not a
  clock and it does not have to follow the order of the days: differentiation is asynchronous, and
  ordering the cells inside a day is what the method is for.
- The four maps have four different scales. Pseudotime values are compared between days inside one
  map, never between maps and never between genotypes.
- One library is one day and one organoid, so a group of cells far from the root is far *along the
  graph*; reading that distance as differentiation is only supported when the CellTypist identities
  agree with it.
- The graph is learned on the UMAP, so the pseudotime inherits the distortions of the UMAP. A
  distance that crosses a gap between two islands is the least reliable kind.

## Output

The cells are coloured by the CellTypist labels of the two retrained models (step 2). The labels only
set the colours and the root cells: rerun with them, every map, graph and pseudotime value is identical
to the first run with the first labelling, because the root falls on the same node of the graph.

**CTT, run 1 (days 0, 5, 8)**

| Timepoint | CellTypist | Pseudotime |
|---|---|---|
| <img src="figures/CTT_run1_monocle3_UMAP_day.png" width="280"> | <img src="figures/CTT_run1_monocle3_UMAP_CellTypist.png" width="280"> | <img src="figures/CTT_run1_monocle3_UMAP_pseudotime.png" width="280"> |

**CTT, run 2 (days 13, 20)**

| Timepoint | CellTypist | Pseudotime |
|---|---|---|
| <img src="figures/CTT_run2_monocle3_UMAP_day.png" width="280"> | <img src="figures/CTT_run2_monocle3_UMAP_CellTypist.png" width="280"> | <img src="figures/CTT_run2_monocle3_UMAP_pseudotime.png" width="280"> |

**PAT, run 1 (days 0, 5, 8)**

| Timepoint | CellTypist | Pseudotime |
|---|---|---|
| <img src="figures/PAT_run1_monocle3_UMAP_day.png" width="280"> | <img src="figures/PAT_run1_monocle3_UMAP_CellTypist.png" width="280"> | <img src="figures/PAT_run1_monocle3_UMAP_pseudotime.png" width="280"> |

**PAT, run 2 (days 13, 20)**

| Timepoint | CellTypist | Pseudotime |
|---|---|---|
| <img src="figures/PAT_run2_monocle3_UMAP_day.png" width="280"> | <img src="figures/PAT_run2_monocle3_UMAP_CellTypist.png" width="280"> | <img src="figures/PAT_run2_monocle3_UMAP_pseudotime.png" width="280"> |

**Cells and pseudotime of each map**, median (5th-95th percentile) per day:

| Map | Cells | Maximum | Day 0 | Day 5 | Day 8 | Day 13 | Day 20 |
|---|---|---|---|---|---|---|---|
| CTT run 1 | 27,433 | 34.2 | 14.5 (1.2-27.6) | 10.8 (3.8-31.0) | 26.0 (16.5-32.0) | | |
| CTT run 2 | 27,383 | 36.6 | | | | 15.0 (0.0-34.3) | 24.0 (13.3-30.1) |
| PAT run 1 | 24,640 | 37.1 | 7.9 (0.0-12.9) | 17.7 (12.2-21.2) | 30.8 (24.8-36.7) | | |
| PAT run 2 | 26,055 | 39.1 | | | | 10.1 (0.2-17.9) | 31.3 (21.3-37.2) |

## Slingshot inside each timepoint

A second, simpler view: one slingshot fit per genotype inside each timepoint, T0-T4. Each timepoint is a
pair of libraries from the same run, so this view is not affected by the split above. The fits are run
on the two annotations of [step 2](../02_celltypeannotation) with the same scripts and rules: SCARLET
(best call after 10 draws, the main identities) and CellTypist (the two retrained models, as a check).
The code, the common fit of CTT and PAT and the comparison of the genotypes are in
[step 7](../07_differential_trajectory).

| Choice | What | Why |
|---|---|---|
| Space | the curves are fitted on the 50 PCs of the joint object (the same PCA as UMAP_A) and only drawn on UMAP_A with `embedCurves` | UMAP distorts the distances between groups of cells |
| Groups | every identity with at least 20 cells in the genotype; unassigned cells always left out and drawn in grey | the fits of the two genotypes are independent, so they can end up with different groups and a different number of branches |
| Root | the earliest of stem cells > neuroectodermal-like cells > NSC with at least 20 cells in the genotype | one rule for every day: stem cells at T0-T2; from T3 the stem cells are below 20 cells, so the fits start from neuroectodermal-like cells (SCARLET, T4 CTT: NSC) |
| Colour | `slingPseudotime` on the lineage where the cell has the largest weight (`slingCurveWeights`, as.probs = TRUE) | the pseudotime of slingshot itself; before a split the lineages give the same value |

Each curve has its own root and length, so the two colour scales of a map are not compared; the
comparison between genotypes is made on one common fit in step 7.

| | SCARLET | CellTypist |
|---|---|---|
| T0 | <img src="../07_differential_trajectory/scarlet/figures/T0_UMAP_A_slingshot_scarlet_by_genotype.png" width="400"> | <img src="../07_differential_trajectory/celltypist/figures/T0_UMAP_A_slingshot_celltypist_by_genotype.png" width="400"> |
| T1 | <img src="../07_differential_trajectory/scarlet/figures/T1_UMAP_A_slingshot_scarlet_by_genotype.png" width="400"> | <img src="../07_differential_trajectory/celltypist/figures/T1_UMAP_A_slingshot_celltypist_by_genotype.png" width="400"> |
| T2 | <img src="../07_differential_trajectory/scarlet/figures/T2_UMAP_A_slingshot_scarlet_by_genotype.png" width="400"> | <img src="../07_differential_trajectory/celltypist/figures/T2_UMAP_A_slingshot_celltypist_by_genotype.png" width="400"> |
| T3 | <img src="../07_differential_trajectory/scarlet/figures/T3_UMAP_A_slingshot_scarlet_by_genotype.png" width="400"> | <img src="../07_differential_trajectory/celltypist/figures/T3_UMAP_A_slingshot_celltypist_by_genotype.png" width="400"> |
| T4 | <img src="../07_differential_trajectory/scarlet/figures/T4_UMAP_A_slingshot_scarlet_by_genotype.png" width="400"> | <img src="../07_differential_trajectory/celltypist/figures/T4_UMAP_A_slingshot_celltypist_by_genotype.png" width="400"> |

T0-T2 give the same picture with the two annotations: root stem cells and one lineage to NSC in both
genotypes. From T3 they differ: with SCARLET CTT has one lineage at T3 and two at T4, with CellTypist
three and four. PAT ends in NSC at T3 with both (with CellTypist a second curve, almost on top of
the first, ends in G2M/S NPCs).

<details>
<summary>Previous version: one curve for CTT and PAT together, first labelling, days 0-8</summary>

Fitted with `scripts/slingshot_pseudotime.R` and `scripts/slingshot_tSNE.R` on the first CellTypist
labels (stem cells 1 + 2 merged as the root, neuroectodermal-like cells, NSC). Kept for reference;
it is replaced by the per-genotype fits above.

| | UMAP_A | t-SNE |
|---|---|---|
| Day 0 | <img src="figures/T0_pseudotime_UMAP_A.png" width="400"> | <img src="figures/T0_pseudotime_tSNE.png" width="400"> |
| Day 5 | <img src="figures/T1_pseudotime_UMAP_A.png" width="400"> | <img src="figures/T1_pseudotime_tSNE.png" width="400"> |
| Day 8 | <img src="figures/T2_pseudotime_UMAP_A.png" width="400"> | <img src="figures/T2_pseudotime_tSNE.png" width="400"> |

</details>

## Sensitivity analysis: Harmony on the sequencing run

*Work in progress and exploratory: the joint map and its Harmony correction are still being studied, and the
labels used here are being updated (see [step 2](../02_celltypeannotation)).*

The maps above keep the two runs apart on purpose. To see how much of the picture depends on that
choice, the five days of each genotype were put in one joint map (`scripts/monocle3_joint_map.R`: the five
libraries merged without integration, 2,000 variable genes, 30 PCs) and the 30 PCs were corrected with Harmony
(Korsunsky et al. 2019, *Nat Methods* 16:1289-1296, doi:10.1038/s41592-019-0619-0), with the
sequencing run as the only covariate. Here the batch is the run, days 0-8 against days 13-20 on two
rounds of differentiation; CTT and PAT are never in the same map.

```
joint map of one genotype (T0-T4, no integration, 30 PCs)
 ├── uncorrected 30 PCs ──┐
 └── Harmony (run) ───────┤
                          ├── UMAP, same function and seed ── run mixing of the neighbours
                          └── monocle3 graph + pseudotime, root = T0 stem cells
```

| Choice | What | Why |
|---|---|---|
| Input | the 30 PCs of the joint map of one genotype | the PCA the uncorrected joint map is built on, so the correction is the only change |
| Covariate | `vars_use = "run"`: run 1 = days 0, 5, 8; run 2 = days 13, 20 | the run is the split that separates the cells in the merged map |
| Parameters | Harmony 2.0.5, all defaults | a first check, with nothing tuned toward a wanted result |
| UMAP | `uwot::umap` (30 neighbours, `min_dist` 0.3, cosine) on the corrected and on the uncorrected PCs, same seed | the two maps differ only by the correction; the Seurat UMAP stored in the object is not used |
| Run mixing | for each cell, the fraction of its 29 nearest neighbours in PC space that come from the other run | an ad hoc summary; the standard alternatives are kBET (Büttner et al. 2019, *Nat Methods* 16:43-49) and the LISI score introduced in the Harmony paper |
| Pseudotime | monocle3 `cluster_cells`, `learn_graph(use_partition = FALSE)`, root = the graph node closest to most of the day-0 stem cells, on each of the two UMAPs | the same settings on both maps, so a change in the order of the cells comes from the correction |
| Identities | CellTypist `type` of the two retrained models | the labels used for the root and for the colours |

**What the correction changes**

| | CTT uncorrected | CTT Harmony | PAT uncorrected | PAT Harmony |
|---|---|---|---|---|
| Neighbours from the other run, run 1 cells (mean) | 0.007 | 0.024 | 0.004 | 0.011 |
| Neighbours from the other run, run 2 cells (mean) | 0.004 | 0.011 | 0.002 | 0.006 |
| Day-20 cells with pseudotime below the day-13 median | 7.8% | 86.3% | 26.1% | 5.4% |
| Spearman correlation with the pseudotime of `monocle3_joint_map.R` | 0.972 | 0.754 | | 0.971 |

With two runs of about the same size, full mixing would give about 0.5 (0.50 in CTT, 0.49-0.51 in
PAT). The third row is an ad hoc check of the order of the two late days on each monocle3 graph: low
values mean that most day-20 cells come after day 13. The last row compares the order of the cells by
rank, since the two maps have different scales; the CTT uncorrected value is a control of the pipeline
(the same cells, no correction, UMAP and graph recomputed by script 05), so the drop to 0.754 comes from
the correction.

Neighbours from the other run, mean per timepoint, uncorrected → Harmony:

| | T0 | T1 | T2 | T3 | T4 |
|---|---|---|---|---|---|
| CTT | 0.001 → 0.003 | 0.005 → 0.016 | 0.016 → 0.053 | 0.004 → 0.009 | 0.004 → 0.013 |
| PAT | 0.004 → 0.016 | 0.002 → 0.005 | 0.005 → 0.012 | 0.001 → 0.004 | 0.002 → 0.008 |

The values rise about threefold but stay near zero. The cells that move most are at T2 in CTT, the day
just before the change of run, and at T0 in PAT.

## Reading the Harmony maps

- The correction does not merge the two runs. The fraction of neighbours from the other run stays
  below 0.03 in both genotypes, against about 0.5 for full mixing; the cells of the two runs move
  closer but stay in separate regions of the map.
- The run covariate is also the developmental split. No day was sequenced in both runs, so nothing
  in the data tells Harmony which part of the difference between the runs is technical and which is
  five days of development; whatever it removes, it removes both.
- The effect on the pseudotime depends on the genotype. In CTT the corrected graph puts most day-20
  cells before the day-13 median (86.3% against 7.8% without correction); in PAT it separates the two
  days better (5.4% against 26.1%).
- Pseudotime values are distances on one map. They are compared between days inside a map, never
  between the corrected and the uncorrected map, which have different scales.

**Decision.** The uncorrected maps stay the reference for trajectories and pseudotime. Slingshot was also
tried on the corrected map with all five days; the curves did not add anything readable to the monocle3
graph, so they are not shown. The
corrected map is kept as a sensitivity analysis, and at most it is used to show where the identities
sit.

**CTT**

<img src="figures/CTT_uncorrectedUMAP_monocle3_UMAP_day.png" width="600">

<img src="figures/CTT_harmony_vs_uncorrected_day.png" width="800">

<img src="figures/CTT_harmony_vs_uncorrected_type.png" width="800">

| Pseudotime, uncorrected map | Pseudotime, Harmony map |
|---|---|
| <img src="figures/CTT_uncorrectedUMAP_monocle3_UMAP_pseudotime.png" width="400"> | <img src="figures/CTT_harmony_monocle3_UMAP_pseudotime.png" width="400"> |

**PAT**

<img src="figures/PAT_uncorrectedUMAP_monocle3_UMAP_day.png" width="600">

<img src="figures/PAT_harmony_vs_uncorrected_day.png" width="800">

<img src="figures/PAT_harmony_vs_uncorrected_type.png" width="800">

| Pseudotime, uncorrected map | Pseudotime, Harmony map |
|---|---|
| <img src="figures/PAT_uncorrectedUMAP_monocle3_UMAP_pseudotime.png" width="400"> | <img src="figures/PAT_harmony_monocle3_UMAP_pseudotime.png" width="400"> |

## Run it

From the project folder, after steps 1 and 2. The script loops over the two genotypes and the two
runs on its own:

```r
Rscript 03_trajectory/scripts/monocle3_trajectory.R
```

Slingshot, after `02_celltypeannotation/celltypist/scripts/05_tsne.R`:

```r
source("03_trajectory/scripts/slingshot_pseudotime.R")
source("03_trajectory/scripts/slingshot_tSNE.R")
```

Joint map of the five days, once per genotype (input of the Harmony scripts):

```r
Rscript 03_trajectory/scripts/monocle3_joint_map.R CTT
Rscript 03_trajectory/scripts/monocle3_joint_map.R PAT
```

Harmony sensitivity analysis, after the joint map of the five days of each genotype
(`results/monocle3/<geno>/<geno>_monocle3_cds.rds`) and the CellTypist labels of the two retrained
models. Script 04 is run once per genotype, script 05 once per genotype and map
(`emb <- "Harmony (run)"`, then `emb <- "uncorrected"`):

```r
source("03_trajectory/scripts/04_harmony_joint_map.R")
source("03_trajectory/scripts/05_harmony_monocle3_pseudotime.R")
```

R with monocle3, slingshot, harmony (2.0.5), uwot, Seurat, SingleCellExperiment, igraph, ggplot2,
ggrepel, patchwork.
