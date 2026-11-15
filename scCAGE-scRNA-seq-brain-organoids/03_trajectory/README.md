# 3. Trajectory and pseudotime with monocle3 and slingshot

One map per genotype **and per sequencing run**, with a principal graph and a pseudotime, then a
slingshot curve inside each early timepoint. Cells, counts and labels come from
[step 1](../01_preprocessing) and [step 2](../02_celltypist).

## Why the days are not all in one map

The ten libraries were sequenced in two runs, about seven months apart: days 0, 5 and 8 in the
first, days 13 and 20 in the second, on organoids of a different differentiation batch. No timepoint
was sequenced in both runs, so "run 1 versus run 2" and "day 8 versus day 13" are the same split of
the cells: in a merged map the step between them carries the batch, five days of development and the
change of organoid at once, and nothing in the data says how much of it is which. On such a map the
cells of the two runs sit as two islands with no bridge, and a pseudotime that crosses the gap
measures a distance that has no meaning.

Each run therefore gets its own map, so that only days that share a run are compared.

## Pipeline

| Step | What | Why |
|---|---|---|
| Merge | the QC-passed cells of one genotype and one run, no integration | one object per genotype x run, so the pseudotime runs over days that are comparable |
| Map | NormalizeData, 2,000 variable genes (vst), ScaleData, PCA (30 PCs), UMAP | the Seurat workflow of the Sanbomics monocle3 tutorial |
| Graph | `cluster_cells`, `learn_graph(use_partition = FALSE)` | one connected trajectory, without separating the days into partitions |
| Root | run 1: the graph node closest to most of the day-0 stem cells; run 2: the same, on the day-13 NSC | stem cells are essentially gone after day 8, and NSC is the starting identity already used for slingshot at the late days |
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

## Slingshot inside each early timepoint

A second, simpler view: one principal curve per timepoint, CTT and PAT together, through the early
cell types only (stem cells to neuroectodermal-like cells to NSC). Code as in OSCA.advanced, chapter
"Trajectory Analysis" (slingshot). Each timepoint is a pair of libraries from the same run, so this
view is not affected by the split above.

| Choice | What | Why |
|---|---|---|
| Space | the curve is fitted on the 50 PCs of the joint object (the same PCA as UMAP_A) and only drawn on UMAP_A and on the t-SNE with `embedCurves` | UMAP and t-SNE distort the distances between groups of cells |
| Cells | stem cells 1 + 2 merged as the root (`start.clus`), neuroectodermal-like cells, NSC; Unassigned, organoid-only types and stem cells 3 (3-6 cells) in grey | the trajectory is drawn only through the types expected at these stages |
| Several lineages | pseudotime = mean over the lineages of a cell | as in OSCA |
| Timepoints | days 0, 5 and 8 | at days 13 and 20 the early types are almost gone; the monocle3 maps above cover all five days |

CTT and PAT share the curve of their timepoint, so their pseudotime values are on the same scale
inside a timepoint, not across timepoints. This is the view to use when comparing the two genotypes:
the monocle3 maps put them in separate spaces.

| | UMAP_A | t-SNE |
|---|---|---|
| Day 0 | <img src="figures/T0_pseudotime_UMAP_A.png" width="400"> | <img src="figures/T0_pseudotime_tSNE.png" width="400"> |
| Day 5 | <img src="figures/T1_pseudotime_UMAP_A.png" width="400"> | <img src="figures/T1_pseudotime_tSNE.png" width="400"> |
| Day 8 | <img src="figures/T2_pseudotime_UMAP_A.png" width="400"> | <img src="figures/T2_pseudotime_tSNE.png" width="400"> |

## Run it

From the project folder, after steps 1 and 2. The script loops over the two genotypes and the two
runs on its own:

```r
Rscript 03_trajectory/scripts/monocle3_trajectory.R
```

Slingshot, after `02_celltypist/scripts/05_tsne.R`:

```r
source("03_trajectory/scripts/slingshot_pseudotime.R")
source("03_trajectory/scripts/slingshot_tSNE.R")
```

R with monocle3, slingshot, Seurat, SingleCellExperiment, igraph, ggplot2, ggrepel, patchwork.
