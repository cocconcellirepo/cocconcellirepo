# 7b. Differential trajectory on the CellTypist identities (robustness check)

The same workflow as [7a](../scarlet), with the same scripts and parameters, on the CellTypist
identities of [step 2a](../../02_celltypeannotation/celltypist) (two retrained models, stem-cell
threshold 0.1, column `type`). `Unassigned` cells are left out of every fit and drawn in grey. The
question is whether the conclusions depend on how the identities are assigned; the comparison of the two
annotations is in the [README of step 7](..). The topology test of condiments, run on these identities,
is in [scripts/topology_test](scripts/topology_test).

## One fit per genotype (scripts 01, 03, 04)

| Day | Genotype | Root | Lineages (end identity, curve length in PC units) |
|---|---|---|---|
| T0 | CTT / PAT | stem cells | NSC (102.1 / 96.1) |
| T1 | CTT / PAT | stem cells | NSC (83.4 / 69.5) |
| T2 | CTT / PAT | stem cells | NSC (78.2 / 58.6) |
| T3 | CTT | neuroectodermal-like cells | radial glia (117.1); midbrain/hindbrain (157.8); mesenchymal-like cells (127.5) |
| T3 | PAT | neuroectodermal-like cells | NSC (102.4); G2M/S NPCs (104.5), the two curves almost overlap (22 PAT cells on the second only) |
| T4 | CTT | neuroectodermal-like cells | ventral progenitors and neurons (118.1); G2M/S NPCs (89.3); radial glia (92.1); mesenchymal-like cells (99.5) |
| T4 | PAT | neuroectodermal-like cells | midbrain/hindbrain (117.7); G2M/S NPCs (83.5); mesenchymal-like cells (85.2) |

Full table: `tables/per_genotype_lineages_T01234.csv`.

## Common fit (scripts 02, 05-09)

| Day | Cells CTT / PAT | Root | Lineages (end identity, length) | KS statistic | Median CTT / PAT |
|---|---|---|---|---|---|
| T0 | 8,337 / 8,439 | stem cells | NSC (99.5) | 0.030 | 0.284 / 0.297 |
| T1 | 8,786 / 7,939 | stem cells | NSC (81.0) | 0.351 | 0.279 / 0.162 |
| T2 | 9,004 / 7,121 | stem cells | NSC (68.7) | 0.482 | 0.244 / 0.329 |
| T3 | 12,862 / 13,006 | neuroectodermal-like cells | midbrain/hindbrain (144.8); radial glia (115.8); mesenchymal-like cells (122.1) | 0.933 | 0.653 / 0.507 |
| T4 | 12,490 / 12,304 | neuroectodermal-like cells | ventral progenitors and neurons (103.0); radial glia (84.2); mesenchymal-like cells (86.2) | 0.758 | 0.564 / 0.423 |

Cells per branch group (`slingBranchID`) and per branch:

| Day | Group | CTT | PAT | KS statistic | Median CTT / PAT |
|---|---|---|---|---|---|
| T3 | before the split | 7,686 (59.8%) | 12,986 (99.8%) | | |
| T3 | between branches | 162 (1.3%) | 1 (0.0%) | | |
| T3 | only midbrain/hindbrain | 2,673 (20.8%) | 13 (0.1%) | | 0.802 / - |
| T3 | only radial glia | 560 (4.4%) | 6 (0.0%) | | 0.761 / - |
| T3 | only mesenchymal-like cells | 1,781 (13.8%) | 0 | | 0.782 / - |
| T4 | before the split | 7,475 (59.8%) | 11,565 (94.0%) | | |
| T4 | between branches | 1,415 (11.3%) | 74 (0.6%) | | |
| T4 | only ventral progenitors and neurons | 1,355 (10.8%) | 448 (3.6%) | 0.193 | 0.831 / 0.762 |
| T4 | only radial glia | 2,174 (17.4%) | 192 (1.6%) | 0.920 | 0.551 / 0.469 |
| T4 | only mesenchymal-like cells | 71 (0.6%) | 25 (0.2%) | 0.513 | 0.591 / 0.487 |

At T3 PAT has fewer than 20 cells on every branch, so no PAT curve and no KS statistic per branch.
Trunk check (script 09, `tables/trunk_check_T34.csv`): the median distance between the projections of
a trunk cell on its lineages is 0.87 (PAT) and 4.3 (CTT) PC units at T3, 0.56 and 3.6 at T4.

**Reading.** At T3 CTT spreads over three branches and PAT stays before the split (99.8%), with the
same shift on all cells as with SCARLET. With SCARLET the same T3 cells give one lineage instead of three
branches, and at T4 the branches differ between the two annotations, while the trunk holds the same
fraction of cells (about 60% of CTT and 93-94% of PAT).

## Figures

| | One fit per genotype, slingPseudotime | Identities, curves of each genotype |
|---|---|---|
| T0 | <img src="figures/T0_UMAP_A_slingshot_celltypist_by_genotype.png" width="400"> | |
| T1 | <img src="figures/T1_UMAP_A_slingshot_celltypist_by_genotype.png" width="400"> | <img src="figures/T1_UMAP_A_CellTypist_by_genotype.png" width="400"> |
| T2 | <img src="figures/T2_UMAP_A_slingshot_celltypist_by_genotype.png" width="400"> | <img src="figures/T2_UMAP_A_CellTypist_by_genotype.png" width="400"> |
| T3 | <img src="figures/T3_UMAP_A_slingshot_celltypist_by_genotype.png" width="400"> | <img src="figures/T3_UMAP_A_CellTypist_by_genotype.png" width="400"> |
| T4 | <img src="figures/T4_UMAP_A_slingshot_celltypist_by_genotype.png" width="400"> | <img src="figures/T4_UMAP_A_CellTypist_by_genotype.png" width="400"> |

| | Common fit, slingPseudotime | Identities, common curves | Cumulative distribution, all cells |
|---|---|---|---|
| T0 | <img src="figures/T0_UMAP_A_slingshot_celltypist_rootstem.png" width="300"> | <img src="figures/T0_UMAP_A_CellTypist_common_fit_rootstem.png" width="300"> | <img src="figures/T0_ecdf_common_fit_all_cells.png" width="300"> |
| T1 | <img src="figures/T1_UMAP_A_slingshot_celltypist_rootstem.png" width="300"> | <img src="figures/T1_UMAP_A_CellTypist_common_fit_rootstem.png" width="300"> | <img src="figures/T1_ecdf_common_fit_all_cells.png" width="300"> |
| T2 | <img src="figures/T2_UMAP_A_slingshot_celltypist_rootstem.png" width="300"> | <img src="figures/T2_UMAP_A_CellTypist_common_fit_rootstem.png" width="300"> | <img src="figures/T2_ecdf_common_fit_all_cells.png" width="300"> |
| T3 | <img src="figures/T3_UMAP_A_slingshot_celltypist_rootstem.png" width="300"> | <img src="figures/T3_UMAP_A_CellTypist_common_fit_rootstem.png" width="300"> | <img src="figures/T3_ecdf_common_fit_all_cells.png" width="300"> |
| T4 | <img src="figures/T4_UMAP_A_slingshot_celltypist_rootstem.png" width="300"> | <img src="figures/T4_UMAP_A_CellTypist_common_fit_rootstem.png" width="300"> | <img src="figures/T4_ecdf_common_fit_all_cells.png" width="300"> |

Cumulative distributions per branch (cells on one branch only), T3 and T4:

<img src="figures/T3_ecdf_common_fit_branch_cells.png" width="800">

<img src="figures/T4_ecdf_common_fit_branch_cells.png" width="800">

## Run it

From the project folder, after steps 1 and 2a.

```
Rscript 07_differential_trajectory/celltypist/scripts/01_slingshot_per_genotype.R 0 1 2 3 4
Rscript 07_differential_trajectory/celltypist/scripts/02_common_fit.R 0 1 2 3 4
Rscript 07_differential_trajectory/celltypist/scripts/03_maps_per_genotype.R
Rscript 07_differential_trajectory/celltypist/scripts/04_identity_maps_per_genotype.R 1 2 3 4
Rscript 07_differential_trajectory/celltypist/scripts/05_common_fit_maps.R 0 1 2 3 4
Rscript 07_differential_trajectory/celltypist/scripts/06_common_fit_identity_maps.R 0 1 2 3 4
Rscript 07_differential_trajectory/celltypist/scripts/07_common_fit_progression.R 0 1 2 3 4
Rscript 07_differential_trajectory/celltypist/scripts/08_identity_medians.R
Rscript 07_differential_trajectory/celltypist/scripts/09_trunk_check_T3_T4.R
```

Topology test (hours per timepoint at T3-T4):

```
Rscript 07_differential_trajectory/celltypist/scripts/topology_test/02_common_fit_topologyTest.R 0 1 2 3 4
Rscript 07_differential_trajectory/celltypist/scripts/topology_test/10_topologyTest_T4_shared_groups.R
```
