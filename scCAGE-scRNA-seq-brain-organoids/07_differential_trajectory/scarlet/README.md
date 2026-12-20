# 7a. Differential trajectory on the SCARLET identities

Main analysis of [step 7](..). Identities: SCARLET best call after 10 draws, one transfer per library
([step 2b](../../02_celltypeannotation/scarlet), `labels/T<t>_SCARLET_best_labels.csv`). Cells refused by
SCARLET (`unassigned`) are left out of every fit and drawn in grey. Rules and reading are in the
[README of step 7](..).

## Cells in the fits

| Day | Unassigned left out, CTT / PAT | Cells in the common fit, CTT / PAT |
|---|---|---|
| T0 | 3,163 / 2,907 | 5,578 / 6,023 |
| T1 | 2,145 / 1,827 | 7,221 / 6,630 |
| T2 | 2,840 / 1,145 | 6,486 / 6,108 |
| T3 | 4,749 / 2,717 | 9,296 / 10,795 |
| T4 | 2,753 / 3,762 | 10,577 / 8,758 |

Unassigned cells plus cells in the common fit give the cells of each library, except for the identities
below 20 cells in the timepoint: T3, stem cells and ventral progenitors and neurons (8 CTT, 5 PAT cells);
T4, stem cells (18 PAT cells). In the fits per genotype the 20 cells are counted within the genotype, so
for example the 6 CTT neuroectodermal-like cells of T1 are left out there.

## One fit per genotype (scripts 01, 03, 04)

| Day | Genotype | Root | Lineages (end identity, curve length in PC units) |
|---|---|---|---|
| T0 | CTT | stem cells | NSC (110.9) |
| T0 | PAT | stem cells | NSC (104.5) |
| T1 | CTT | stem cells | NSC, stem cells > NSC (84.1) |
| T1 | PAT | stem cells | NSC (68.5) |
| T2 | CTT | stem cells | NSC (70.0) |
| T2 | PAT | stem cells | NSC (54.6) |
| T3 | CTT | neuroectodermal-like cells | mesenchymal-like cells, through NSC, G2M/S NPCs, radial glia, midbrain/hindbrain (131.2) |
| T3 | PAT | neuroectodermal-like cells | NSC (96.3) |
| T4 | CTT | NSC | midbrain/hindbrain (104.7); mesenchymal-like cells (94.9) |
| T4 | PAT | neuroectodermal-like cells | ventral progenitors and neurons (107.8); mesenchymal-like cells (76.3) |

Full table: `tables/per_genotype_lineages_T01234.csv`. The two fits of a day have their own root and
length, so their colour scales are not compared.

## Common fit (scripts 02, 05-09)

| Day | Root | Lineages (end identity, length) | KS statistic | Median CTT / PAT | Beyond 0.5, CTT / PAT |
|---|---|---|---|---|---|
| T0 | stem cells | NSC (107.3) | 0.054 | 0.212 / 0.218 | 5.3% / 5.6% |
| T1 | stem cells | NSC (83.4) | 0.353 | 0.255 / 0.153 | 31.7% / 5.9% |
| T2 | stem cells | NSC (60.4) | 0.507 | 0.305 / 0.420 | 17.3% / 7.0% |
| T3 | neuroectodermal-like cells | mesenchymal-like cells (134.2) | 0.946 | 0.545 / 0.383 | 75.8% / 0.1% |
| T4 | neuroectodermal-like cells | midbrain/hindbrain (121.1); mesenchymal-like cells (100.3) | 0.752 | 0.615 / 0.481 | 93.7% / 39.0% |

T4, cells per branch group and per branch:

| Group | CTT | PAT | KS statistic | Median CTT / PAT |
|---|---|---|---|---|
| before the split | 6,354 (60.1%) | 8,149 (93.0%) | | |
| only midbrain/hindbrain | 3,138 (29.7%) | 559 (6.4%) | 0.263 | 0.657 / 0.783 |
| only mesenchymal-like cells | 1,085 (10.3%) | 50 (0.6%) | 0.851 | 0.726 / 0.551 |

Trunk check at T4 (script 09, `tables/trunk_check_T4.csv`): the cells before the split have a median
pseudotime of 0.591 (CTT) and 0.477 (PAT), below the cells on one branch only, and the median distance
between their projections on the two lineages is 2.4 (CTT) and 0.39 (PAT) PC units, against lineages
of 100-121: they sit on a shared trunk. The T3 rows of the script output are left out, as the T3 fit
has one lineage.

Median pseudotime per identity: `tables/common_fit_identity_medians_T01234.csv`. At T4 PAT is behind
in every identity present in both genotypes (for example NSC 0.559 / 0.466, radial glia 0.624 / 0.551).

**Reading.** T3 has no branch with these identities: slingshot puts all the CTT identities in one row
on the minimum spanning tree, so the fit has one lineage. That does not make differentiation linear: the
midbrain/hindbrain and mesenchymal-like cells are far apart on the map, and the curve drawn on UMAP_A
crosses empty regions. On the single lineage, 0.1% of the PAT cells are beyond 0.5 against 75.8% of
CTT. At T4 the few PAT cells on the midbrain/hindbrain branch sit further along than the CTT cells of
that branch (medians 0.783 and 0.657), while on the whole trajectory PAT is behind.

## Figures

| | One fit per genotype, slingPseudotime | Identities, curves of each genotype |
|---|---|---|
| T0 | <img src="figures/T0_UMAP_A_slingshot_scarlet_by_genotype.png" width="400"> | |
| T1 | <img src="figures/T1_UMAP_A_slingshot_scarlet_by_genotype.png" width="400"> | <img src="figures/T1_UMAP_A_SCARLET_by_genotype.png" width="400"> |
| T2 | <img src="figures/T2_UMAP_A_slingshot_scarlet_by_genotype.png" width="400"> | <img src="figures/T2_UMAP_A_SCARLET_by_genotype.png" width="400"> |
| T3 | <img src="figures/T3_UMAP_A_slingshot_scarlet_by_genotype.png" width="400"> | <img src="figures/T3_UMAP_A_SCARLET_by_genotype.png" width="400"> |
| T4 | <img src="figures/T4_UMAP_A_slingshot_scarlet_by_genotype.png" width="400"> | <img src="figures/T4_UMAP_A_SCARLET_by_genotype.png" width="400"> |

| | Common fit, slingPseudotime | Identities, common curves | Cumulative distribution, all cells |
|---|---|---|---|
| T0 | <img src="figures/T0_UMAP_A_slingshot_scarlet_rootstem.png" width="300"> | <img src="figures/T0_UMAP_A_SCARLET_common_fit_rootstem.png" width="300"> | <img src="figures/T0_ecdf_common_fit_all_cells.png" width="300"> |
| T1 | <img src="figures/T1_UMAP_A_slingshot_scarlet_rootstem.png" width="300"> | <img src="figures/T1_UMAP_A_SCARLET_common_fit_rootstem.png" width="300"> | <img src="figures/T1_ecdf_common_fit_all_cells.png" width="300"> |
| T2 | <img src="figures/T2_UMAP_A_slingshot_scarlet_rootstem.png" width="300"> | <img src="figures/T2_UMAP_A_SCARLET_common_fit_rootstem.png" width="300"> | <img src="figures/T2_ecdf_common_fit_all_cells.png" width="300"> |
| T3 | <img src="figures/T3_UMAP_A_slingshot_scarlet_rootstem.png" width="300"> | <img src="figures/T3_UMAP_A_SCARLET_common_fit_rootstem.png" width="300"> | <img src="figures/T3_ecdf_common_fit_all_cells.png" width="300"> |
| T4 | <img src="figures/T4_UMAP_A_slingshot_scarlet_rootstem.png" width="300"> | <img src="figures/T4_UMAP_A_SCARLET_common_fit_rootstem.png" width="300"> | <img src="figures/T4_ecdf_common_fit_all_cells.png" width="300"> |

T4, cumulative distribution per branch (cells on one branch only):

<img src="figures/T4_ecdf_common_fit_branch_cells.png" width="800">

## Run it

From the project folder, after steps 1 and 2b. Each fit takes a few minutes.

```
Rscript 07_differential_trajectory/scarlet/scripts/01_slingshot_per_genotype.R 0 1 2 3 4
Rscript 07_differential_trajectory/scarlet/scripts/02_common_fit.R 0 1 2 3 4
Rscript 07_differential_trajectory/scarlet/scripts/03_maps_per_genotype.R
Rscript 07_differential_trajectory/scarlet/scripts/04_identity_maps_per_genotype.R 1 2 3 4
Rscript 07_differential_trajectory/scarlet/scripts/05_common_fit_maps.R 0 1 2 3 4
Rscript 07_differential_trajectory/scarlet/scripts/06_common_fit_identity_maps.R 0 1 2 3 4
Rscript 07_differential_trajectory/scarlet/scripts/07_common_fit_progression.R 0 1 2 3 4
Rscript 07_differential_trajectory/scarlet/scripts/08_identity_medians.R
Rscript 07_differential_trajectory/scarlet/scripts/09_trunk_check_T3_T4.R
```
