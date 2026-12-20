# 7. Differential trajectory: CTT versus PAT with slingshot

Within each timepoint, where do the cells of the two genotypes sit along the same trajectory? The
cells of CTT and PAT are fitted together with slingshot, so that one value of pseudotime is the same
point of the trajectory in both genotypes, and then the two distributions are compared. One fit per
genotype is also drawn, to see the shape of each trajectory on its own. Cells and maps come from
[step 1](../01_preprocessing), identities from [step 2](../02_celltypeannotation).

The same workflow is run twice, on the two annotations of step 2:

| Folder | Identities | Role |
|---|---|---|
| [scarlet](scarlet) | SCARLET, best call after 10 draws, one transfer per library; cells refused by SCARLET are `unassigned` | main analysis |
| [celltypist](celltypist) | CellTypist, the two retrained models (stem-cell threshold 0.1); cells below the threshold are `Unassigned` | robustness check |

Each folder has its own README, `scripts/` (01-09, the same steps), `figures/` and `tables/`.

*Work in progress: the analysis is still being studied and several parts are exploratory.*

## Workflow

```
T<t>_joint.rds (50 PCs, UMAP_A) + labels of the timepoint
  ├─ 01_slingshot_per_genotype.R      one fit per genotype, T0-T4 (shape of each trajectory)
  │    ├─ 03_maps_per_genotype.R          maps coloured by slingPseudotime
  │    └─ 04_identity_maps_per_genotype.R identities with the curves of each genotype
  └─ 02_common_fit.R                  one fit for CTT and PAT together, T0-T4 (comparison)
       ├─ 05_common_fit_maps.R            maps coloured by slingPseudotime, one scale (T0 only)
       ├─ 06_common_fit_identity_maps.R   identities with the common curves (T0 only)
       ├─ 07_common_fit_progression.R     cumulative distributions, KS statistic, cells per branch group
       ├─ 08_identity_medians.R           median pseudotime of each identity per genotype
       └─ 09_trunk_check_T3_T4.R          are the cells on more than one lineage on a shared trunk?
```

## Rules, the same for both annotations

| Choice | What | Why |
|---|---|---|
| Space | curves fitted on the 50 PCs of the joint object, only drawn on UMAP_A with `embedCurves` | UMAP distorts the distances between groups of cells |
| Identities | every identity with at least 20 cells (in the genotype for the separate fits, in the timepoint for the common fit); unassigned cells always left out and drawn in grey | a handful of cells should not open a branch; the SCARLET documentation does not suggest using refused cells as a group |
| Root | the earliest of stem cells > neuroectodermal-like cells > NSC with at least 20 cells | the same rule every day; from T3 the stem cells are below 20 cells with both annotations, so the common fits start from neuroectodermal-like cells |
| Pseudotime | `slingPseudotime` on each lineage, weighted by `slingCurveWeights(as.probs = TRUE)`, divided by the longest lineage of the day (0-1) | the values `condiments::progressionTest` works on; one scale per day, so values are compared between genotypes within a day, not between days |
| Comparison | weighted cumulative distributions of the two genotypes and their KS statistic (largest vertical distance) | descriptive: the cells of one organoid are not independent, so no p-value is read |
| Branch groups | `slingBranchID`: a cell belongs to every lineage where its weight is at least 1/L | a slingshot function instead of an ad hoc margin |
| Seed | 101010 | |

## Is one common trajectory adequate? (topologyTest, CellTypist identities)

The condiments workflow (Roux de Bézieux et al. 2024) starts with a topology test. It was run on the
CellTypist identities, with every argument at its default (KS_mean, threshold 0.01, 100 permutations);
the statistic is net of the 0.01 threshold, alpha = 0.01. The fits of this test used root NSC at T3-T4,
the rule in use at the time. Scripts in [celltypist/scripts/topology_test](celltypist/scripts/topology_test).

| Timepoint | Cells in the common fit | Lineages | KS_mean | p-value | H0 |
|---|---|---|---|---|---|
| T0 | 16,776 | 1 | 0.0056 | 0.954 | not rejected |
| T1 | 16,725 | 1 | 0.028 | 3.0e-06 | rejected |
| T2 | 16,125 | 1 | 0.132 | < 2.2e-16 | rejected |
| T3 | 25,868 | 4 | not computable | | |
| T4 | 24,794 | 4 | 0.369 | < 2.2e-16 | rejected |
| T4, without radial glia and ventral progenitors | 23,687 | 4 | 0.253 | < 2.2e-16 | rejected |

At T3 the test stopped with an error while refitting the permuted trajectories (PAT has 0 cells in
mesenchymal-like cells, 15 in midbrain/hindbrain and 8 in radial glia). From T1 on, one common
trajectory is therefore not supported by the test, and the common fit is used as a **description**: one
scale of pseudotime on which the positions of the two genotypes can be compared, not a test of a shared
trajectory. For the same reason the common curves are drawn on the maps only at T0: from T1, the
same curves on CTT and PAT would draw one trajectory where the test rejects it. The topologyTest was
run on the CellTypist identities; the same rule is applied to SCARLET.

## Main results, the two annotations side by side

All cells on the common fit (from `tables/common_fit_ecdf_summary_T01234.csv` of each folder):

| Day | KS SCARLET | KS CellTypist | Median CTT / PAT, SCARLET | Median CTT / PAT, CellTypist | Ahead |
|---|---|---|---|---|---|
| T0 | 0.054 | 0.030 | 0.212 / 0.218 | 0.284 / 0.297 | neither |
| T1 | 0.353 | 0.351 | 0.255 / 0.153 | 0.279 / 0.162 | CTT |
| T2 | 0.507 | 0.482 | 0.305 / 0.420 | 0.244 / 0.329 | PAT |
| T3 | 0.946 | 0.933 | 0.545 / 0.383 | 0.653 / 0.507 | CTT |
| T4 | 0.752 | 0.758 | 0.615 / 0.481 | 0.564 / 0.423 | CTT |

Shape of the common fit:

| Day | SCARLET | CellTypist |
|---|---|---|
| T0-T2 | root stem cells, one lineage to NSC | the same |
| T3 | root neuroectodermal-like cells, **one lineage** that runs through NSC, G2M/S NPCs, radial glia and midbrain/hindbrain to mesenchymal-like cells | root neuroectodermal-like cells, **three branches**: midbrain/hindbrain, radial glia, mesenchymal-like cells |
| T4 | root neuroectodermal-like cells, two branches: midbrain/hindbrain, mesenchymal-like cells; 60.1% of CTT and 93.0% of PAT before the split | root neuroectodermal-like cells, three branches: ventral progenitors and neurons, radial glia, mesenchymal-like cells; 59.8% of CTT and 94.0% of PAT before the split |

## Reading the results

- **Robust to the annotation**: the direction and the size of the shift of all cells (T0 none, T1 CTT
  ahead, T2 PAT ahead, T3-T4 CTT ahead, KS statistics within 0.025 of each other), the single lineage of
  T0-T2, and at T3-T4 PAT sitting in the early part of the trajectory.
- **Not robust**: the shape of T3 (one lineage with SCARLET, three CTT branches with CellTypist), the
  branches of T4 and the KS statistics computed per branch. These are presented as a description.
- The medians are on each fit's own 0-1 scale: a fit with different lineages has a different longest
  lineage, so the medians of the two annotations are not compared with each other, only the order of
  the genotypes.
- T2: PAT is not simply further along. CTT has more cells at both ends of the curve (stem cells and NSC),
  PAT is concentrated on the neuroectodermal-like cells in the middle.
- Pseudotime is the distance from a root that we chose, along a curve fitted in PC space: it is not a
  clock. Curves are fitted in 50 PCs and only projected on UMAP_A, so loops and long jumps on the maps
  (T3-T4) are a property of the projection.
- One library per genotype per timepoint: the test unit would be the cell, so differences are described,
  not tested.

## Run it

From the project folder, after steps 1 and 2: the commands are in the README of each folder.
R with slingshot (2.20.0), SingleCellExperiment, ggplot2, patchwork; condiments (1.20.0) for the
topology test.

## References

- Roux de Bézieux H, Van den Berge K, Street K, Dudoit S. Trajectory inference across multiple conditions
  with condiments. *Nat Commun* 15, 833 (2024). https://doi.org/10.1038/s41467-024-44823-0
- Street K, Risso D, Fletcher RB, Das D, et al. Slingshot: cell lineage and pseudotime inference for
  single-cell transcriptomics. *BMC Genomics* 19, 477 (2018). https://doi.org/10.1186/s12864-018-4772-0

Previous: [6. Allele-specific expression](../06_allele_specific)
