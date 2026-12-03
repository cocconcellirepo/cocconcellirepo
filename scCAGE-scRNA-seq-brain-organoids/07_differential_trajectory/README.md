# 7. Differential trajectory: CTT versus PAT with slingshot and condiments

Within each timepoint, do the two genotypes follow the same trajectory, and if they do, are their cells
at the same point along it and do they take the branches in the same proportions? We follow the
condiments workflow (Roux de Bézieux et al. 2024): first a topology test decides whether one trajectory
fitted to both genotypes is adequate, then progression and fate selection are tested on the fit that the
topology test allows. Cells and maps come from [step 1](../01_preprocessing); identities are the
CellTypist labels (column `type`) of the two retrained models, one for T0-T2 and one for T3-T4.

*Work in progress: the analysis is still being studied, several parts are exploratory, and the cell labels
it starts from are being updated (see [step 2](../02_celltypeannotation)).*

## Pipeline

```
T<t>_joint.rds (50 PCs, UMAP_A) + T<t>_CellTypist_labels_2models_stemthr0.1.csv
  ├─ scripts/01_slingshot_per_genotype.R       one slingshot fit per genotype, T0-T4
  │     └─ scripts/07_pseudotime_by_lineage.R  T3-T4: one panel per lineage of these fits
  ├─ scripts/02_common_fit_topologyTest.R      one fit for both genotypes + topologyTest, T0-T4
  │     H0 not rejected -> common fit;  rejected -> fits of script 01
  ├─ scripts/03_progression_T0_common_fit.R    T0: progressionTest on the common fit
  ├─ scripts/04_progression_T1_T2_merged_fits.R
  │                                            T1-T2: fits of script 01 joined with merge_sds,
  │                                            pseudotime 0-1 within genotype, progressionTest
  ├─ scripts/05_fate_selection_T3.R            T3: fateSelectionTest on the common fit, cells per branch
  ├─ scripts/06_T3_pseudotime_by_group.R       T3: pseudotime of each branch group, one 0-1 scale
  ├─ scripts/10_topologyTest_T4_shared_groups.R
  │                                            T4: topologyTest without radial glia and ventral progenitors
  ├─ scripts/08_progression_T4_mapped.R        T4: four shared branches paired by hand, pseudotime 0-1
  │                                            within genotype, progressionTest and fateSelectionTest
  └─ scripts/09_T4_mapped_figures.R            T4: cumulative curves, densities, weights, branch groups
```

## Choices

| Choice | What | Why |
|---|---|---|
| Identities | CellTypist `type` of the retrained models; in each fit every identity with at least 20 cells, Unassigned always left out | the same 20-cell rule in every fit, so that a handful of cells does not open a branch |
| Space | curves fitted on the 50 PCs of the joint object and only drawn on UMAP_A with `embedCurves` | as in [step 3](../03_trajectory): UMAP distorts the distances between groups of cells |
| Root | fixed by us: stem cells at T0-T2, NSC at T3-T4 | slingshot needs a start; stem cells are below 20 cells at T3 and absent at T4, and NSC is the most represented identity in both genotypes there |
| Direction at T3-T4 | the branch NSC > neuroectodermal-like cells is read in the opposite direction | with NSC as root, pseudotime on this branch grows towards an identity that comes before NSC in development, so a higher value means further from NSC, not further along differentiation |
| Common or separate fit | `topologyTest` per timepoint, all arguments at their default (KS_mean, threshold 0.01, 100 permutations) | the condiments workflow; in the KRAS case study of the package, conditions are fitted separately when the test rejects and the fits are then joined with `merge_sds` |
| Separate fits | fully independent: each genotype has its own identities (20-cell rule within the genotype) and its own branches | a shared skeleton would draw branches through groups where one genotype has no cells (T3: mesenchymal-like cells 1,585 in CTT, 0 in PAT) |
| Joining T1-T2 | `merge_sds`, one-to-one mapping | at both days each genotype has one lineage through the same three groups; at T3 CTT has three branches and PAT one, so the fits cannot be mapped |
| Pseudotime scale, T1-T2 and T4 | rescaled by hand to 0-1 within each genotype (at T4 on each shared branch) after merging; never on a common fit | `merge_sds(scale = TRUE)` rescales the stored curves, not the per-cell pseudotime that `progressionTest` reads (same values with `TRUE` and `FALSE` on T1, condiments 1.20.0); the CTT curve is longer at both days, and both end in NSC, so 0 and 1 mean the same in the two genotypes |
| Progression statistic | `progressionTest`, method KS: weighted Kolmogorov-Smirnov test of `Ecume::ks_test`, default threshold 0.01 | the statistic is the largest gap between the two cumulative curves minus 0.01 |
| Significance | alpha = 0.01, chosen by us | critical value of the statistic 1.6276 / sqrt(n<sub>CTT</sub> n<sub>PAT</sub> / (n<sub>CTT</sub> + n<sub>PAT</sub>)), from the asymptotic Kolmogorov distribution that `Ecume::ks_test` uses for the p-value; about 0.025 with the cell numbers here |
| Global row | the `All` row of `progressionTest` is a Stouffer z, weighted by the summed cell weights of each lineage | when every lineage p-value sits at the 2.2e-16 floor the z only reflects the weights (16.33 at T3), so it is not read on its own |
| Partial mapping, T4 | the four branches present in both separate fits are paired by hand (CTT 1, 2, 4, 5 = PAT 1, 2, 4, 3); the CTT branch to radial glia and the CTT cells of ventral progenitors and neurons, beyond midbrain/hindbrain, are left out (840 + 243 cells); pseudotime and weights of the two fits joined cell by cell | the condiments Methods restrict the tests to the mappable part of the trajectories when the mapping is partial (Definition 2); `merge_sds` needs the same number of lineages in both fits (5 against 4), so its row binding is done by hand (checked on T1: identical to its output) |
| Reading at T3 and T4 | progression at T3, progression and fate selection at T4 are a description, not a test of one common trajectory | at T3 the common fit is not validated by the topology test; at T4 the values come from two separate fits |
| Fate selection, T3 | `fateSelectionTest` on the branch weights of the common fit: random-forest classifier, 70/30 split, accuracy minus 0.01 compared with the share of the larger genotype | package default; it asks whether the genotype of a cell can be predicted from which branches it sits on |
| Branch groups, T3-T4 | `slingBranchID`: a cell belongs to every lineage where its weight is at least 1/L (L = 4) | a slingshot function instead of an ad hoc margin, whose result depended on the margin chosen |
| T3 figure scale | one 0-1 scale shared by the four lineages, each cell counted once, y = number of cells | rescaling each lineage on its own range gave the same cell different values on different lineages |

## Results

**Topology: one trajectory for both genotypes?** Statistic net of the 0.01 threshold, alpha = 0.01.

| Timepoint | Cells in the common fit | Lineages | KS_mean | p-value | H0 | Fit used for the comparison |
|---|---|---|---|---|---|---|
| T0 | 16,776 | 1 | 0.0056 | 0.954 | not rejected | common fit |
| T1 | 16,725 | 1 | 0.028 | 3.0e-06 | rejected | separate fits, merged |
| T2 | 16,125 | 1 | 0.132 | < 2.2e-16 | rejected | separate fits, merged |
| T3 | 25,868 | 4 | not computable | | | see below |
| T4 | 24,794 | 4 | 0.369 | < 2.2e-16 | rejected | separate fits, shared branches |
| T4, shared groups only | 23,687 | 4 | 0.253 | < 2.2e-16 | rejected | separate fits, shared branches |

At T3 the test stopped with an error while refitting the permuted trajectories. On the common fit PAT
has 0 cells in mesenchymal-like cells, 15 in midbrain/hindbrain and 8 in radial glia, three of the four
end groups. With the previous CellTypist labels, before the models were retrained, the test could be computed
at T3 and rejected (0.120, p < 2.2e-16).

**Progression: are the cells at the same point along the trajectory?**

| Timepoint | Fit | Cells CTT / PAT | KS | p-value | Critical value (alpha 0.01) | Median pseudotime CTT / PAT | Upper quartile CTT / PAT |
|---|---|---|---|---|---|---|---|
| T0 | common | 8,337 / 8,439 | 0.020 | 0.069 | 0.025 | | |
| T1 | separate, 0-1 within genotype | 8,786 / 7,939 | 0.270 | < 2.2e-16 | 0.025 | 0.244 / 0.221 | 0.652 / 0.312 |
| T2 | separate, 0-1 within genotype | 9,004 / 7,121 | 0.270 | < 2.2e-16 | 0.026 | 0.215 / 0.285 | 0.298 / 0.355 |

**Fate selection at T3.** The classifier predicts the genotype of a cell from its branch weights with an
accuracy of 0.937 (net of the 0.01 threshold), against 0.503 for always guessing the larger genotype;
p is reported as 0. Cells per branch group on the common fit:

| Group | CTT | PAT |
|---|---|---|
| before the split | 4,804 (37.4%) | 11,671 (89.7%) |
| between branches | 2,973 (23.1%) | 34 (0.3%) |
| only NSC > G2M/S NPCs > midbrain/hindbrain | 2,664 (20.7%) | 13 (0.1%) |
| only NSC > G2M/S NPCs > radial glia | 266 (2.1%) | 6 (0.0%) |
| only NSC > G2M/S NPCs > mesenchymal-like cells | 1,763 (13.7%) | 0 (0%) |
| only NSC > neuroectodermal-like cells | 392 (3.0%) | 1,282 (9.9%) |

`progressionTest` on the same fit gives KS between 0.68 and 0.96 on the four lineages, all at the
p-value floor. These values are descriptive only: the common fit is not validated at T3.

**T4.** The topology test rejects a common trajectory (0.369). CTT has five branches and PAT four, and
radial glia and ventral progenitors and neurons are found almost only in CTT. Removing these two groups,
as condiments does in its fibrosis case study, lowers the statistic to 0.253, still far above the
critical value (about 0.015; script 10): the CTT-only groups explain part of the difference, not all of it. T4 is
therefore compared on the four branches shared by the two separate fits (partial mapping, scripts 08
and 09). Cells kept: CTT 11,407 of 12,490, PAT 12,280.

| Shared branch | CTT / PAT branch | Cells on it, CTT / PAT | KS, 0-1 within genotype |
|---|---|---|---|
| NSC > midbrain/hindbrain | 1 / 1 | 8,783 / 11,298 | 0.449 |
| NSC > G2M/S NPCs | 2 / 2 | 9,858 / 11,283 | 0.326 |
| NSC > mesenchymal-like cells | 4 / 4 | 8,348 / 11,231 | 0.687 |
| NSC > neuroectodermal-like cells | 5 / 3 | 8,258 / 11,253 | 0.686 |

All p-values are at the 2.2e-16 floor. Fate selection on the same branches: accuracy 0.713,
p = 1.1e-280. Cells per branch group (`slingBranchID` rule, weight at least 1/4):

| Group | CTT | PAT |
|---|---|---|
| before the split | 7,035 (61.7%) | 10,094 (82.2%) |
| between branches | 960 (8.4%) | 814 (6.6%) |
| only NSC > midbrain/hindbrain | 1,108 (9.7%) | 482 (3.9%) |
| only NSC > G2M/S NPCs | 1,623 (14.2%) | 175 (1.4%) |
| only NSC > mesenchymal-like cells | 163 (1.4%) | 344 (2.8%) |
| only NSC > neuroectodermal-like cells | 503 (4.4%) | 371 (3.0%) |
| no branch above 1/4 | 15 (0.1%) | 0 |

Both tests compare cells of two separate fits, so these values describe the shared branches; they
are not a test on one common trajectory.

## Reading the results

- Pseudotime is the distance from a root that we chose, along a curve fitted in PC space. It is not a
  clock, and a value only has a meaning inside the fit it comes from.
- At T1-T2 the 0-1 scale is relative to each genotype's own curve: the test compares where the cells sit
  between the start and the end of their path, not how long the path is.
- T0: no evidence of differential progression (0.020 against a critical value of 0.025); the two
  cumulative curves overlap over the whole range.
- T1: the bulk of the cells sit at similar values in the two genotypes, but CTT has a second group of
  cells in the upper half of the curve that PAT almost lacks (upper quartile 0.652 against 0.312).
- T2: the main peak of PAT sits further along than that of CTT (medians 0.285 and 0.215), while a smaller
  group of CTT cells sits near 0.75. The direction of the difference therefore depends on the part of the
  curve one looks at; the KS statistic only says that the two distributions differ.
- T4: a higher pseudotime is not a later stage here. On each genotype's own 0-1 scale most PAT cells sit
  further along the curve, but on every branch 94-96% of the PAT cells and 72-87% of the CTT cells are NSC
  (10th-90th percentile of the NSC: PAT 0.40-0.85, CTT 0.15-0.71 over the four branches), while the end
  identities sit at similar values where both genotypes have them in numbers. The KS therefore reads a
  different position of the NSC on the two curves; how many cells reach a single branch is in the fate
  selection: 11.1% of the PAT cells against 29.7% of the CTT cells.
- The test unit is the cell. With about 8,000 cells per genotype a gap of 2.5 points between the
  cumulative curves is already significant, so the size of the statistic matters more than the p-value,
  and 2.2e-16 is the lowest value the function reports.
- Every comparison is made within one timepoint, and at each timepoint the CTT and PAT libraries were
  sequenced in the same run. The two runs (T0-T2 and T3-T4) only come into play when days are compared
  across runs, which this section does not do (see the Harmony analysis in [step 3](../03_trajectory)).
- At T3 the fate selection test and the branch table are the readable result; the progression values
  come from a skeleton that neither genotype travels in full.
- Curves are fitted in 50 PCs and only projected on UMAP_A, so loops and crossings on the maps (T3-T4)
  are a property of the projection.

## Output

**One trajectory per genotype (script 01)**

<img src="figures/T0_slingshot_per_genotype_UMAP_A.png" width="800">

<img src="figures/T1_slingshot_per_genotype_UMAP_A.png" width="800">

<img src="figures/T2_slingshot_per_genotype_UMAP_A.png" width="800">

<img src="figures/T3_slingshot_per_genotype_UMAP_A.png" width="800">

T3, each lineage of the separate fits on its own: CTT has three lineages, PAT one. Grey cells are the
ones the lineage does not reach.

| CTT | PAT |
|---|---|
| <img src="figures/T3_pseudotime_by_lineage_CTT.png" width="400"> | <img src="figures/T3_pseudotime_by_lineage_PAT.png" width="400"> |

<img src="figures/T4_slingshot_per_genotype_UMAP_A.png" width="800">

T4, each lineage of the separate fits on its own: CTT has five lineages, PAT four.

| CTT | PAT |
|---|---|
| <img src="figures/T4_pseudotime_by_lineage_CTT.png" width="400"> | <img src="figures/T4_pseudotime_by_lineage_PAT.png" width="400"> |

**T0, progression on the common fit (script 03)**

<img src="figures/T0_common_fit_progression.png" width="800">

**T1-T2, progression on the merged fits (script 04)**

<img src="figures/progression_T1_T2_distribution.png" width="800">

<img src="figures/progression_T1_T2_ecdf.png" width="800">

**T4, shared branches (scripts 08 and 09)**

<img src="figures/T4_mapped_ecdf.png" width="800">

<img src="figures/T4_mapped_pseudotime.png" width="800">

<img src="figures/T4_mapped_weights.png" width="800">

**T3, branch weights and branch groups on the common fit (scripts 05 and 06)**

<img src="figures/T3_common_fit_branch_weights.png" width="800">

<img src="figures/T3_common_fit_pseudotime_by_group.png" width="800">

## Run it

From the project folder, after steps 1 and 2. Script 02 refits slingshot 100 times per timepoint and
takes hours on T3-T4.

```r
Rscript 07_differential_trajectory/scripts/01_slingshot_per_genotype.R 0 1 2 3 4
Rscript 07_differential_trajectory/scripts/07_pseudotime_by_lineage.R 3 4
Rscript 07_differential_trajectory/scripts/02_common_fit_topologyTest.R 0 1 2 3 4
Rscript 07_differential_trajectory/scripts/03_progression_T0_common_fit.R
Rscript 07_differential_trajectory/scripts/04_progression_T1_T2_merged_fits.R
Rscript 07_differential_trajectory/scripts/05_fate_selection_T3.R
Rscript 07_differential_trajectory/scripts/06_T3_pseudotime_by_group.R
Rscript 07_differential_trajectory/scripts/10_topologyTest_T4_shared_groups.R
Rscript 07_differential_trajectory/scripts/08_progression_T4_mapped.R
Rscript 07_differential_trajectory/scripts/09_T4_mapped_figures.R
```

R with slingshot, condiments (1.20.0), SingleCellExperiment, ggplot2, patchwork; caret and
randomForest for `fateSelectionTest`.

## References

- Roux de Bézieux H, Van den Berge K, Street K, Dudoit S. Trajectory inference across multiple conditions
  with condiments. *Nat Commun* 15, 833 (2024). https://doi.org/10.1038/s41467-024-44823-0
- Street K, Risso D, Fletcher RB, Das D, et al. Slingshot: cell lineage and pseudotime inference for
  single-cell transcriptomics. *BMC Genomics* 19, 477 (2018). https://doi.org/10.1186/s12864-018-4772-0
- condiments, KRAS case study: https://hectorrdb.github.io/condimentsPaper/articles/KRAS.html
