# 2b. Cell type annotation with SCARLET

As an independent check of the CellTypist labels, the same Kanton references were used with SCARLET
(scarlet-sc v0.6.3, a public beta; [github.com/matteo14c/scarlet-sc](https://github.com/matteo14c/scarlet-sc)).
SCARLET looks only at whether the marker genes of each identity are detected in a cell, and it refuses a
call when the background (the average cell of the same library) explains the cell as well as any identity.

```
results/celltypist (../celltypist/scripts/01_export_for_celltypist.R)
  └─ 01_scarlet_inputs.py      queries T0-T4 and the two references, cut and merged as for CellTypist
       └─ 02_scarlet_transfer.sh   one transfer per timepoint, CTT and PAT as separate origins
            └─ 03_scarlet_labels.R     best call + most likely identity for the refused cells, composition
                 └─ 04_scarlet_umap.R      labels on UMAP_A, CTT | PAT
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

SCARLET needs Python >= 3.11, in its own environment. The queries come from
`01_export_for_celltypist.R` of [2a](../celltypist), which is run first.

```bash
pip install "scarlet-sc[report] @ git+https://github.com/matteo14c/scarlet-sc@v0.6.3"
python 02_celltypeannotation/scarlet/scripts/01_scarlet_inputs.py
bash 02_celltypeannotation/scarlet/scripts/02_scarlet_transfer.sh
```
```r
source("02_celltypeannotation/scarlet/scripts/03_scarlet_labels.R")
source("02_celltypeannotation/scarlet/scripts/04_scarlet_umap.R")
```

R with SingleCellExperiment, ggplot2.

## References

- Kanton S, et al. Organoid single-cell genomic atlas uncovers human-specific features of brain
  development. Nature 574, 418-422 (2019). https://doi.org/10.1038/s41586-019-1654-9
- He Z, et al. An integrated transcriptomic cell atlas of human neural organoids. Nature 635, 690-698
  (2024). https://doi.org/10.1038/s41586-024-08172-8
- SCARLET (scarlet-sc), Traversa, Kaftalli, Canevotti, Rossi, Pesole, Chiara.
  https://github.com/matteo14c/scarlet-sc (public beta, v0.6.3)

Previous: [2a. CellTypist](../celltypist) · Next: [3. Trajectory](../../03_trajectory)
