# 2b. Cell type annotation with SCARLET

The same Kanton references used for CellTypist, used with SCARLET (scarlet-sc v0.6.3, a public beta;
[github.com/matteo14c/scarlet-sc](https://github.com/matteo14c/scarlet-sc)). SCARLET looks only at whether
the marker genes of each identity are detected in a cell, and it refuses a call when the background (the
average cell of the same library) explains the cell as well as any identity. These are the main labels of the
slingshot analyses (steps 3 and 7); CellTypist ([2a](../celltypist)) is kept as a check of how much the results depend
on the annotation.

```
results/celltypist (../celltypist/scripts/01_export_for_celltypist.R)
  └─ 01_scarlet_inputs.py        two references (pre1M, early1M) and one query per library
       └─ 02_scarlet_transfer.sh     one transfer per library, 10 draws, HTML report
            ├─ 03_per_sample_summary.py  markers, transfer check and calls per sample and identity
            └─ 04_scarlet_labels.R       best and unique call per cell, composition
                 └─ 05_scarlet_umap.R        labels on UMAP_A, CTT | PAT, both calls
```

| Choice | What | Why |
|---|---|---|
| Reference | pre1M for T0-T2 (iPSCs to neuroepithelium, 3 identities), early1M for T3-T4 (the same stages plus 1-month organoids, 8 identities), built with the same rules as the CellTypist models | the two methods give the same identities, so the labels can be compared directly |
| One transfer per library | each of the ten libraries is a query of its own | depth matching, refinement and the transfer check are made per library anyway; with one query per library the HTML report also describes one sample only |
| Draws | the default, 10: a call is kept when at least 8 of the 10 draws give it | the stability check of the tool is kept |
| Label | the best call (`scarlet_best`) | the most likely identity, unless the background explains the cell at least as well or the draws do not agree |
| Refused cells | stay `unassigned`, with their reason (background, or undetermined across draws) | they are not a cell type: they are left out of the trajectory fits of [step 7](../../07_differential_trajectory) and drawn in grey on the maps |

## What the transfers give, per library

| Sample | Reference | Cells | Best call | Unique call | Refused, background | Refused, undetermined across draws | Stable anchors |
|---|---|---|---|---|---|---|---|
| CTT0 | pre1M | 8,741 | 5,578 (63.8%) | 4,432 (50.7%) | 2,738 (31.3%) | 425 (4.9%) | 1,643 |
| PAT0 | pre1M | 8,930 | 6,023 (67.4%) | 4,755 (53.2%) | 2,478 (27.7%) | 429 (4.8%) | 1,952 |
| CTT1 | pre1M | 9,366 | 7,221 (77.1%) | 6,071 (64.8%) | 1,716 (18.3%) | 429 (4.6%) | 4,033 |
| PAT1 | pre1M | 8,457 | 6,630 (78.4%) | 5,942 (70.3%) | 1,567 (18.5%) | 260 (3.1%) | 5,552 |
| CTT2 | pre1M | 9,326 | 6,486 (69.5%) | 4,372 (46.9%) | 1,729 (18.5%) | 1,111 (11.9%) | 3,024 |
| PAT2 | pre1M | 7,253 | 6,108 (84.2%) | 4,809 (66.3%) | 735 (10.1%) | 410 (5.7%) | 4,449 |
| CTT3 | early1M | 14,053 | 9,304 (66.2%) | 8,238 (58.6%) | 4,227 (30.1%) | 522 (3.7%) | 4,371 |
| PAT3 | early1M | 13,517 | 10,800 (79.9%) | 8,494 (62.8%) | 1,813 (13.4%) | 904 (6.7%) | 8,198 |
| CTT4 | early1M | 13,330 | 10,577 (79.3%) | 7,864 (59.0%) | 1,454 (10.9%) | 1,299 (9.7%) | 5,956 |
| PAT4 | early1M | 12,538 | 8,776 (70.0%) | 6,164 (49.2%) | 3,006 (24.0%) | 756 (6.0%) | 5,354 |

Best call and unique call are both made by SCARLET: the unique call also asks the best identity to fit
significantly better than the next one and than the background (see [The unique call](#the-unique-call)). Stable anchors are the cells called uniquely to the same identity in all 10 draws
of the first pass; SCARLET learns each identity again on them (refinement) and calls the cells a second time.

## Per sample and identity

Read from SCARLET's own output files by `03_per_sample_summary.py`, nothing recomputed.

| Column | What it is | Where it comes from |
|---|---|---|
| Stable anchors | cells of that identity used for the refinement; an identity with fewer than 3 is not refined | `transfer_record.json` |
| Markers: common / Kanton only / sample only | the 50 markers of the identity in the Kanton model against the markers learned on the sample's stable anchors | `markers.tsv` inside `reference.scarlet` and `refine_<sample>.scarlet` |
| Top common markers | the first common markers, by their score in the Kanton model | the same files |
| Transfer check | share of the Kanton markers found again when SCARLET learns the identity on the final calls of the sample; below 0.2 the transfer is flagged as doubtful | `qc.tsv` (`share_conserved`, `doubtful_transfer`) |
| Best, Unique | cells given that identity | `labels.tsv` |
| Top1 only | refused cells (best call `unassigned`) whose most likely identity is this one | `labels.tsv` (`scarlet_top1`) |
| Runner-up | for those cells, the identity ranked second most often across the draws | `labels.tsv` (`scarlet_runner_up`) |

The transfer check is a warning, not a verdict. When it was designed, 61% of the identities it flagged had in
fact been transferred poorly, against 30% of all identities, and it caught 49% of the poor transfers (SCARLET
documentation, `docs/output.md`; also in `transfer_record.json`, `qc_performance`). It changes no call.

<details><summary><b>T0</b> (pre1M reference)</summary>

| Sample | Identity | Stable anchors | Markers: common / Kanton only / sample only | Top common markers | Transfer check | Best | Unique | Top1 only | Runner-up of the top1-only cells |
|---|---|---|---|---|---|---|---|---|---|
| CTT0 (8,741 cells) | stem cells | 1,463 | 0 / 50 / 50 | - | 0.04 (doubtful) | 3,548 | 2,986 | 884 | neuroectodermal-like cells |
|  | neuroectodermal-like cells | 141 | 24 / 26 / 26 | DLX5, TFAP2A, LMO1, LHX5-AS1, CDH6, LHX5, GREB1L, TMEM88 | 0.26 | 1,231 | 831 | 1,741 | NSC |
|  | NSC | 39 | 25 / 25 / 25 | ZBTB16, SIX6, KLHDC8A, COL2A1, NCALD, ZEB1, SMOC1, CXXC4 | 0.38 | 799 | 615 | 538 | neuroectodermal-like cells |
| PAT0 (8,930 cells) | stem cells | 1,597 | 4 / 46 / 46 | INHBE, TGFB1I1, NPFFR2, CXCL6 | 0.10 (doubtful) | 3,604 | 3,004 | 1,009 | neuroectodermal-like cells |
|  | neuroectodermal-like cells | 319 | 21 / 29 / 29 | DLX5, TFAP2A, LMO1, LHX5-AS1, CDH6, LHX5, GREB1L, TMEM88 | 0.26 | 1,641 | 1,194 | 1,392 | NSC |
|  | NSC | 36 | 30 / 20 / 20 | ZBTB16, NR2F1, SIX6, KLHDC8A, COL2A1, NCALD, ZEB1, SMOC1 | 0.38 | 778 | 557 | 506 | neuroectodermal-like cells |

</details>

<details><summary><b>T1</b> (pre1M reference)</summary>

| Sample | Identity | Stable anchors | Markers: common / Kanton only / sample only | Top common markers | Transfer check | Best | Unique | Top1 only | Runner-up of the top1-only cells |
|---|---|---|---|---|---|---|---|---|---|
| CTT1 (9,366 cells) | stem cells | 2,989 | 3 / 47 / 47 | GDF3, ZDHHC22, NPFFR2 | 0.08 (doubtful) | 4,937 | 4,083 | 1,156 | NSC |
|  | neuroectodermal-like cells | 4 | 3 / 47 / 47 | LMO1, OTX1, LIX1 | 0.12 (doubtful) | 6 | 4 | 42 | NSC |
|  | NSC | 1,040 | 27 / 23 / 23 | ZBTB16, NR2F1, HES5, SIX6, LINC01551, KLHDC8A, FOXG1, COL2A1 | 0.48 | 2,278 | 1,984 | 947 | neuroectodermal-like cells |
| PAT1 (8,457 cells) | stem cells | 5,526 | 0 / 50 / 50 | - | 0.02 (doubtful) | 6,120 | 5,526 | 1,666 | neuroectodermal-like cells |
|  | neuroectodermal-like cells | 11 | 15 / 35 / 35 | LMO1, LHX5-AS1, CDH6, LHX5, GREB1L, AHNAK, RHOU, NR2F2 | 0.30 | 141 | 92 | 108 | stem cells |
|  | NSC | 15 | 24 / 26 / 26 | ZBTB16, SIX6, FOXG1, COL2A1, NCALD, ZEB1, SMOC1, FGF8 | 0.36 | 369 | 324 | 53 | neuroectodermal-like cells |

</details>

<details><summary><b>T2</b> (pre1M reference)</summary>

| Sample | Identity | Stable anchors | Markers: common / Kanton only / sample only | Top common markers | Transfer check | Best | Unique | Top1 only | Runner-up of the top1-only cells |
|---|---|---|---|---|---|---|---|---|---|
| CTT2 (9,326 cells) | stem cells | 906 | 15 / 35 / 35 | FOXD3, CXCL3, TM4SF18, NKX1-2, ADAMTS8, CXCL5, MEGF10, PDZD4 | 0.22 | 2,197 | 1,499 | 852 | neuroectodermal-like cells |
|  | neuroectodermal-like cells | 1,874 | 8 / 42 / 42 | GATA3, DLX3, DLX6, MSX2, LGI1, GRHL3, TRIM38, DYNC1I1 | 0.18 (doubtful) | 3,283 | 1,969 | 1,802 | stem cells |
|  | NSC | 244 | 29 / 21 / 21 | ZBTB16, NR2F1, HES5, SIX6, LINC01551, KLHDC8A, FOXG1, COL2A1 | 0.52 | 1,006 | 904 | 186 | neuroectodermal-like cells |
| PAT2 (7,253 cells) | stem cells | 386 | 8 / 42 / 42 | FOXD3, MEGF10, BRINP1, CHGA, CUZD1, TGFB1I1, SLC43A1, GLB1L3 | 0.14 (doubtful) | 1,058 | 637 | 287 | neuroectodermal-like cells |
|  | neuroectodermal-like cells | 4,029 | 0 / 50 / 50 | - | 0.04 (doubtful) | 4,892 | 4,029 | 844 | stem cells |
|  | NSC | 34 | 27 / 23 / 23 | ZBTB16, NR2F1, HES5, SIX6, KLHDC8A, FOXG1, COL2A1, NCALD | 0.54 | 158 | 143 | 14 | neuroectodermal-like cells |

</details>

<details><summary><b>T3</b> (early1M reference)</summary>

| Sample | Identity | Stable anchors | Markers: common / Kanton only / sample only | Top common markers | Transfer check | Best | Unique | Top1 only | Runner-up of the top1-only cells |
|---|---|---|---|---|---|---|---|---|---|
| CTT3 (14,053 cells) | stem cells | 0 | not refined | - | - | 2 | 0 | 2 | midbrain/hindbrain |
|  | neuroectodermal-like cells | 6 | 8 / 42 / 42 | HAPLN1, DLX5, GATA3, CLDN4, ERP27, TRIM38, ARHGAP29, TACSTD2 | 0.04 (doubtful) | 49 | 43 | 12 | NSC |
|  | NSC | 282 | 4 / 46 / 46 | LRP2, COLEC12, CLDN1, RSPO2 | 0.08 (doubtful) | 2,292 | 2,120 | 1,588 | G2M/S NPCs |
|  | radial glia | 207 | 15 / 35 / 35 | AMBN, LINC01551, FOXG1, NR2E1, MASP1, LINC00461, IFI44L, EMX2OS | 0.12 (doubtful) | 1,545 | 1,155 | 420 | G2M/S NPCs |
|  | midbrain/hindbrain | 1,760 | 3 / 47 / 47 | SMIM18, ST18, NHLH2 | 0.16 (doubtful) | 2,267 | 2,124 | 910 | mesenchymal-like cells |
|  | G2M/S NPCs | 491 | 7 / 43 / 43 | FAM181A, NR2E1, NTRK2, CDKN2C, AMBN, ARX, RSPO1 | 0.10 (doubtful) | 1,061 | 814 | 1,287 | NSC |
|  | mesenchymal-like cells | 1,620 | 17 / 33 / 33 | RXRG, INSC, APOD, PLAT, POSTN, CDH19, PRSS56, AFAP1L2 | 0.42 | 2,082 | 1,976 | 525 | midbrain/hindbrain |
|  | ventral progenitors and neurons | 5 | 10 / 40 / 40 | DLX1, DLX6-AS1, GAD2, SLC32A1, DLX2, DLX5, DLX6, SP9 | 0.22 | 6 | 6 | 5 | midbrain/hindbrain |
| PAT3 (13,517 cells) | stem cells | 3 | 0 / 50 / 50 | - | 0.00 (doubtful) | 5 | 4 | 0 | - |
|  | neuroectodermal-like cells | 66 | 5 / 45 / 45 | LHX5, CYP26A1, GRHL3, SMIM24, MSX2 | 0.04 (doubtful) | 842 | 358 | 483 | NSC |
|  | NSC | 8,123 | 1 / 49 / 49 | RSPO2 | 0.00 (doubtful) | 9,940 | 8,123 | 2,220 | neuroectodermal-like cells |
|  | radial glia | 0 | not refined | - | - | 1 | 0 | 9 | NSC |
|  | midbrain/hindbrain | 6 | 20 / 30 / 30 | CELF3, NHLH1, TTC9B, ELAVL4, ELAVL3, NEUROD1, INSM1, RUNDC3A | 0.40 | 9 | 9 | 1 | neuroectodermal-like cells |
|  | G2M/S NPCs | 0 | not refined | - | 0.06 (doubtful) | 3 | 0 | 4 | NSC |

</details>

<details><summary><b>T4</b> (early1M reference)</summary>

| Sample | Identity | Stable anchors | Markers: common / Kanton only / sample only | Top common markers | Transfer check | Best | Unique | Top1 only | Runner-up of the top1-only cells |
|---|---|---|---|---|---|---|---|---|---|
| CTT4 (13,330 cells) | neuroectodermal-like cells | 2 | not refined | - | 0.00 (doubtful) | 5 | 2 | 4 | NSC |
|  | NSC | 1,219 | 8 / 42 / 42 | SIX6, VSX2, DIO3, CCL2, COLEC12, CLDN1, RAX, IGFBP5 | 0.14 (doubtful) | 2,550 | 1,828 | 773 | G2M/S NPCs |
|  | radial glia | 977 | 5 / 45 / 45 | AMBN, TKTL1, GSX2, MASP1, IFI44L | 0.02 (doubtful) | 3,283 | 1,990 | 894 | G2M/S NPCs |
|  | midbrain/hindbrain | 787 | 18 / 32 / 32 | NHLH1, NEUROD1, SLC17A6, EBF1, INSM1, TBR1, RUNDC3A, EBF2 | 0.42 | 813 | 805 | 70 | G2M/S NPCs |
|  | G2M/S NPCs | 2,521 | 4 / 46 / 46 | CDKN2C, PBK, MXD3, GDF10 | 0.02 (doubtful) | 3,401 | 2,720 | 990 | NSC |
|  | mesenchymal-like cells | 54 | 26 / 24 / 24 | RXRG, SOX10, INSC, S100B, PLAT, POSTN, MPZ, CDH19 | 0.52 | 56 | 56 | 1 | NSC |
|  | ventral progenitors and neurons | 398 | 26 / 24 / 24 | DLX1, DLX6-AS1, GAD2, SLC32A1, DLX2, DLX5, DLX6, CELF3 | 0.52 | 469 | 463 | 21 | midbrain/hindbrain |
| PAT4 (12,538 cells) | stem cells | 4 | 0 / 50 / 50 | - | 0.00 (doubtful) | 18 | 8 | 23 | neuroectodermal-like cells |
|  | neuroectodermal-like cells | 7 | 4 / 46 / 46 | BIK, AHNAK, SMIM24, MSX2 | 0.04 (doubtful) | 109 | 63 | 29 | stem cells |
|  | NSC | 4,941 | 0 / 50 / 50 | - | 0.04 (doubtful) | 6,954 | 4,941 | 2,702 | radial glia |
|  | radial glia | 25 | 13 / 37 / 37 | AMBN, FAM107A, GSX2, NR2E1, VCAM1, WNT7A, LINC00461, DLX2 | 0.24 | 577 | 193 | 778 | NSC |
|  | midbrain/hindbrain | 282 | 18 / 32 / 32 | CELF3, NHLH1, TTC9B, ELAVL4, NEUROD1, SLC17A6, INSM1, TBR1 | 0.38 | 342 | 335 | 25 | radial glia |
|  | G2M/S NPCs | 48 | 16 / 34 / 34 | NR2E1, RFX4, NTRK2, VCAM1, CDKN2C, LINC00461, POU3F2, PBK | 0.16 (doubtful) | 696 | 548 | 198 | NSC |
|  | mesenchymal-like cells | 32 | 24 / 26 / 26 | RXRG, SOX10, INSC, S100B, PLAT, POSTN, MPZ, PHACTR3 | 0.50 | 50 | 49 | 7 | NSC |
|  | ventral progenitors and neurons | 15 | 23 / 27 / 27 | DLX1, DLX6-AS1, GAD2, SLC32A1, DLX2, DLX5, DLX6, CELF3 | 0.40 | 30 | 27 | 0 | - |

</details>

## Composition and maps

At T0-T2 the three identities of the reference are found in both genotypes. At T3-T4 PAT is mostly NSC,
while CTT has more identities (radial glia, midbrain/hindbrain, G2M/S NPCs and, at T3, mesenchymal-like
cells). Grey: unassigned.

<img src="figures/Composition_10samples_SCARLET_best.png" width="700">

| T0 | T1 | T2 |
|---|---|---|
| <img src="figures/T0_UMAP_A_SCARLET_best.png" width="260"> | <img src="figures/T1_UMAP_A_SCARLET_best.png" width="260"> | <img src="figures/T2_UMAP_A_SCARLET_best.png" width="260"> |

| T3 | T4 |
|---|---|
| <img src="figures/T3_UMAP_A_SCARLET_best.png" width="260"> | <img src="figures/T4_UMAP_A_SCARLET_best.png" width="260"> |

## The unique call

The unique call is the strictest output of SCARLET: the best call is kept only when the likelihood-ratio
test separates it from the next identity and from the background (BH-adjusted, alpha 0.01), with the same
10-draw consensus as the best call. It is shown next to the best call, at the level of the annotation only
(the trajectories of steps 3 and 7 use the best call), to see how many cells cannot be given one identity
without doubt. Reasons of the refused cells (`scarlet_unique_reason`):

| Sample | Cells | Unique call | Refused, background | Refused, ambiguity | Refused, undetermined across draws |
|---|---|---|---|---|---|
| CTT0 | 8,741 | 4,432 (50.7%) | 2,976 | 837 | 496 |
| PAT0 | 8,930 | 4,755 (53.2%) | 2,716 | 904 | 555 |
| CTT1 | 9,366 | 6,071 (64.8%) | 1,973 | 737 | 585 |
| PAT1 | 8,457 | 5,942 (70.3%) | 1,756 | 715 | 44 |
| CTT2 | 9,326 | 4,372 (46.9%) | 2,349 | 2,207 | 398 |
| PAT2 | 7,253 | 4,809 (66.3%) | 976 | 1,380 | 88 |
| CTT3 | 14,053 | 8,238 (58.6%) | 4,446 | 733 | 636 |
| PAT3 | 13,517 | 8,494 (62.8%) | 2,346 | 2,545 | 132 |
| CTT4 | 13,330 | 7,864 (59.0%) | 1,926 | 2,531 | 1,009 |
| PAT4 | 12,538 | 6,164 (49.2%) | 3,397 | 2,792 | 185 |

Ambiguity: the best identity does not fit significantly better than the next one. With the unique call
30-53% of the cells of each library stay unassigned, against 16-36% with the best call. Every unique call is
also the best call of that cell, so the unique labels are a subset of the best ones. What is lost is not
spread evenly: midbrain/hindbrain, mesenchymal-like cells and ventral progenitors and neurons keep almost
all their cells (for example CTT4: 805 of 813, 56 of 56, 463 of 469), while the intermediate identities
lose the most, neuroectodermal-like cells (CTT2 1,969 of 3,283; PAT3 358 of 842) and radial glia (CTT4
1,990 of 3,283; PAT4 193 of 577).

<img src="figures/Composition_10samples_SCARLET_unique.png" width="700">

| T0 | T1 | T2 |
|---|---|---|
| <img src="figures/T0_UMAP_A_SCARLET_unique.png" width="260"> | <img src="figures/T1_UMAP_A_SCARLET_unique.png" width="260"> | <img src="figures/T2_UMAP_A_SCARLET_unique.png" width="260"> |

| T3 | T4 |
|---|---|
| <img src="figures/T3_UMAP_A_SCARLET_unique.png" width="260"> | <img src="figures/T4_UMAP_A_SCARLET_unique.png" width="260"> |

## Reports

`reports/` holds the HTML report SCARLET writes for each transfer (`--report`), zipped, one per library
(`CTT0_report.zip` ... `PAT4_report.zip`). Unzip and open the `.html` in a browser: it is self-contained.

## Earlier attempts, not in the scripts

- One transfer per timepoint (CTT and PAT as two origins of the same query) with a single draw, the refused
  cells given their most likely identity (`scarlet_top1`): every cell had a label, but without the stability
  check across draws, and the forced call was right for only half of the refused reference cells at T3-T4
  (SCARLET's own cross-validation on the reference).
- The whole Kanton timecourse as reference: most refused cells were ambiguous between subclusters of the same
  identity (e.g. stem cells 1/2/3).
- The HNOCA atlas (He et al. 2024) as reference, which called almost every T0-T2 cell neuroepithelium.

## Run it

SCARLET needs Python >= 3.11, in its own environment. The inputs come from `01_export_for_celltypist.R` of
[2a](../celltypist), which is run first.

```bash
pip install "scarlet-sc[report] @ git+https://github.com/matteo14c/scarlet-sc@v0.6.3"
python 02_celltypeannotation/scarlet/scripts/01_scarlet_inputs.py
bash 02_celltypeannotation/scarlet/scripts/02_scarlet_transfer.sh
python 02_celltypeannotation/scarlet/scripts/03_per_sample_summary.py
```
```
Rscript 02_celltypeannotation/scarlet/scripts/04_scarlet_labels.R best unique
Rscript 02_celltypeannotation/scarlet/scripts/05_scarlet_umap.R best unique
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
