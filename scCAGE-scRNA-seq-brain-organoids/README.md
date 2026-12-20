# scCAGE / scRNA-seq of human brain organoids

Single-cell 5′-end RNA-seq (scCAGE-seq, 10x Genomics 5′) of human brain organoids. Two genotypes, a
patient-derived line (PAT) and its isogenic corrected control (CTT), at five timepoints: T0 (day 0, iPSCs),
T1 (day 5), T2 (day 8), T3 (day 13) and T4 (day 20). Ten libraries, one per genotype × timepoint.

Each step is a folder with its own README: what it does, why each choice was made, and the outputs.

*This is work in progress for my master's thesis: the analyses are still being studied, many of them are
exploratory. The slingshot analyses use the SCARLET identities of step 2b, with CellTypist as a check.*

| Step | What it does | Main tools |
|---|---|---|
| [1. Pre-processing](01_preprocessing) | QC, doublet removal, normalization, cell cycle scores; one shared map per timepoint, without batch correction | scater, scran, scDblFinder, batchelor |
| [2. Cell type annotation](02_celltypeannotation) | 2a: two CellTypist models trained on the Kanton et al. 2019 organoid timecourse (T0-T2 and T3-T4); labels, composition, marker check, marker background of the neuroectodermal-like cells. 2b: the same references used with SCARLET, one transfer per library, best call after 10 draws: the main identities of the slingshot analyses in steps 3 and 7 | CellTypist, SCARLET, scanpy, scran, ggplot2 |
| [3. Trajectory](03_trajectory) | pseudotime across the five timepoints, one map per genotype, with a numbered path computed from the principal graph; one slingshot fit per genotype inside each timepoint (T0-T4), on SCARLET and CellTypist identities; Harmony on the sequencing run as a sensitivity analysis | monocle3, slingshot, igraph, ggrepel, harmony |
| [4. Regulatory elements](04_tCRE_SCAFE) | transcribed cis-regulatory elements from the 5′ signal, a common set for all samples, and maps built on regulatory elements only | SCAFE, scran, batchelor |
| [5. RNA velocity](05_rna_velocity) | spliced / unspliced counts, one dynamical model per sample, arrows on UMAP_A and t-SNE, velocity pseudotime and latent time | velocyto, scVelo, velociraptor |
| [6. Allele-specific expression](06_allele_specific) | wild-type and mutant *SOX2* transcripts counted separately at the mutated base, molecules deduplicated by UMI | pysam |
| [7. Differential trajectory](07_differential_trajectory) | CTT versus PAT within each timepoint: one slingshot fit for both genotypes, then where the cells of each genotype sit along it (weighted cumulative distributions, KS statistic, cells per branch), on SCARLET identities and, as a check, CellTypist; topology test of condiments on CellTypist | slingshot, condiments |

## Reading the results

There is one library per genotype × timepoint, so genotype and timepoint cannot be separated from
library effects: differences between samples are read as descriptive, not tested.

## Layout

```
config.R        paths and sample table, used by all the R scripts
samples.csv     labels and expected doublet rate of each library
requirements.txt  Python packages for steps 2 and 5
01_preprocessing/  02_celltypeannotation/  03_trajectory/  04_tCRE_SCAFE/  05_rna_velocity/
06_allele_specific/  07_differential_trajectory/     README, scripts/, figures/
```

Raw data and large objects are not included. All the scripts are run from this folder.
