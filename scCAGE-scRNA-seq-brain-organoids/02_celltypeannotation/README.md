# 2. Cell type annotation

The cells of the ten libraries are given an identity twice, with two different methods and the same
public reference, the Kanton et al. 2019 organoid timecourse cut to the stages our samples can match.
Both methods are kept: they were two steps of the work, and their results are compared.

| | Method | What it gives |
|---|---|---|
| [2a](celltypist) | CellTypist, two models trained on the reference | one label per cell, or Unassigned below the probability threshold |
| [2b](scarlet) | SCARLET, label transfer on the same references, one transfer per library, best call after 10 draws | one label per cell, or unassigned when the background explains the cell as well or the draws disagree; these are the main identities of the slingshot analyses in steps 3 and 7 |

```
02_celltypeannotation/
  celltypist/   README, scripts/ (01-08), figures/
  scarlet/      README, scripts/ (01-05), figures/, reports/ (one SCARLET report per library)
```

Previous: [1. Pre-processing](../01_preprocessing) · Next: [3. Trajectory](../03_trajectory)
