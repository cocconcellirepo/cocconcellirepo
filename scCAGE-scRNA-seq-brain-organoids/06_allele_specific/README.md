# 6. Allele-specific expression at the SOX2 mutation

The patient line carries a heterozygous nonsense mutation in *SOX2*. At the single base where the two
alleles differ, a read can be assigned to one allele or the other, so the two transcripts can be counted
separately in the same library. The question is whether the mutant transcript is cleared by
nonsense-mediated decay, which would leave much less of it than of the wild-type one, or whether it
escapes surveillance and the two alleles are represented in similar amounts. Everywhere else in the gene
the two copies have the same sequence and a read cannot be assigned.

## Pipeline

```
data/<LABEL>/possorted_genome_bam.bam
  └─ scripts/01_count_sox2_alleles.py    reads over chr3:181,712,413, collapsed into molecules by UMI
       └─ allele_counts.tsv              one row per library: molecules, wild-type, mutant, allele frequency
```

## The variant

| Field | Value |
|---|---|
| Position | chr3:181,712,413 (GRCh38) |
| Change | C>A, `c.53C>A`, `p.Ser18Ter` |
| Context | second base of codon 18, TCG to TAG |
| Status | heterozygous in PAT, absent in CTT |

The stop falls at residue 18 of 317, upstream of the HMG domain, so the mutant allele is not expected to
give a functional protein (Mercurio et al. 2022).

## Choices

| Choice | What | Why |
|---|---|---|
| Counting unit | molecules, grouped by the corrected UMI (`UB` tag), not reads | the reads at one position are PCR copies of a few molecules; amplification is uneven, so counting reads would weigh each molecule by how many times it was copied |
| Cell barcode | deduplication on `UB` alone, no constraint on `CB` and no filter on the cells called by Cell Ranger | the ratio between the two alleles does not need to know which cell a molecule came from, and the called-cell filter discards informative molecules. A UMI is unique only within a cell, so this can merge two molecules of different cells; the `resolved_ties` column measures how often it happens |
| Ties | a UMI whose reads disagree on the base with no majority counts once for each tied base | such a UMI is read as two molecules that drew the same barcode by chance. Every tie in the patient libraries is A/C, the pair expected from a wild-type and a mutant molecule, while the single tie in a control is C/G, a sequencing error |
| Quality filters | base quality >= 20, MAPQ >= 30 | the filters used in the rest of the project |
| Allele frequency | mutant / (mutant + wild-type), the `other` column excluded from the denominator | `other` is residual sequencing error surviving the quality filters, not a third allele |
| Interval | Wilson 95% score interval (Wilson 1927) | it does not fall outside [0, 1] and stays usable when the count is 0, which is the case of the controls |
| Test | exact binomial against 0.5, patient libraries only | the controls are homozygous, so a test against a 1:1 expectation has no meaning for them |

## Reading the result

- The corrected controls set the detection floor: 2 mutant molecules out of 8,820 informative molecules
  across the five control libraries, so the patient signal is more than two orders of magnitude above the
  background of the assay.
- The mutant allele frequency is 0.45 to 0.46 at T0-T2 and 0.50 to 0.52 at T3-T4. In both cases the two
  alleles are present in comparable amounts, far from the depletion that efficient nonsense-mediated decay
  of the mutant transcript would produce.
- The allelic ratio is a relative measure. It does not exclude a mechanism acting on both alleles at once,
  and it says nothing about how much *SOX2* the locus produces in total.
- With one library per genotype x timepoint, the difference between the T0-T2 and T3-T4 values is
  descriptive: these libraries differ in differentiation stage, in organoid and in sequencing depth at the
  same time, and the counts cannot separate those.
- Coverage at this position is 40 to 60 times lower than at the 5' maximum of the locus, because a 5'
  protocol piles the reads at the transcription start site. This is what sets the number of molecules
  available, from 654 to 7,381 per library.

## Output

**Percentage of molecules carrying each allele, all ten libraries**

<img src="{{artifact:art_61b766cb-24d7-418f-a7cf-9c6d9913e607}}" width="800">

| Library | Genotype | Molecules | Wild-type (C) | Mutant (A) | Allele frequency | 95% CI |
|---|---|---|---|---|---|---|
| CTT0 | SOX2 +/+ | 1,280 | 1,275 | 2 | 0.002 | 0.000-0.006 |
| PAT0 | SOX2 +/- | 1,170 | 640 | 529 | 0.453 | 0.424-0.481 |
| CTT1 | SOX2 +/+ | 904 | 901 | 0 | 0.000 | 0.000-0.004 |
| PAT1 | SOX2 +/- | 1,049 | 573 | 475 | 0.453 | 0.423-0.483 |
| CTT2 | SOX2 +/+ | 1,441 | 1,441 | 0 | 0.000 | 0.000-0.003 |
| PAT2 | SOX2 +/- | 654 | 351 | 300 | 0.461 | 0.423-0.499 |
| CTT3 | SOX2 +/+ | 2,383 | 2,383 | 0 | 0.000 | 0.000-0.002 |
| PAT3 | SOX2 +/- | 5,595 | 2,765 | 2,820 | 0.505 | 0.492-0.518 |
| CTT4 | SOX2 +/+ | 2,818 | 2,818 | 0 | 0.000 | 0.000-0.001 |
| PAT4 | SOX2 +/- | 7,381 | 3,572 | 3,804 | 0.516 | 0.504-0.527 |

Full counts, duplication factors and tie patterns are in `allele_counts.tsv`.
