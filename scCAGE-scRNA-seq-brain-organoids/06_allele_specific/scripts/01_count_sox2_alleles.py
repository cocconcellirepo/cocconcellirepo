#!/usr/bin/env python3
"""Allele counting at the SOX2 variant c.53C>A (p.Ser18Ter), chr3:181,712,413 (GRCh38).

Molecules are defined by the corrected UMI (UB tag) alone: no cell-barcode
constraint and no filtering to Cell Ranger called cells. The primary question
is the mutant-to-wild-type ratio in the patient line, which does not require
knowing which cell a molecule came from, and restricting to called cells
discards informative molecules.

A UMI whose reads disagree on the base with no majority is treated as a
collision between distinct molecules that happened to draw the same UMI, and
is counted once for each tied base. Such ties occur almost exclusively in the
patient samples, which is what a collision between a wild-type and a mutant
molecule would look like; the controls carry a single allele, so their reads
cannot contradict each other.

Quality filters follow the rest of the project: base quality >= 20, MAPQ >= 30.

Run from the project folder:
    python3 06_allele_specific/scripts/01_count_sox2_alleles.py
"""
import os
import math
from collections import Counter, defaultdict
import pysam

CHROM, POS = "chr3", 181712413          # 1-based
REF, ALT = "C", "A"
MIN_BQ, MIN_MAPQ = 20, 30
MAX_DEPTH = 500000

DATA = "data"            # data/<LABEL>/possorted_genome_bam.bam, as in the other steps
OUT_TSV = "allele_counts.tsv"

# One library per genotype x timepoint; labels as in samples.csv
SAMPLES = ["CTT0", "PAT0", "CTT1", "PAT1", "CTT2", "PAT2",
           "CTT3", "PAT3", "CTT4", "PAT4"]


def wilson_interval(successes, trials, z=1.959963984540054):
    """95% Wilson score interval for a binomial proportion (Wilson 1927)."""
    if trials == 0:
        return float("nan"), float("nan")
    p = successes / trials
    denom = 1 + z * z / trials
    centre = (p + z * z / (2 * trials)) / denom
    halfwidth = z * math.sqrt(p * (1 - p) / trials + z * z / (4 * trials * trials)) / denom
    return max(0.0, centre - halfwidth), min(1.0, centre + halfwidth)


def count_alleles(label):
    bam = pysam.AlignmentFile(os.path.join(DATA, label, "possorted_genome_bam.bam"), "rb")

    reads = Counter()                  # base counts over reads carrying a UMI
    molecules = defaultdict(Counter)   # UMI -> base counts of its reads
    reads_no_umi = 0

    for column in bam.pileup(CHROM, POS - 1, POS, truncate=True,
                             min_base_quality=MIN_BQ, min_mapping_quality=MIN_MAPQ,
                             max_depth=MAX_DEPTH):
        if column.reference_pos != POS - 1:
            continue
        for read in column.pileups:
            if read.is_del or read.is_refskip:
                continue
            alignment = read.alignment
            if not alignment.has_tag("UB"):
                reads_no_umi += 1
                continue
            base = alignment.query_sequence[read.query_position].upper()
            reads[base] += 1
            molecules[alignment.get_tag("UB")][base] += 1
    bam.close()

    # One base per molecule: the majority base among its reads. A tie is read as
    # a UMI collision and contributes one molecule per tied base.
    molecule_bases = Counter()
    tie_patterns = Counter()
    for bases in molecules.values():
        ranked = bases.most_common()
        if len(ranked) > 1 and ranked[0][1] == ranked[1][1]:
            top_count = ranked[0][1]
            tied = sorted(base for base, n in ranked if n == top_count)
            for base in tied:
                molecule_bases[base] += 1
            tie_patterns["/".join(tied)] += 1
        else:
            molecule_bases[ranked[0][0]] += 1

    n_ref = molecule_bases[REF]
    n_alt = molecule_bases[ALT]
    n_molecules = sum(molecule_bases.values())
    n_other = n_molecules - n_ref - n_alt
    n_reads = sum(reads.values())
    n_ties = sum(tie_patterns.values())

    af = n_alt / (n_ref + n_alt) if (n_ref + n_alt) else float("nan")
    ci_low, ci_high = wilson_interval(n_alt, n_ref + n_alt)
    pcr_duplication = n_reads / n_molecules if n_molecules else float("nan")

    print("")
    print("=" * 62)
    print("%s  %s:%d %s>%s" % (label, CHROM, POS, REF, ALT))
    print("=" * 62)
    print("  reads with a UMI      %d   %s" % (n_reads, dict(reads)))
    print("  reads without a UMI   %d" % reads_no_umi)
    print("  molecules             REF=%d  ALT=%d  other=%d  total=%d"
          % (n_ref, n_alt, n_other, n_molecules))
    print("  allele frequency      %.4f   95%% CI %.4f-%.4f" % (af, ci_low, ci_high))
    print("  PCR duplication       %.2fx" % pcr_duplication)
    print("  resolved ties         %d   %s" % (n_ties, dict(tie_patterns) if n_ties else "-"))

    return {
        "label": label,
        "genotype": "SOX2 +/-" if label.startswith("PAT") else "SOX2 +/+",
        "molecules": n_molecules,
        "ref": n_ref,
        "alt": n_alt,
        "other": n_other,
        "af": "%.6f" % af,
        "ci_low": "%.6f" % ci_low,
        "ci_high": "%.6f" % ci_high,
        "pcr_dup": "%.3f" % pcr_duplication,
        "resolved_ties": n_ties,
        "tie_pattern": ";".join("%s:%d" % kv for kv in sorted(tie_patterns.items())) or "none",
        "reads_with_umi": n_reads,
        "reads_no_umi": reads_no_umi,
    }


columns = ["label", "genotype", "molecules", "ref", "alt", "other",
           "af", "ci_low", "ci_high", "pcr_dup", "resolved_ties", "tie_pattern",
           "reads_with_umi", "reads_no_umi"]

with open(OUT_TSV, "w") as out:
    out.write("\t".join(columns) + "\n")
    for label in SAMPLES:
        row = count_alleles(label)
        out.write("\t".join(str(row[c]) for c in columns) + "\n")
        out.flush()

print("")
print("-> written %s" % OUT_TSV)
