#!/bin/bash
# =============================================================================
# SCARLET transfer, one run per library: kanton_pre1M for T0-T2, kanton_early1M
# for T3-T4 (01_scarlet_inputs.py)
# Author: Gaia Cocconcelli
# All options at their default, so 10 draws: a call is kept when at least 8 of
# the 10 draws give it, otherwise the cell is unassigned (undetermined across
# draws). --origin-col sample only names the single origin of each query after
# its library. --report writes the HTML report of each transfer.
# --ncpu 5: the SCARLET guide advises a number that divides the 10 draws; it
# does not change the result. One transfer at a time.
# Run from the project folder, in an environment with scarlet-sc (Python >= 3.11).
# Output: results/celltypist/scarlet/<sample>_transfer/ (labels.tsv, qc.tsv,
#   transfer_record.json, report/report.html, ...)
# =============================================================================
sc_path=results/celltypist/scarlet
mkdir -p ${sc_path}/logs
run_one() {
  s=$1; ref=$2
  echo "=== ${s} (${ref}) started ==="
  scarlet transfer --reference ${sc_path}/input/kanton_${ref}.h5ad --labels label_merged \
    --query ${sc_path}/input/${s}_query.h5ad --origin-col sample \
    --output ${sc_path}/${s}_transfer --ncpu 5 --report > ${sc_path}/logs/${s}.log 2>&1
  echo "=== ${s} finished (exit $?) ==="
}
for s in CTT0 PAT0 CTT1 PAT1 CTT2 PAT2; do run_one $s pre1M; done
for s in CTT3 PAT3 CTT4 PAT4; do run_one $s early1M; done
