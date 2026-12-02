#!/bin/bash
# =============================================================================
# SCARLET transfer, one run per timepoint: kanton_pre1M for T0-T2,
# kanton_early1M for T3-T4 (09_scarlet_inputs.py)
# Author: Gaia Cocconcelli
# CTT and PAT are separate origins (--origin-col sample): depth matching,
# refinement and the transfer check are done for each library on its own.
# One draw (--draws 1): with the default 10 draws a call must come out the same
# in 8 of them, and many cells were left without a call; here every cell keeps
# the call of its draw. The other options are the defaults; --report also
# writes the self-assessment on the reference used by 11_scarlet_labels.R.
# Run from the project folder, in an environment with scarlet-sc (Python >= 3.11).
# Output: results/celltypist/scarlet/T<t>_transfer/
# =============================================================================
sc_path=results/celltypist/scarlet
mkdir -p ${sc_path}/logs
run_one() {
  t=$1; ref=$2
  echo "=== T${t} (${ref}) started $(date '+%d/%m %H:%M') ==="
  scarlet transfer --reference ${sc_path}/input/kanton_${ref}.h5ad --labels label_merged \
    --query ${sc_path}/input/T${t}_query.h5ad --origin-col sample --draws 1 \
    --output ${sc_path}/T${t}_transfer --ncpu 2 --report > ${sc_path}/logs/T${t}.log 2>&1
  echo "=== T${t} finished $(date '+%d/%m %H:%M') ==="
}
for t in 0 1 2; do run_one $t pre1M & done
for t in 3 4; do run_one $t early1M & done
wait
