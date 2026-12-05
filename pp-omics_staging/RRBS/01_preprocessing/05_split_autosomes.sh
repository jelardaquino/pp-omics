#!/bin/bash
# Make the chromosome 1-20 coverage files used by 02_analysis/02_dmr_tiles_methylkit.R.
# The original command was not saved. This reconstruction was checked byte-for-byte
# (md5 of decompressed content) against the files used in the paper.
# Usage: 05_split_autosomes.sh <cov_dir> <out_dir> <rrbs_samples.tsv>
set -euo pipefail
COV_DIR=$1; OUT_DIR=$2; SHEET=$3
mkdir -p "${OUT_DIR}"
# columns 7 and 8 of the sample sheet: cov_file, chr1_20_file
tail -n +2 "${SHEET}" | cut -f7,8 | while IFS=$'\t' read -r cov out; do
  gzip -dc "${COV_DIR}/${cov}" | awk -F'\t' '$1 ~ /^([1-9]|1[0-9]|20)$/' | gzip > "${OUT_DIR}/${out}"
done
