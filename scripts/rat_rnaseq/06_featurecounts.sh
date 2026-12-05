#!/bin/bash
set -euo pipefail
source $(dirname $0)/env.sh
mkdir -p $AN/featurecounts
fc() {
  s=$1
  featureCounts -T 8 -p -O -s 2 -a $GTF -o $AN/featurecounts/${s}.txt \
    $AN/star/${s}_Aligned.sortedByCoord.out.bam > $AN/logs/featurecounts_${s}.log 2>&1
}
export -f fc
samples | xargs -P 12 -I{} bash -c 'fc {}'
multiqc -f -n multiqc_final -o $AN/multiqc $AN/fastqc_raw $AN/logs/trimmomatic $AN/fastqc_trimmed $AN/star $AN/featurecounts
