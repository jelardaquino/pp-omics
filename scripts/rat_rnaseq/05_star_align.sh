#!/bin/bash
set -euo pipefail
source $(dirname $0)/env.sh
mkdir -p $AN/star
align() {
  s=$1
  STAR --runThreadN 14 --genomeDir $AN/star_index \
    --readFilesIn $AN/trimmed/${s}_R1_paired.fastq.gz $AN/trimmed/${s}_R2_paired.fastq.gz \
    --readFilesCommand zcat --outSAMtype BAM SortedByCoordinate --quantMode GeneCounts \
    --outFileNamePrefix $AN/star/${s}_
  samtools index -@ 4 $AN/star/${s}_Aligned.sortedByCoord.out.bam
}
export -f align
samples | xargs -P 7 -I{} bash -c 'align {}'
