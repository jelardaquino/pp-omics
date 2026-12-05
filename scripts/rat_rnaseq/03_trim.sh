#!/bin/bash
# Trimmomatic PE; only paired outputs are used downstream
set -euo pipefail
source $(dirname $0)/env.sh
mkdir -p $AN/trimmed $AN/logs/trimmomatic
trim() {
  s=$1
  trimmomatic PE -threads 3 -phred33 $FQ/${s}_R1_001.fastq.gz $FQ/${s}_R2_001.fastq.gz \
    $AN/trimmed/${s}_R1_paired.fastq.gz $AN/trimmed/${s}_R1_unpaired.fastq.gz \
    $AN/trimmed/${s}_R2_paired.fastq.gz $AN/trimmed/${s}_R2_unpaired.fastq.gz \
    ILLUMINACLIP:$ADAPTERS:2:30:10 LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36 \
    > $AN/logs/trimmomatic/$s.log 2>&1
}
export -f trim
samples | xargs -P 41 -I{} bash -c 'trim {}'
