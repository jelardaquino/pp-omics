#!/bin/bash
set -euo pipefail
source $(dirname $0)/env.sh
mkdir -p $AN/fastqc_trimmed
fastqc -t 82 -o $AN/fastqc_trimmed $AN/trimmed/*_paired.fastq.gz
multiqc -f -n multiqc_trimmed -o $AN/multiqc $AN/fastqc_trimmed $AN/logs/trimmomatic
