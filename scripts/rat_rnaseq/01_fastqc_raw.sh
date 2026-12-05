#!/bin/bash
set -euo pipefail
source $(dirname $0)/env.sh
mkdir -p $AN/fastqc_raw $AN/multiqc
fastqc -t 82 -o $AN/fastqc_raw $FQ/*.fastq.gz
multiqc -f -n multiqc_raw -o $AN/multiqc $AN/fastqc_raw
