#!/bin/bash
set -euo pipefail
source $(dirname $0)/env.sh
mkdir -p $AN/star_index
STAR --runMode genomeGenerate --runThreadN 32 --genomeDir $AN/star_index \
  --genomeFastaFiles $GENOME --sjdbGTFfile $GTF --sjdbOverhang 149 \
  --genomeSAindexNbases 14 --outFileNamePrefix $AN/star_index/
