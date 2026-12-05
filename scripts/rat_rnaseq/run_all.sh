#!/bin/bash
# Rat MPN RNA-seq pipeline, steps 01-07. Logs go to $AN/logs.
# Usage: conda activate rnaseq; bash scripts/rat_rnaseq/run_all.sh
#        (step 07 runs with the Rscript of the deseq2 env; set RSCRIPT if not on PATH)
set -euo pipefail
D=$(cd "$(dirname "$0")" && pwd)
source "$D/env.sh"
L=$AN/logs; mkdir -p "$L"
RSCRIPT=${RSCRIPT:-Rscript}

bash "$D/02_star_index.sh"   > "$L/02_star_index.log" 2>&1 &  p2=$!
bash "$D/01_fastqc_raw.sh"   > "$L/01_fastqc_raw.log" 2>&1 &  p1=$!
bash "$D/03_trim.sh"         > "$L/03_trim.log" 2>&1
bash "$D/04_fastqc_trimmed.sh" > "$L/04_fastqc_trimmed.log" 2>&1 & p4=$!
wait $p2
bash "$D/05_star_align.sh"   > "$L/05_star_align.log" 2>&1
bash "$D/06_featurecounts.sh" > "$L/06_featurecounts.log" 2>&1
wait $p1 $p4
"$RSCRIPT" "$D/07_deseq2.R"  > "$L/07_deseq2.log" 2>&1
echo "ALL DONE"
