#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=41
#SBATCH --time=3-00:00:00
# Paired-end adapter/quality trimming in RRBS mode (--rrbs removes 2 bp from the 3' end
# of MspI-digested fragments so the end-repair cytosine is not used for calls). FastQC runs on the trimmed reads.
source "$(dirname "$0")/00_config.sh"
module load anaconda3
conda activate py36

cat ${SAMPLES} | xargs -n 1 -P 41 -I {} \
  trim_galore --paired --rrbs --fastqc -o ${TRIM_DIR} \
    ${RAW_DIR}/{}_R1_001.fastq.gz ${RAW_DIR}/{}_R2_001.fastq.gz
