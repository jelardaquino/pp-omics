#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=88
#SBATCH --time=3-00:00:00
#SBATCH --partition=himem
#SBATCH --mem=0
#SBATCH --output=bismark_align_%j.log
# Paired-end Bismark alignment with Bowtie 2 (default). RRBS reads are NOT deduplicated.
source "$(dirname "$0")/00_config.sh"
module load anaconda3
conda activate py36
module load bowtie2
module load samtools

while read -r line; do
  bismark --multicore 80 --genome ${REF_DIR}/ \
    -1 ${TRIM_DIR}/${line}_R1_001_val_1.fq.gz \
    -2 ${TRIM_DIR}/${line}_R2_001_val_2.fq.gz
done < ${SAMPLES}
