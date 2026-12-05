#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=88
#SBATCH --time=3-00:00:00
#SBATCH --partition=cpu
#SBATCH --mem=200gb
#SBATCH --output=methylation_extractor_%j.log
# Per-CpG methylation calls. --bedGraph also writes the *.bismark.cov.gz coverage files
# (chr, start, end, %meth, count_methylated, count_unmethylated) that methylKit reads.
source "$(dirname "$0")/00_config.sh"
module load anaconda3
conda activate py36
module load samtools

for bam in ${BAM_DIR}/*.bam; do
  bismark_methylation_extractor -p --gzip --bedGraph --multicore 80 ${bam}
done
