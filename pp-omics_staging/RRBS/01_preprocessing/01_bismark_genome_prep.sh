#!/bin/bash
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=20GB
#SBATCH --time=3-00:00:00
#SBATCH --partition=cpu
# Bisulfite-convert and index the rat genome (Ensembl mRatBN7.2) for Bismark / Bowtie 2.
source "$(dirname "$0")/00_config.sh"
module load anaconda3
conda activate py36
module load bowtie2

bismark_genome_preparation --bowtie2 ${REF_DIR}
