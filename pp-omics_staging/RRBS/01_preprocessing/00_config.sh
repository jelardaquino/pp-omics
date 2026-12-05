#!/bin/bash
# Paths used by the preprocessing scripts. Edit for your cluster.
RRBS_DIR=/groups/bramblegrp/jaquino/RRBS        # project directory on the HPC
REF_DIR=${RRBS_DIR}/ref                          # Ensembl mRatBN7.2 genome FASTA (release 109)
RAW_DIR=${RRBS_DIR}/LIB230307CR                  # raw paired-end FASTQ from the core
TRIM_DIR=/scratch/jaquino/trimmedReads           # Trim Galore output
BAM_DIR=${TRIM_DIR}/BAM_bismark                  # Bismark BAMs
SAMPLES=${RRBS_DIR}/sampleIDs.uniq.txt           # one library prefix per line, e.g. LIB230307CR_M1_2_S42_L002
