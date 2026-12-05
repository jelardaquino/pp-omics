# Shared paths for the rat RNA-seq pipeline.
# PROJ is the data directory holding rat_fastq/, ref/ and analysis/ (outputs).
# It defaults to the directory that contains this repository; override with
#   export PROJ=/path/to/data
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
export REPO
export PROJ=${PROJ:-$(dirname "$REPO")}
export AN=$PROJ/analysis
export FQ=$PROJ/rat_fastq
export REF=$PROJ/ref
export GENOME=$REF/GCF_015227675.2_mRatBN7.2_genomic.fna
export GTF=$REF/genomic.gtf
# Tools come from the conda env in envs/rnaseq.yml. Activate it first, or set
# RNASEQ_ENV to its prefix and it is put on PATH here.
if [ -n "${RNASEQ_ENV:-}" ]; then export PATH=$RNASEQ_ENV/bin:$PATH; fi
_envprefix=${RNASEQ_ENV:-${CONDA_PREFIX:-}}
export ADAPTERS=${ADAPTERS:-$_envprefix/share/trimmomatic/adapters/TruSeq3-PE.fa}
# sample IDs: RNA230206CR_<animal>_S<n>_L001
samples() { ls $FQ/*_R1_001.fastq.gz | xargs -n1 basename | sed 's/_R1_001.fastq.gz//'; }
