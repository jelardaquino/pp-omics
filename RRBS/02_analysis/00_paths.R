# Paths shared by the RRBS analysis scripts. Edit these, then run the scripts from 02_analysis/.
#
#   COV_DIR       Bismark *.bismark.cov.gz files, all chromosomes (01_preprocessing/04)
#   COV_CHR1_20   the same files restricted to chromosomes 1-20 (01_preprocessing/05)
#   GENE_BED      Ensembl mRatBN7.2 release 109 BED12 transcript model (01_preprocessing/06)
#   DESEQ2_DIR    DESeq2 result tables from the rat RNA-seq analysis (geneName, padj, ...)
#   OUT_DIR       where results are written

COV_DIR     <- "~/Documents/bramblelab/DNAmethyl_data/bismark_cov"
COV_CHR1_20 <- "~/Documents/bramblelab/DNAmethyl_data/bismark_cov/bismark_cov_chr1_20"
GENE_BED    <- "~/Documents/bramblelab/DNAmethyl_data/Rattus_norvegicus.mRatBN7.2.109v2.sorted.bed"
DESEQ2_DIR  <- "~/Documents/bramblelab/DNAmethyl_data/DESEq2_results"
OUT_DIR     <- "../results"

SAMPLE_SHEET <- "../metadata/rrbs_samples.tsv"
N_CORES      <- 4   # parallelism only; does not change results

# Contrasts, written A vs B. Manuscript names: LM = LPM, LF = LPF, VF = VEH, VP = FEM.
CONTRASTS <- list(c("LM", "VP"), c("LF", "VP"), c("VF", "VP"),   # sex contrasts (vs proestrus females)
                  c("LM", "VF"), c("LF", "VF"), c("LM", "LF"))   # male-only contrasts
SEX_CONTRASTS <- CONTRASTS[1:3]
tag_of <- function(cc) paste0(cc[1], "vs", cc[2])
