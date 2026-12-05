# Rat MPN RRBS: DNA methylation analysis

Code for the rat reduced-representation bisulfite sequencing (RRBS) results in Aquino et al. (2026),
*Exploring Transcriptional and DNA Methylation Signatures of Sexual Behavior and Partner Preference
in Rat and Sheep Brain*: Fig. 3 and Suppl. Fig. 2.

41 medial preoptic nucleus samples, paired-end plate-RRBS (MspI), Illumina NextSeq 500.

| Code in scripts | Manuscript | Group | n |
|---|---|---|---|
| `LM` | LPM | prenatal letrozole, male-preferring males | 8 |
| `LF` | LPF | prenatal letrozole, female-preferring males | 12 |
| `VF` | VEH | prenatal vehicle males | 11 |
| `VP` | FEM | prenatal vehicle females, proestrus | 10 |

The sample-to-file mapping is in [`metadata/rrbs_samples.tsv`](metadata/rrbs_samples.tsv).

## Layout

```
01_preprocessing/            HPC (SLURM) steps, FASTQ -> Bismark coverage files
  00_config.sh               paths
  01_bismark_genome_prep.sh  bisulfite index of Ensembl mRatBN7.2
  02_trim_galore.sh          trim_galore --paired --rrbs --fastqc
  03_bismark_align.sh        bismark (Bowtie 2), paired-end, no deduplication
  04_methylation_extractor.sh bismark_methylation_extractor -p --bedGraph -> *.bismark.cov.gz
  05_split_autosomes.sh      chromosome 1-20 copies of the coverage files (input to 02_analysis/02)
  06_annotation_bed.sh       Ensembl release 109 GTF -> BED12 transcript model
02_analysis/                 R, run in order from inside this folder
  00_paths.R                 input/output paths and contrast list
  01_dmc_methylkit.R         single-CpG differential methylation (DMCs), all chromosomes
  02_dmr_tiles_methylkit.R   500 bp tile DMRs, chromosomes 1-20, sex contrasts
  03_great_annotation.R      GREAT gene assignment of DMCs
  04_rna_methylation_overlap.R  DMC genes vs DESeq2 genes
  05_fig3_counts.R           hyper/hypo counts for the figure panels
metadata/rrbs_samples.tsv
```

## Which script produces which result

| Result | Script | Output |
|---|---|---|
| Fig. 3A: counts, male-only contrasts | 01, then 05 | `results/fig3_counts.txt` |
| Fig. 3B: genes, male-only contrasts | 01, then 03 | `results/dmc_genes/{LMvsVF,LFvsVF,LMvsLF}_gene_annotation.txt` |
| Fig. 3C: autosomal counts, sex contrasts | 01, 03, then 05 | `results/fig3_counts.txt` |
| Fig. 3D: genomic distribution, sex contrasts | 02 | `results/dmr_tiles/*_gene_parts.{txt,pdf}` |
| Fig. 3E: DMC/DEG overlap, autosomes | 01, 03, then 04 | `results/rna_methylation/fig3E_autosomal.txt` |
| Suppl. Fig. 2A: counts, sex chromosomes included | 01, then 05 | `results/fig3_counts.txt` |
| Suppl. Fig. 2B: genomic distribution | 01 | `results/dmc/*_gene_parts.{txt,pdf}` |

## Methods as implemented

**Preprocessing.** Trim Galore `--paired --rrbs` (removes the 2 bp end-repair position at MspI
fragment ends), Bismark with Bowtie 2 against Ensembl mRatBN7.2, then `bismark_methylation_extractor`.
RRBS reads are not deduplicated. Coverage files are read into methylKit with `pipeline = "bismarkCoverage"`.

**DMCs (01).** All 41 samples are read together (CpGs with at least 10 reads). CpGs below 10 reads
or above the 99.9th coverage percentile are dropped in each sample, coverage is median-normalized, and
samples are united on CpGs covered in all 41 (`destrand = FALSE`). CpGs with an across-sample SD of
% methylation of 2 or less are removed. Each pairwise contrast is then tested with methylKit
logistic regression, McCullagh-Nelder overdispersion correction, a chi-square test and
Benjamini-Hochberg adjustment. A DMC has |methylation difference| > 2% and q < 0.01.

**Tile DMRs (02).** Each sex contrast is read separately from the chromosome 1-20 files (CpGs with at
least 10 reads), summarized into 500 bp tiles (step 250 bp, at least 10 covered CpGs per tile) and
tested with `calculateDiffMeth` defaults. A DMR has |methylation difference| > 10% and q < 0.05.
Adjacent tiles overlap by 250 bp, so neighbouring DMR tiles are not independent.

**Annotation.** Promoter/exon/intron/intergenic assignment uses `genomation::annotateWithGeneParts`
with precedence (promoter > exon > intron) on the Ensembl release 109 transcript model. Genes are
assigned to DMCs with rGREAT (`great()`, local mode, `TxDb.Rnorvegicus.UCSC.rn7.refGene`). Only DMCs
that GREAT associates with at least one gene are kept, and Fig. 3C counts these on chromosomes 1-20.

**Overlap with expression (04).** GREAT-assigned genes are matched by symbol to DESeq2 results from the
rat RNA-seq analysis; genes with DESeq2 padj <= 0.05 are reported. Gene lists are split on `","`, so
only the first GREAT gene of each DMC is matched (see the script header).

**Direction.** `meth.diff > 0` means hypermethylated in the first group of the contrast name
(e.g. `LMvsVP`: higher in LPM than in FEM).

## Requirements

Preprocessing: Trim Galore 0.6.2, Cutadapt, FastQC, Bismark 0.22.1, Bowtie 2, samtools.
Analysis: R with methylKit (the published tables were made with 1.24.0), genomation, GenomicRanges,
matrixStats, rGREAT, TxDb.Rnorvegicus.UCSC.rn7.refGene, tidyverse. Each R script writes `sessionInfo.txt`
next to its output. GREAT assignments depend on the rGREAT and TxDb versions.

## Running

```bash
# on the cluster, after editing 01_preprocessing/00_config.sh
sbatch 01_preprocessing/01_bismark_genome_prep.sh
sbatch 01_preprocessing/02_trim_galore.sh
sbatch 01_preprocessing/03_bismark_align.sh
sbatch 01_preprocessing/04_methylation_extractor.sh
bash   01_preprocessing/05_split_autosomes.sh <cov_dir> <cov_dir>/bismark_cov_chr1_20 metadata/rrbs_samples.tsv

# locally, after editing 02_analysis/00_paths.R
cd 02_analysis
Rscript 01_dmc_methylkit.R
Rscript 02_dmr_tiles_methylkit.R
Rscript 03_great_annotation.R
Rscript 04_rna_methylation_overlap.R
Rscript 05_fig3_counts.R
```

Raw reads and processed data: GEO GSE352628.
