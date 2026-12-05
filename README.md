# Transcriptional and DNA methylation signatures of partner preference in rat and sheep brain

Analysis code accompanying:

> Aquino J, Amodei R, Reyes R, Gómez-Quintanar B, Johnson M, Abshire K, Bramble MS,
> Fernández-Guasti A, Vilain E, Walker D, Roselli CE. *Exploring Transcriptional and DNA
> Methylation Signatures of Sexual Behavior and Partner Preference in Rat and Sheep Brain.*
> (in preparation, 2026)

The study compares (1) the medial preoptic nucleus (MPN) of male rats exposed prenatally to the
aromatase inhibitor letrozole (LET) and grouped by adult partner preference with
(2) amygdala, BST, hypothalamus and orbitofrontal cortex of rams with naturally occurring
male- or female-oriented partner preference.

## Data

| Dataset | Samples | GEO |
|---|---|---|
| Rat MPN RNA-seq (paired-end, NovaSeq 6000) | 41 | GSE352628 |
| Rat MPN RRBS | 41 | GSE352628 |
| Ram RNA-seq (AMYG, BST, OFC) | 18 | GSE357779 |

Raw reads and count matrices are in GEO. This repository holds only the code that
generates the results; outputs are written to `$PROJ/analysis/`.

### Rat groups

| Code | Description | n |
|---|---|---|
| FEM | vehicle-treated females, tested in proestrus | 10 |
| VEH | vehicle-treated males, female preference | 11 |
| LPF | LET-treated males, female preference | 12 |
| LPM | LET-treated males, male preference (preference index ≤ 0.85) | 8 |

## Repository layout

```
envs/                     conda environments (*.yml = requested, *.lock.yml = exact build)
metadata/
  ratRRBSmetadata.txt     sample sheet: animal, sex, phenotype, treatment (41 rats)
  behavior_groups.csv     copulatory-behavior regrouping (mounting / proceptive / control / FEM)
  Behavior_table_proceptivity_total.xlsx   partner-preference ratios and behavioral notes
scripts/
  rat_rnaseq/             FASTQ -> counts -> DESeq2 for the rat MPN
    env.sh                paths (set PROJ to the data directory)
    01_fastqc_raw.sh      FastQC + MultiQC on raw reads
    02_star_index.sh      STAR index, mRatBN7.2 + RefSeq GTF, sjdbOverhang 149
    03_trim.sh            Trimmomatic PE (TruSeq3-PE:2:30:10 LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36)
    04_fastqc_trimmed.sh  QC of trimmed pairs
    05_star_align.sh      STAR alignment, sorted BAM
    06_featurecounts.sh   featureCounts -p -O -s 2
    07_deseq2.R           DESeq2 ~ condition on all 41 samples, six Wald contrasts, BH padj < 0.1, VST/PCA
    run_all.sh            runs 01-07
```

## Reproducing the rat RNA-seq analysis

1. Create the environments:
   ```bash
   conda env create -f envs/rnaseq.yml      # or envs/rnaseq.lock.yml for exact builds
   conda env create -f envs/deseq2.yml
   ```
2. Lay out a data directory and point `PROJ` at it (it defaults to the parent of this repo):
   ```
   $PROJ/rat_fastq/RNA230206CR_<animal>_S<n>_L001_R{1,2}_001.fastq.gz   # from GEO
   $PROJ/ref/GCF_015227675.2_mRatBN7.2_genomic.fna                     # NCBI mRatBN7.2
   $PROJ/ref/genomic.gtf                                               # matching RefSeq GTF
   ```
3. Run:
   ```bash
   export PROJ=/path/to/data
   conda activate rnaseq
   RSCRIPT=$(conda run -n deseq2 which Rscript) bash scripts/rat_rnaseq/run_all.sh
   ```
   Outputs are written to `$PROJ/analysis/`. Thread counts in the scripts were set for a
   128-core server; lower them in each script as needed.

To rerun only differential expression from the GEO count matrix, place per-sample featureCounts
files in `$PROJ/analysis/featurecounts/` and run `Rscript scripts/rat_rnaseq/07_deseq2.R`
(after `source scripts/rat_rnaseq/env.sh`).

## Software

FastQC 0.12.1, MultiQC 1.33, Trimmomatic 0.40, STAR 2.7.11b, Subread/featureCounts 2.1.1,
R 4.3.3, DESeq2 1.42.1. Full versions are in `envs/*.lock.yml`;
`07_deseq2.R` writes `sessionInfo.txt` alongside its outputs.

## Analyses not yet in this repository

The following analyses described in the manuscript are still to be added:

- Rat RRBS: TrimGalore `--rrbs`, Bismark/Bowtie 2, methylKit DMC/DMR calling, genomation annotation
- Ram RNA-seq: alignment to Oar_rambouillet_v1.0 (Ensembl 109) and DESeq2 (ONPRC Bioinformatics & Biostatistics Core)
- Rat copulatory-behavior DESeq2 model (mounting / proceptive / control / FEM)
- Stratified RRHO (RRHO2) within-species and cross-species comparisons, including rat–ram ortholog matching
- IPA and GSEA pathway analyses

## Contact

Corresponding author: Charles E. Roselli, Oregon Health & Science University.
