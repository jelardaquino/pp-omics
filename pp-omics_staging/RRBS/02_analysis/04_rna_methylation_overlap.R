# Overlap DMC-associated genes with differentially expressed genes.
#
# Input:    results/dmc_genes/<A>vs<B>_gene_annotation.txt (from 03), DESeq2 tables (rat RNA-seq)
# Produces: results/rna_methylation/rna_DNAmethyl_gene_overlap<A>vs<B>.txt      (all matched genes)
#           results/rna_methylation/rna_DNAmethyl_gene_overlap<A>vs<B>_sig.txt  (DESeq2 padj <= 0.05)
#           results/rna_methylation/fig3E_autosomal.txt
#   -> Fig 3E (sex chromosomes removed). The male-only contrasts have no gene with padj <= 0.05.
#
# Two details of this step determine which genes appear:
#   - gene lists are split on "," rather than ", ", so every gene after the first in a DMC's
#     list keeps a leading space and does not match DESeq2's geneName. Only the first
#     GREAT-associated gene per DMC can therefore reach Fig 3E.
#   - the expression cut-off is DESeq2 padj <= 0.05.

suppressPackageStartupMessages(library(tidyverse))
source("00_paths.R")
inp <- file.path(OUT_DIR, "dmc_genes")
out <- file.path(OUT_DIR, "rna_methylation"); dir.create(out, recursive = TRUE, showWarnings = FALSE)

DESEQ2_FILES <- c(LFvsVF = "LetFemale_vs_VehFemale4.csv",
                  LFvsVP = "LetFemale_vs_VehProEst5.csv",
                  LMvsVP = "LetMale_vs_VehProEst10.csv",
                  LMvsVF = "LetMale_vs_VehFemale9.csv",
                  LMvsLF = "LetMale_vs_LetFemale8.csv",
                  VFvsVP = "VehFemale_vs_VehProEst11.csv")

fig3e <- list()
for (cc in CONTRASTS) {
  tag <- tag_of(cc)
  md_col <- paste0(tag, "_sig.meth.diff")
  rnaseq <- read.csv(file.path(DESEQ2_DIR, DESEQ2_FILES[[tag]]))
  dm     <- read.table(file.path(inp, paste0(tag, "_gene_annotation.txt")), header = TRUE, sep = "\t")

  long <- dm %>%
    pivot_longer(c(annotated_genes, dist_to_TSS)) %>%
    mutate(value = strsplit(as.character(value), ",")) %>%
    unnest(value) %>%
    group_by(seqnames, start, end, width, strand, .data[[md_col]], name) %>%
    reframe(value = unique(value)) %>%
    as.data.frame() %>%
    mutate(geneName = value)
  long$value <- NULL

  genes <- long %>% filter(name == "annotated_genes")
  dists <- long %>% filter(name == "dist_to_TSS")
  dm_new <- cbind(genes, dists$geneName)
  colnames(dm_new)[6] <- "meth.diff"
  colnames(dm_new)[9] <- "dist_to_TSS"

  merged <- merge(dm_new, rnaseq, by = "geneName")
  write.table(merged, file.path(out, paste0("rna_DNAmethyl_gene_overlap", tag, ".txt")),
              row.names = FALSE, quote = FALSE, sep = "\t")

  sig <- merged %>% filter(padj <= 0.05)
  message(sprintf("%s: %d DMC-gene pairs with padj <= 0.05", tag, nrow(sig)))
  if (nrow(sig) > 0) {
    write.table(sig, file.path(out, paste0("rna_DNAmethyl_gene_overlap", tag, "_sig.txt")),
                row.names = FALSE, quote = FALSE, sep = "\t")
    fig3e[[tag]] <- sig %>%
      filter(!seqnames %in% c("X", "Y")) %>%
      transmute(contrast = tag, geneName, seqnames, start, meth.diff, log2FoldChange, padj)
  }
}

write.table(bind_rows(fig3e), file.path(out, "fig3E_autosomal.txt"),
            row.names = FALSE, quote = FALSE, sep = "\t")
