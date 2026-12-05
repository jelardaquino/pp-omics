# Assign each DMC to nearby genes with GREAT (rGREAT, local mode, rn7 RefSeq TxDb).
#
# Input:    results/dmc/<A>vs<B>_diff_methyl.txt (from 01)
# Produces: results/dmc_genes/<A>vs<B>_gene_annotation.txt
#   -> Fig 3B (gene labels for the male-only contrasts), input to 04 (Fig 3E) and 05 (Fig 3C).
#
# Only DMCs that GREAT associates with at least one gene are written, so this table has fewer
# rows than the DMC table. Fig 3C counts are taken from this table (see 05).
# Gene and distance lists are collapsed with ", " (04 depends on this format).

suppressPackageStartupMessages({
  library(GenomicRanges)
  library(rGREAT)
})
source("00_paths.R")
inp <- file.path(OUT_DIR, "dmc")
out <- file.path(OUT_DIR, "dmc_genes"); dir.create(out, recursive = TRUE, showWarnings = FALSE)

for (cc in CONTRASTS) {
  tag <- tag_of(cc)
  x <- read.table(file.path(inp, paste0(tag, "_diff_methyl.txt")), header = TRUE, sep = "\t")
  bedgr <- GRanges(x$chr, IRanges(x$start, x$end), x$strand)
  mcols(bedgr)[[paste0(tag, "_sig.meth.diff")]] <- x$meth.diff   # column name as in the original output

  genes <- great(bedgr, "GO:BP", "TxDb.Rnorvegicus.UCSC.rn7.refGene")
  tbl <- as.data.frame(getRegionGeneAssociations(genes))
  tbl$annotated_genes <- vapply(tbl$annotated_genes, paste, collapse = ", ", character(1L))
  tbl$dist_to_TSS     <- vapply(tbl$dist_to_TSS,     paste, collapse = ", ", character(1L))
  write.table(tbl, file.path(out, paste0(tag, "_gene_annotation.txt")),
              row.names = FALSE, quote = FALSE, sep = "\t")
}

writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
