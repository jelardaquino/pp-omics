# 500 bp tile DMRs on chromosomes 1-20, sex contrasts only.
#
# Produces: results/dmr_tiles/<A>vs<B>_diff_10_qval_05.txt
#           results/dmr_tiles/<A>vs<B>_gene_parts.{txt,pdf}
#   -> Fig 3D (genomic distribution pie charts: LPM, LPF and VEH vs FEM).
#
# Settings (these differ from 01):
#   - each contrast is read on its own (CpGs >= 10 reads); no filterByCoverage, no normalizeCoverage
#   - calculateDiffMeth defaults (no overdispersion correction; SLIM q-values)
#   - tiles: win.size = 500, step.size = 250, cov.bases = 10; DMR = |meth.diff| > 10 and q < 0.05
# Treatment codes are the original ones: group A = 2, group B (VP) = 1.

suppressPackageStartupMessages({
  library(methylKit)
  library(genomation)
  library(GenomicRanges)
})
source("00_paths.R")
out <- file.path(OUT_DIR, "dmr_tiles"); dir.create(out, recursive = TRUE, showWarnings = FALSE)

samples  <- read.delim(SAMPLE_SHEET)
gene.obj <- readTranscriptFeatures(GENE_BED)
file_idx <- function(f) as.integer(sub("^.*_([0-9]+)[.]csv[.]gz$", "\\1", f))

for (cc in SEX_CONTRASTS) {
  tag <- tag_of(cc)
  # original file order: group B (VP) first, then group A; numeric order within group
  sel <- samples[samples$group %in% cc, ]
  sel <- sel[order(match(sel$group, rev(cc)), file_idx(sel$chr1_20_file)), ]
  trt <- ifelse(sel$group == cc[1], 2, 1)

  myobj <- methRead(as.list(file.path(COV_CHR1_20, sel$chr1_20_file)),
                    sample.id = as.list(sel$group),
                    pipeline  = "bismarkCoverage",
                    assembly  = "mRatBN7.2",
                    treatment = trt,
                    mincov    = 10)

  myobj_win <- tileMethylCounts(myobj, win.size = 500, step.size = 250, cov.bases = 10)
  meth_win  <- methylKit::unite(myobj_win, destrand = FALSE, mc.cores = N_CORES)
  myDiff_win   <- calculateDiffMeth(meth_win, mc.cores = N_CORES)
  myDiff10_win <- getMethylDiff(myDiff_win, difference = 10, qvalue = 0.05)

  d <- getData(myDiff10_win)
  write.table(d, file.path(out, paste0(tag, "_diff_10_qval_05.txt")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  message(sprintf("%s: %d DMR tiles (%d hyper, %d hypo)", tag, nrow(d),
                  sum(d$meth.diff > 0), sum(d$meth.diff < 0)))

  diffAnn <- annotateWithGeneParts(as(myDiff10_win, "GRanges"), gene.obj)
  st <- getTargetAnnotationStats(diffAnn, percentage = TRUE, precedence = TRUE)
  write.table(data.frame(feature = names(st), percent = st),
              file.path(out, paste0(tag, "_gene_parts.txt")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  pdf(file.path(out, paste0(tag, "_gene_parts.pdf")), width = 9, height = 8)
  plotTargetAnnotation(diffAnn, precedence = TRUE,
                       main = paste("differential methylated regions annotation:", cc[1], "vs", cc[2]))
  dev.off()
}

writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
