# Differentially methylated cytosines (single-CpG resolution), all chromosomes.
#
# Produces: results/dmc/<A>vs<B>_diff_methyl.txt (input to 03 and 05)
#           results/dmc/<A>vs<B>_gene_parts.{txt,pdf}
#   -> Fig 3A (male-only contrasts), Suppl Fig 2A (sex contrasts, sex chromosomes included),
#      Suppl Fig 2B / Results text (promoter 56-62%, intergenic 23-27%, intron 10-11%, exon ~5%).
#
# Steps, in the original order:
#   1. read all 41 samples, CpGs with >= 10 reads
#   2. filterByCoverage: drop CpGs < 10 reads or above the 99.9th coverage percentile per sample
#   3. normalizeCoverage (median)
#   4. unite across all 41 samples (CpGs covered in every sample), destrand = FALSE
#   5. keep CpGs whose across-sample SD of % methylation is > 2
#   6. per contrast: logistic regression, McCullagh-Nelder overdispersion correction,
#      chi-square test, BH adjustment; DMC = |meth.diff| > 2 and q < 0.01
#
# Treatment codes are the original ones (LM = 3, LF = 2, VF = 1, VP = 0) and samples are read
# in the original order, so the output reproduces the published tables.

suppressPackageStartupMessages({
  library(methylKit)
  library(genomation)
  library(GenomicRanges)
})
source("00_paths.R")
out <- file.path(OUT_DIR, "dmc"); dir.create(out, recursive = TRUE, showWarnings = FALSE)

samples <- read.delim(SAMPLE_SHEET)
samples <- samples[order(samples$order_2023), ]

myobj <- methRead(as.list(file.path(COV_DIR, samples$cov_file)),
                  sample.id = as.list(samples$group),
                  pipeline  = "bismarkCoverage",
                  assembly  = "mRatBN7.2",
                  treatment = samples$trt_code_2023,
                  mincov    = 10)

myobj.filt <- filterByCoverage(myobj, lo.count = 10, lo.perc = NULL,
                               hi.count = NULL, hi.perc = 99.9)
myobj.filt.norm <- normalizeCoverage(myobj.filt, method = "median")
meth <- methylKit::unite(myobj.filt.norm, destrand = FALSE)

sds  <- matrixStats::rowSds(percMethylation(meth))
meth <- meth[sds > 2]
message("CpGs after unite + SD filter: ", nrow(meth))

gene.obj <- readTranscriptFeatures(GENE_BED)

for (cc in CONTRASTS) {
  tag <- tag_of(cc)
  sel <- samples[samples$group %in% cc, ]
  sel <- sel[order(match(sel$group, cc)), ]          # group A first, then group B
  m   <- reorganize(meth, sample.ids = sel$group, treatment = sel$trt_code_2023)

  myDiff   <- calculateDiffMeth(m, overdispersion = "MN", adjust = "BH", mc.cores = N_CORES)
  myDiff2p <- getMethylDiff(myDiff, difference = 2, qvalue = 0.01)
  myDiff2p <- myDiff2p[order(myDiff2p$qvalue), ]
  d <- getData(myDiff2p)
  write.table(d, file.path(out, paste0(tag, "_diff_methyl.txt")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  message(sprintf("%s: %d DMCs (%d hyper, %d hypo)", tag, nrow(d),
                  sum(d$meth.diff > 0), sum(d$meth.diff < 0)))

  # promoter / exon / intron / intergenic, by precedence
  diffAnn <- annotateWithGeneParts(as(myDiff2p, "GRanges"), gene.obj)
  st <- getTargetAnnotationStats(diffAnn, percentage = TRUE, precedence = TRUE)
  write.table(data.frame(feature = names(st), percent = st),
              file.path(out, paste0(tag, "_gene_parts.txt")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  pdf(file.path(out, paste0(tag, "_gene_parts.pdf")), width = 8, height = 6)
  plotTargetAnnotation(diffAnn, precedence = TRUE,
                       main = paste("differential methylation annotation:", cc[1], "vs", cc[2]))
  dev.off()
}

writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
