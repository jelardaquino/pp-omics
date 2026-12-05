# Hyper-/hypomethylated counts shown in Fig 3A, Fig 3C and Suppl Fig 2A.
#
#   Fig 3A        male-only contrasts, DMC table from 01 (all chromosomes)
#   Suppl Fig 2A  sex contrasts, DMC table from 01 (all chromosomes)
#   Fig 3C        sex contrasts, chromosomes 1-20: unique CpGs in the GREAT table from 03,
#                 i.e. autosomal DMCs that GREAT assigned to at least one gene
# meth.diff > 0 = hypermethylated in group A (the first group named in the contrast).

source("00_paths.R")
out <- file.path(OUT_DIR, "fig3_counts.txt")

count_dir <- function(md) c(hyper = sum(md > 0), hypo = sum(md < 0), total = length(md))
autosomes <- as.character(1:20)
rows <- list()

for (cc in CONTRASTS) {
  tag <- tag_of(cc)
  d <- read.table(file.path(OUT_DIR, "dmc", paste0(tag, "_diff_methyl.txt")), header = TRUE, sep = "\t")
  panel <- if (cc[2] == "VP") "Suppl Fig 2A" else "Fig 3A"
  rows[[length(rows) + 1]] <- c(contrast = tag, panel = panel, count_dir(d$meth.diff))

  if (cc[2] == "VP") {
    g <- read.table(file.path(OUT_DIR, "dmc_genes", paste0(tag, "_gene_annotation.txt")),
                    header = TRUE, sep = "\t")
    g <- g[g$seqnames %in% autosomes, ]
    g <- g[!duplicated(g[, c("seqnames", "start")]), ]
    rows[[length(rows) + 1]] <- c(contrast = tag, panel = "Fig 3C",
                                  count_dir(g[[paste0(tag, "_sig.meth.diff")]]))
  }
}

res <- as.data.frame(do.call(rbind, rows))
print(res, row.names = FALSE)
write.table(res, out, sep = "\t", quote = FALSE, row.names = FALSE)
