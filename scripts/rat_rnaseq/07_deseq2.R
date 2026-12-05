# DESeq2: single model (~ condition) across all 41 samples, six pairwise Wald contrasts,
# BH-adjusted, padj < 0.1. VST (blind = TRUE) + PCA for sample-level QC.
suppressPackageStartupMessages({
  library(DESeq2); library(data.table); library(ggplot2); library(ggrepel)
})
# PROJ: data directory (see scripts/rat_rnaseq/env.sh); REPO: this repository
PROJ <- Sys.getenv("PROJ", unset = NA)
REPO <- Sys.getenv("REPO", unset = NA)
stopifnot(!is.na(PROJ), !is.na(REPO))
AN  <- file.path(PROJ, "analysis")
OUT <- file.path(AN, "deseq2"); dir.create(OUT, showWarnings = FALSE)
ALPHA <- 0.1

# ---- sample table ----
meta <- fread(file.path(REPO, "metadata", "ratRRBSmetadata.txt"), sep = "\t")[, 1:4]
meta[, lib := gsub(".", "_", SampleName, fixed = TRUE)]
cond_map <- c(Let.Male = "LPM", Let.Fem = "LPF", Veh.Fem = "VEH", Veh.Proestrus = "FEM")
meta[, condition := factor(cond_map[Phenotype], levels = c("VEH", "LPF", "LPM", "FEM"))]
stopifnot(!anyNA(meta$condition), nrow(meta) == 41)

# ---- merge featureCounts ----
files <- list.files(file.path(AN, "featurecounts"), pattern = "^RNA230206CR_.*_L001\\.txt$", full.names = TRUE)
libs  <- sub("^RNA230206CR_(.+)_S\\d+_L001\\.txt$", "\\1", basename(files))
stopifnot(setequal(libs, meta$lib))
counts <- NULL
for (i in seq_along(files)) {
  fc <- fread(files[i], skip = "Geneid")
  if (is.null(counts)) counts <- data.table(gene_symbol = fc$Geneid)
  stopifnot(identical(counts$gene_symbol, fc$Geneid))
  counts[[libs[i]]] <- fc[[ncol(fc)]]
}
setcolorder(counts, c("gene_symbol", meta$lib))
fwrite(counts, file.path(OUT, "raw_counts.tsv"), sep = "\t")
cm <- as.matrix(counts[, -1]); rownames(cm) <- counts$gene_symbol

# ---- fit ----
cd <- data.frame(meta[, .(lib, SampleName, Sex, Phenotype, condition)], row.names = meta$lib)
dds <- DESeqDataSetFromMatrix(cm[, rownames(cd)], cd, design = ~ condition)
dds <- DESeq(dds)
saveRDS(dds, file.path(OUT, "dds.rds"))

norm <- counts(dds, normalized = TRUE)
fwrite(data.table(gene_symbol = rownames(norm), norm), file.path(OUT, "normalized_counts.csv"))
fwrite(data.table(sample = names(sizeFactors(dds)), size_factor = sizeFactors(dds),
                  condition = dds$condition), file.path(OUT, "size_factors.csv"))

# ---- six pairwise contrasts ----
contrasts <- list(c("LPM", "LPF"), c("LPM", "VEH"), c("LPF", "VEH"),
                  c("LPM", "FEM"), c("LPF", "FEM"), c("VEH", "FEM"))
summ <- rbindlist(lapply(contrasts, function(k) {
  res <- results(dds, contrast = c("condition", k[1], k[2]), alpha = ALPHA, pAdjustMethod = "BH")
  dt <- data.table(gene_symbol = rownames(res), as.data.frame(res))[order(padj, pvalue)]
  name <- paste0(k[1], "_vs_", k[2])
  fwrite(dt, file.path(OUT, paste0("DE_", name, ".csv")))
  fwrite(dt[!is.na(padj) & padj < ALPHA], file.path(OUT, paste0("DE_", name, "_padj0.1.csv")))
  data.table(contrast = name, numerator = k[1], denominator = k[2],
             tested = sum(!is.na(res$padj)),
             filter_threshold_baseMean = unname(metadata(res)$filterThreshold),
             DE_padj_lt_0.1 = sum(res$padj < ALPHA, na.rm = TRUE),
             up = sum(res$padj < ALPHA & res$log2FoldChange > 0, na.rm = TRUE),
             down = sum(res$padj < ALPHA & res$log2FoldChange < 0, na.rm = TRUE))
}))
fwrite(summ, file.path(OUT, "DE_summary.csv"))
print(summ)

# ---- VST + PCA ----
vsd <- vst(dds, blind = TRUE)
fwrite(data.table(gene_symbol = rownames(vsd), assay(vsd)), file.path(OUT, "vst_blind.csv"))
pc <- plotPCA(vsd, intgroup = "condition", ntop = 500, returnData = TRUE)
pv <- round(100 * attr(pc, "percentVar"), 1)
fwrite(pc, file.path(OUT, "pca_vst_top500.csv"))
p <- ggplot(pc, aes(PC1, PC2, colour = condition, label = name)) +
  geom_point(size = 3) + geom_text_repel(size = 2.5, show.legend = FALSE, max.overlaps = 50) +
  labs(x = paste0("PC1 (", pv[1], "%)"), y = paste0("PC2 (", pv[2], "%)"),
       title = "VST (blind), top 500 variable genes") +
  theme_bw()
ggsave(file.path(OUT, "PCA_vst.pdf"), p, width = 7, height = 5.5)
ggsave(file.path(OUT, "PCA_vst.png"), p, width = 7, height = 5.5, dpi = 200)

writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
