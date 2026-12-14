# Sample-level PCA for rat MPN and ram RNA-seq (supplementary QC figures).
# VST (blind = TRUE) on DESeq2 objects, top-500 most variable genes, matching plotPCA defaults.
# Also reports how much of each PC is explained by group, litter / animal, region, and
# library size (R^2 from a one-way linear model), to address subject- and litter-level effects.
suppressPackageStartupMessages({
  library(DESeq2); library(data.table); library(ggplot2); library(ggrepel)
})
PROJ <- "/data/jaquino/OHSU"
OUT  <- file.path(PROJ, "analysis", "pca"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
NTOP <- 500

pca_df <- function(mat, ntop = NTOP, npc = 5) {
  rv  <- apply(mat, 1, var)
  sel <- order(rv, decreasing = TRUE)[seq_len(min(ntop, length(rv)))]
  p   <- prcomp(t(mat[sel, ]), center = TRUE, scale. = FALSE)
  ve  <- p$sdev^2 / sum(p$sdev^2)
  list(x = as.data.frame(p$x[, seq_len(min(npc, ncol(p$x)))]), var = ve)
}
r2_table <- function(pcs, ve, covars) {
  rbindlist(lapply(names(pcs), function(pc) {
    k <- as.integer(sub("PC", "", pc))
    data.table(PC = pc, pct_var = round(100 * ve[k], 1),
               t(sapply(covars, function(v) round(summary(lm(pcs[[pc]] ~ v))$r.squared, 2))))
  }))
}
theme_pca <- theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "grey92"),
        legend.key.size = unit(0.4, "cm"), plot.title = element_text(size = 10, face = "bold"))
axlab <- function(ve) list(xlab(sprintf("PC1 (%.1f%%)", 100 * ve[1])), ylab(sprintf("PC2 (%.1f%%)", 100 * ve[2])))

# =========================== RAT (MPN, n = 41) ===========================
dds <- readRDS(file.path(PROJ, "analysis/deseq2/dds.rds"))
vsd <- vst(dds, blind = TRUE)
cd  <- as.data.table(as.data.frame(colData(dds)))   # colData already carries `lib`
cd[, litter := sub("_.*$", "", lib)]            # sample-name prefix (H1, M3, B24, ...) = putative litter
cd[, sf := sizeFactors(dds)[lib]]
grp_cols   <- c(VEH = "#7F7F7F", LPF = "#1FA36B", LPM = "#7B3FE4", FEM = "#D1495B")
grp_shapes <- c(VEH = 16, LPF = 17, LPM = 15, FEM = 18)

rat_all <- pca_df(assay(vsd))
ra <- cbind(cd, rat_all$x)
males <- cd[condition != "FEM", lib]
rat_m <- pca_df(assay(vsd)[, males])
rm_ <- cbind(cd[match(males, lib)], rat_m$x)

pA <- ggplot(ra, aes(PC1, PC2, colour = condition, shape = condition)) +
  geom_point(size = 2.6) + scale_colour_manual(values = grp_cols, name = NULL) +
  scale_shape_manual(values = grp_shapes, name = NULL) + axlab(rat_all$var) +
  ggtitle("A  Rat MPN, all samples (n = 41)") + theme_pca
pB <- ggplot(ra, aes(PC1, PC2, shape = condition)) +
  geom_point(size = 2.6, colour = "grey55") +
  geom_text_repel(aes(label = litter), size = 2.4, max.overlaps = 60, seed = 1,
                  segment.colour = "grey70", min.segment.length = 0.2) +
  scale_shape_manual(values = grp_shapes, name = NULL) + axlab(rat_all$var) +
  ggtitle("B  Same PCA, labelled by litter") + theme_pca
pC <- ggplot(rm_, aes(PC1, PC2, colour = condition, shape = condition)) +
  geom_point(size = 2.6) + scale_colour_manual(values = grp_cols, name = NULL) +
  scale_shape_manual(values = grp_shapes, name = NULL) + axlab(rat_m$var) +
  ggtitle("C  Males only (n = 31)") + theme_pca

rat_r2 <- rbindlist(fill = TRUE, list(
  cbind(set = "all_41", r2_table(rat_all$x, rat_all$var,
        list(group = ra$condition, sex = ra$Sex, litter = ra$litter, size_factor = ra$sf))),
  cbind(set = "males_31", r2_table(rat_m$x, rat_m$var,
        list(group = rm_$condition, litter = rm_$litter, size_factor = rm_$sf)))))
fwrite(ra[, .(lib, condition, Sex, litter, sf, PC1, PC2, PC3, PC4, PC5)], file.path(OUT, "rat_pca_scores_all41.csv"))
fwrite(rm_[, .(lib, condition, litter, sf, PC1, PC2, PC3, PC4, PC5)], file.path(OUT, "rat_pca_scores_males31.csv"))
fwrite(rat_r2, file.path(OUT, "rat_pca_R2.csv"))

# =========================== RAM (n = 18; 6 rams x 3 regions) ===========================
ss <- fread(file.path(PROJ, "geo_submission_ram/sample_sheet_check.csv"))
rc <- fread(file.path(PROJ, "geo_submission_ram/raw_counts_all_samples.txt"))
cm <- as.matrix(rc[, ss$lib, with = FALSE]); rownames(cm) <- rc$ensembl_gene_id
keep <- rowSums(cm >= 10) >= 3                  # same pre-filter as the ram DE analysis
cat("Ram genes kept:", sum(keep), "of", nrow(cm), "\n")
scd <- data.frame(ram = factor(ss$ram), region = factor(ss$abbr, levels = c("AMYG", "BST", "OFC")),
                  pref = factor(ss$orient, levels = c("FOR", "MOR")), row.names = ss$lib)
ddr <- DESeqDataSetFromMatrix(cm[keep, ], scd, design = ~ 1)
vsr <- vst(ddr, blind = TRUE)
reg_cols <- c(AMYG = "#257DE0", BST = "#F47230", OFC = "#00B894")
pref_shapes <- c(FOR = 1, MOR = 16)              # open = FOR, filled = MOR

ram_all <- pca_df(assay(vsr))
rr <- cbind(as.data.table(scd, keep.rownames = "lib"), ram_all$x)
pD <- ggplot(rr, aes(PC1, PC2, colour = region, shape = pref)) +
  geom_point(size = 2.8, stroke = 1) +
  geom_text_repel(aes(label = ram), size = 2.4, colour = "grey25", seed = 1, max.overlaps = 50,
                  segment.colour = "grey70", min.segment.length = 0.2) +
  scale_colour_manual(values = reg_cols, name = "Region") +
  scale_shape_manual(values = pref_shapes, name = "Preference") + axlab(ram_all$var) +
  ggtitle("A  Ram, all samples (n = 18)") + theme_pca

ram_reg <- list(); ram_r2 <- list(cbind(set = "all_18", r2_table(ram_all$x, ram_all$var,
                 list(region = rr$region, ram = rr$ram, preference = rr$pref))))
for (r in levels(scd$region)) {
  ids <- rownames(scd)[scd$region == r]
  pr  <- pca_df(assay(vsr)[, ids], npc = 5)
  d   <- cbind(as.data.table(scd[ids, ], keep.rownames = "lib"), pr$x)
  ram_reg[[r]] <- ggplot(d, aes(PC1, PC2, shape = pref)) +
    geom_point(size = 2.8, stroke = 1, colour = reg_cols[[r]]) +
    geom_text_repel(aes(label = ram), size = 2.4, colour = "grey25", seed = 1,
                    segment.colour = "grey70", min.segment.length = 0.2) +
    scale_shape_manual(values = pref_shapes, name = "Preference", drop = FALSE) + axlab(pr$var) +
    ggtitle(sprintf("%s  %s (n = 6)", LETTERS[1 + match(r, levels(scd$region))], r)) + theme_pca
  ram_r2[[r]] <- cbind(set = r, r2_table(pr$x, pr$var, list(preference = d$pref)))
  fwrite(d, file.path(OUT, sprintf("ram_pca_scores_%s.csv", r)))
}
fwrite(rr, file.path(OUT, "ram_pca_scores_all18.csv"))
fwrite(rbindlist(ram_r2, fill = TRUE), file.path(OUT, "ram_pca_R2.csv"))

# ---- correlation of ram samples: do samples group by animal within region? ----
cr <- cor(assay(vsr)[order(apply(assay(vsr), 1, var), decreasing = TRUE)[1:NTOP], ], method = "pearson")
fwrite(data.table(lib = rownames(cr), cr), file.path(OUT, "ram_sample_correlation_top500.csv"))

# =========================== write figures ===========================
save_multi <- function(plots, file, ncol, w, h) {   # base-grid layout (no patchwork dependency)
  nrow <- ceiling(length(plots) / ncol)
  draw <- function() {
    grid::grid.newpage()
    grid::pushViewport(grid::viewport(layout = grid::grid.layout(nrow, ncol)))
    for (i in seq_along(plots))
      print(plots[[i]], vp = grid::viewport(layout.pos.row = (i - 1) %/% ncol + 1,
                                            layout.pos.col = (i - 1) %% ncol + 1))
  }
  grDevices::pdf(paste0(file, ".pdf"), width = w, height = h); draw(); grDevices::dev.off()
  grDevices::png(paste0(file, ".png"), width = w, height = h, units = "in", res = 300); draw(); grDevices::dev.off()
  grDevices::tiff(paste0(file, ".tif"), width = w, height = h, units = "in", res = 300, compression = "lzw"); draw(); grDevices::dev.off()
}
save_multi(list(pA, pB, pC), file.path(OUT, "SuppFig_rat_PCA"), ncol = 3, w = 13, h = 4)
save_multi(c(list(pD), unname(ram_reg)), file.path(OUT, "SuppFig_ram_PCA"), ncol = 2, w = 9, h = 8)

print(rat_r2); print(rbindlist(ram_r2, fill = TRUE))
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
