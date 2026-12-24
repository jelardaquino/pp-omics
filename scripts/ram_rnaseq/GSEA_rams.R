# =========================
# Sheep -> ranked GO pipeline
# Uses gprofiler2 ordered_query on sheep gene symbols
# =========================

# packages
library(readr)
library(dplyr)
library(rtracklayer)
library(gprofiler2)
library(ggplot2)
library(tools)
library(purrr)

# -------------------------
# input files
# -------------------------
files <- c(
  "RAM_AMY_MORvFOR.csv",
  "RAM_BNST_MORvFOR.csv",
  "RAM_PFC_MORvFOR.csv"
)

gtf_file <- "Ovis_aries_rambouillet.ARS-UI_Ramb_v2.0.113.gtf"

# -------------------------
# load GTF and build gene_id -> gene_name map
# -------------------------
gtf <- import(gtf_file)
gtf_df <- as.data.frame(gtf)

gtf_genes <- gtf_df %>%
  filter(type == "gene") %>%
  transmute(
    gene_id = as.character(gene_id),
    gene_name = as.character(gene_name)
  ) %>%
  filter(!is.na(gene_id), gene_id != "") %>%
  distinct()

# -------------------------
# helper function
# -------------------------
run_sheep_ranked_go <- function(file_path, gtf_genes_tbl) {
  message("Processing: ", file_path)

  base_name <- file_path_sans_ext(basename(file_path))

  # read DE results
  df <- read.csv(file_path, stringsAsFactors = FALSE)

  # basic checks
  required_cols <- c("GeneId", "log2FoldChange")
  missing_cols <- setdiff(required_cols, colnames(df))
  if (length(missing_cols) > 0) {
    stop(
      sprintf(
        "File %s is missing required column(s): %s",
        file_path,
        paste(missing_cols, collapse = ", ")
      )
    )
  }

  # map gene ids to sheep gene symbols
  df_mapped <- df %>%
    mutate(GeneId = as.character(GeneId)) %>%
    left_join(gtf_genes, by = c("GeneId" = "gene_id"))

  # save mapped table
  write.csv(
    df_mapped,
    paste0(base_name, "_mapped_genes.csv"),
    row.names = FALSE
  )

  # keep all genes with usable gene_name + log2FC
  ranked_df <- df_mapped %>%
    filter(!is.na(log2FoldChange)) %>%
    filter(!is.na(gene_name), gene_name != "") %>%
    group_by(gene_name) %>%
    slice_max(order_by = abs(log2FoldChange), n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    arrange(desc(log2FoldChange))

  # save ranked genes table
  write.csv(
    ranked_df,
    paste0(base_name, "_ranked_genes.csv"),
    row.names = FALSE
  )

  # ranked gene vector for ordered_query
  ranked_genes <- ranked_df$gene_name

  if (length(ranked_genes) < 10) {
    warning("Too few mapped genes for ordered GO analysis in ", file_path)
    return(invisible(NULL))
  }

  # ranked GO analysis in sheep
  go_res <- gost(
    query = ranked_genes,
    organism = "oaries",
    ordered_query = TRUE,
    sources = c("GO:BP", "GO:MF", "GO:CC"),
    correction_method = "fdr",
    significant = FALSE
  )

  if (is.null(go_res) || is.null(go_res$result) || nrow(go_res$result) == 0) {
    warning("No GO results returned for ", file_path)
    return(invisible(NULL))
  }

  go_table <- go_res$result %>%
    arrange(p_value)

  go_table_clean <- go_table %>%
    mutate(
        parents = map_chr(parents, ~ paste(.x, collapse = ";"))
    )

  # save all GO results
  write.csv(go_table_clean, "sheep_GO_results.csv", row.names = FALSE)

  # make top-15 plot if significant terms exist
  if (nrow(sig_go) > 0) {
    top_terms <- sig_go[1:min(15, nrow(sig_go)), ]
    top_terms$term_name <- factor(top_terms$term_name, levels = rev(top_terms$term_name))

    p <- ggplot(top_terms, aes(x = term_name, y = -log10(p_value))) +
      geom_col() +
      coord_flip() +
      labs(
        x = NULL,
        y = "-log10(FDR p-value)",
        title = paste("Top ranked GO terms:", base_name)
      ) +
      theme_bw(base_size = 12)

    ggsave(
      filename = paste0(base_name, "_ranked_GO_top15.png"),
      plot = p,
      width = 9,
      height = 6,
      dpi = 300
    )
  } else {
    warning("No significant ranked GO terms for ", file_path)
  }

  invisible(
    list(
      mapped = df_mapped,
      ranked = ranked_df,
      go = go_table
    )
  )
}

# -------------------------
# run all files
# -------------------------
results <- lapply(files, run_sheep_ranked_go, gtf_genes_tbl = gtf_genes)
names(results) <- file_path_sans_ext(basename(files))