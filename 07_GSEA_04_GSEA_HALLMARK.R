# 07D_GSEA_HALLMARK.R
#
# Purpose:
# Perform MSigDB Hallmark gene set enrichment analysis using a ranked
# Entrez gene list generated from gene-level limma differential-expression results.
#
# Inputs:
# - results/gsea/gene_ranks_entrez.rds
#
# Outputs:
# - results/gsea/tables/GSEA_HALLMARK_full.csv
# - results/gsea/tables/GSEA_HALLMARK_significant.csv
# - results/gsea/tables/GSEA_HALLMARK.csv
# - results/gsea/figures/GSEA_HALLMARK.png
#
# R version 4.5.2


# -----------------------------
# 1. Set seed
# -----------------------------

set.seed(123)


# -----------------------------
# 2. Load libraries
# -----------------------------

library(clusterProfiler) # version 4.18.4
library(msigdbr)         # version 26.1.0
library(dplyr)           # version 1.2.0
library(stringr)         # version 1.6.0
library(ggplot2)         # version 4.0.2


# -----------------------------
# 3. Load ranked Entrez gene list
# -----------------------------

gsea_table_dir <- "results/gsea/tables"
gsea_figure_dir <- "results/gsea/figures"

gene_ranks_entrez <- readRDS(
  "results/gsea/gene_ranks_entrez.rds"
)


# -----------------------------
# 4. Validate ranked gene list
# -----------------------------

gene_ranks_entrez <- gene_ranks_entrez[
  !is.na(gene_ranks_entrez) &
    !is.na(names(gene_ranks_entrez)) &
    names(gene_ranks_entrez) != ""
]

gene_ranks_entrez <- gene_ranks_entrez[
  !duplicated(names(gene_ranks_entrez))
]

gene_ranks_entrez <- sort(
  gene_ranks_entrez,
  decreasing = TRUE
)

if (length(gene_ranks_entrez) == 0) {
  stop("Ranked Entrez gene list is empty.")
}

if (any(is.na(gene_ranks_entrez))) {
  stop("Ranked Entrez gene list contains missing rank statistics.")
}

if (any(is.na(names(gene_ranks_entrez)))) {
  stop("Ranked Entrez gene list contains missing Entrez IDs.")
}

if (anyDuplicated(names(gene_ranks_entrez)) > 0) {
  stop("Ranked Entrez gene list contains duplicated Entrez IDs.")
}


# -----------------------------
# 5. Create output directories
# -----------------------------

dir.create(
  gsea_table_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  gsea_figure_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# -----------------------------
# 6. Retrieve MSigDB Hallmark gene sets
# -----------------------------

msig_hallmark <- msigdbr(
  db_species = "HS",
  species = "Mus musculus",
  collection = "H"
)

hallmark_sets <- msig_hallmark %>%
  dplyr::select(
    gs_name,
    entrez_gene = ncbi_gene
  ) %>%
  dplyr::filter(
    !is.na(entrez_gene)
  ) %>%
  dplyr::distinct()

if (nrow(hallmark_sets) == 0) {
  stop("No Hallmark gene sets were retrieved from msigdbr.")
}

message(
  "MSigDB database version: ",
  paste(unique(msig_hallmark$db_version), collapse = ", ")
)

# -----------------------------
# 7. Run Hallmark GSEA
# -----------------------------

gsea_hallmark <- GSEA(
  geneList = gene_ranks_entrez,
  TERM2GENE = hallmark_sets,
  minGSSize = 10,
  maxGSSize = 500,
  pvalueCutoff = 1,
  pAdjustMethod = "BH",
  verbose = FALSE
)

df_hallmark <- as.data.frame(gsea_hallmark@result)

# -----------------------------
# 8. Add core gene counts
# -----------------------------

if (nrow(df_hallmark) > 0 && "core_enrichment" %in% colnames(df_hallmark)) {
  df_hallmark$core_genes <- ifelse(
    is.na(df_hallmark$core_enrichment) | df_hallmark$core_enrichment == "",
    0,
    str_count(df_hallmark$core_enrichment, "/") + 1
  )
}

df_hallmark_sig <- df_hallmark %>%
  filter(!is.na(p.adjust), p.adjust < 0.05)


# -----------------------------
# 9. Save Hallmark GSEA results
# -----------------------------

write.csv(
  df_hallmark,
  file.path(gsea_table_dir, "GSEA_HALLMARK_full.csv"),
  row.names = FALSE
)

write.csv(
  df_hallmark_sig,
  file.path(gsea_table_dir, "GSEA_HALLMARK_significant.csv"),
  row.names = FALSE
)

# Backwards-compatible filename
write.csv(
  df_hallmark_sig,
  file.path(gsea_table_dir, "GSEA_HALLMARK.csv"),
  row.names = FALSE
)


# -----------------------------
# 10. Generate Hallmark dot plot
# -----------------------------

if (nrow(df_hallmark_sig) > 0) {
  
  df_hallmark_plot <- df_hallmark_sig %>%
  mutate(
    gene_set_key = vapply(
      as.character(ID),
      function(id) paste(
        sort(unique(gsea_hallmark@geneSets[[id]])),
        collapse = ";"
      ),
      character(1)
    )
  ) %>%
  arrange(p.adjust, desc(abs(NES)), ID) %>%
  distinct(gene_set_key, .keep_all = TRUE) %>%
  slice_head(n = 10)
  
  if (nrow(df_hallmark_plot) > 0) {
    
    df_hallmark_plot$Description <- gsub(
      "HALLMARK_",
      "",
      df_hallmark_plot$Description
    )
    
    df_hallmark_plot$Description <- gsub(
      "_",
      " ",
      df_hallmark_plot$Description
    )
    
    df_hallmark_plot$Description <- str_to_title(
      tolower(df_hallmark_plot$Description)
    )
    
    df_hallmark_plot$Description <- str_wrap(
      df_hallmark_plot$Description,
      width = 40
    )
    
# Confirm that all plotted NES values fall within
# the standardized axis limits.

stopifnot(all(abs(df_hallmark_plot$NES) <= 3))
    
    p_hallmark <- ggplot(
      df_hallmark_plot,
      aes(
        x = NES,
        y = reorder(Description, NES),
        size = core_genes,
        color = -log10(p.adjust)
      )
    ) +
      geom_vline(
        xintercept = 0,
        linetype = "dashed",
        linewidth = 0.5
      ) +
      geom_point() +
     scale_x_continuous(
  limits = c(-3, 3),
  breaks = seq(-3, 3, by = 1),
  labels = as.character(seq(-3, 3, by = 1))
) +
      scale_color_gradient(
        low = "#FEE5D9",
        high = "#CB181D"
      ) +
      labs(
        x = "Normalized enrichment score (NES)",
        y = NULL,
        size = "Core genes",
        color = expression(-log[10] ~ "(adjusted P-value)")
      ) +
    guides(
  color = guide_colorbar(order = 1),
  size = guide_legend(order = 2)
) +
      theme_classic(base_size = 14) +
      theme(
        axis.text.y = element_text(size = 12),
        axis.text.x = element_text(size = 12),
        axis.title.x = element_text(size = 14),
        legend.title = element_text(size = 12),
        legend.text = element_text(size = 11)
      )
    
    ggsave(
      file.path(gsea_figure_dir, "GSEA_HALLMARK.png"),
      p_hallmark,
      width = 8,
      height = 5,
      dpi = 300
    )
    
  } else {
    
    message("No significant Hallmark pathways available for plotting.")
  }
  
} else {
  
  message("No significant Hallmark pathways found at p.adjust < 0.05.")
}


# -----------------------------
# 11. Summary
# -----------------------------

message("Hallmark GSEA complete.")

message("Input: DABG-filtered, sex-adjusted ranked gene list.")

message(
  "Genes included in ranked Entrez list: ",
  length(gene_ranks_entrez)
)

message(
  "Hallmark gene sets retrieved: ",
  length(unique(hallmark_sets$gs_name))
)

message(
  "Total Hallmark pathways returned: ",
  nrow(df_hallmark)
)

message(
  "Significant Hallmark pathways: ",
  nrow(df_hallmark_sig)
)

message(
  "Positively enriched significant Hallmark pathways: ",
  sum(df_hallmark_sig$NES > 0)
)

message(
  "Negatively enriched significant Hallmark pathways: ",
  sum(df_hallmark_sig$NES < 0)
)

# Display significant Hallmark enrichment results.

print(
  df_hallmark_sig %>%
    select(ID, Description, setSize, NES, pvalue, p.adjust) %>%
    arrange(p.adjust)
)

message(
  "Hallmark full results saved as: ",
  file.path(gsea_table_dir, "GSEA_HALLMARK_full.csv")
)

message(
  "Hallmark significant results saved as: ",
  file.path(gsea_table_dir, "GSEA_HALLMARK_significant.csv")
)

message(
  "Hallmark plot saved as: ",
  file.path(gsea_figure_dir, "GSEA_HALLMARK.png")
)
