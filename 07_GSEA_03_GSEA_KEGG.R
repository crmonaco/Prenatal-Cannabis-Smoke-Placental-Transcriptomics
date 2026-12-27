# 07C_GSEA_KEGG.R
#
# Purpose:
# Perform KEGG gene set enrichment analysis using a ranked Entrez gene list
# generated from gene-level limma differential-expression results.
#
# Inputs:
# - results/gsea/gene_ranks_entrez.rds
#
# Outputs:
# - results/gsea/tables/GSEA_KEGG_full.csv
# - results/gsea/tables/GSEA_KEGG_significant.csv
# - results/gsea/tables/GSEA_KEGG.csv
# - results/gsea/figures/GSEA_KEGG.png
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

# Verify that the updated ranked gene list is being used.

stopifnot(length(gene_ranks_entrez) == 14834)
stopifnot(all(is.finite(gene_ranks_entrez)))
stopifnot(!is.unsorted(-gene_ranks_entrez))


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
# 6. Run KEGG GSEA
# -----------------------------

gsea_kegg <- gseKEGG(
  geneList = gene_ranks_entrez,
  organism = "mmu",
  minGSSize = 15,
  maxGSSize = 300,
  pvalueCutoff = 1,
  pAdjustMethod = "BH",
  verbose = FALSE
)

df_kegg <- as.data.frame(gsea_kegg@result)


# -----------------------------
# 7. Add core gene counts
# -----------------------------

if (nrow(df_kegg) > 0 && "core_enrichment" %in% colnames(df_kegg)) {
  df_kegg$core_genes <- ifelse(
    is.na(df_kegg$core_enrichment) | df_kegg$core_enrichment == "",
    0,
    str_count(df_kegg$core_enrichment, "/") + 1
  )
}

df_kegg_sig <- df_kegg %>%
  filter(!is.na(p.adjust), p.adjust < 0.05)


# -----------------------------
# 8. Save KEGG GSEA results
# -----------------------------

write.csv(
  df_kegg,
  file.path(gsea_table_dir, "GSEA_KEGG_full.csv"),
  row.names = FALSE
)

write.csv(
  df_kegg_sig,
  file.path(gsea_table_dir, "GSEA_KEGG_significant.csv"),
  row.names = FALSE
)

# Backwards-compatible filename
write.csv(
  df_kegg_sig,
  file.path(gsea_table_dir, "GSEA_KEGG.csv"),
  row.names = FALSE
)


# -----------------------------
# 9. Generate KEGG dot plot
# -----------------------------

if (nrow(df_kegg_sig) > 0) {
  
 df_kegg_plot <- df_kegg_sig %>%
  filter(abs(NES) > 1.5) %>%
  mutate(
    gene_set_key = vapply(
      as.character(ID),
      function(id) paste(
        sort(unique(gsea_kegg@geneSets[[id]])),
        collapse = ";"
      ),
      character(1)
    )
  ) %>%
  arrange(p.adjust, desc(abs(NES)), ID) %>%
  distinct(gene_set_key, .keep_all = TRUE) %>%
  slice_head(n = 10)
  
  if (nrow(df_kegg_plot) > 0) {
    
    df_kegg_plot$Description <- gsub(
      " - Mus musculus \\(mouse\\)",
      "",
      df_kegg_plot$Description
    )
    
    df_kegg_plot$Description <- str_wrap(
      df_kegg_plot$Description,
      width = 40
    )
    
    x_limit <- max(
      abs(df_kegg_plot$NES),
      na.rm = TRUE
    )
    
    x_limit <- ceiling(
      (x_limit + 0.2) * 2
    ) / 2
    
    p_kegg <- ggplot(
      df_kegg_plot,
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
      file.path(gsea_figure_dir, "GSEA_KEGG.png"),
      p_kegg,
      width = 8,
      height = 5,
      dpi = 300
    )
    
  } else {
    
    message("No significant KEGG pathways passed the NES filter for plotting.")
  }
  
} else {
  
  message("No significant KEGG pathways found at p.adjust < 0.05.")
}


# -----------------------------
# 10. Summary
# -----------------------------

message("KEGG GSEA complete.")

message("Input: DABG-filtered, sex-adjusted ranked gene list.")

message(
  "Genes included in ranked Entrez list: ",
  length(gene_ranks_entrez)
)

message(
  "Total KEGG pathways returned: ",
  nrow(df_kegg)
)

message(
  "Significant KEGG pathways: ",
  nrow(df_kegg_sig)
)

message(
  "Positively enriched significant KEGG pathways: ",
  sum(df_kegg_sig$NES > 0)
)

message(
  "Negatively enriched significant KEGG pathways: ",
  sum(df_kegg_sig$NES < 0)
)

# Display significant KEGG enrichment results.

print(
  df_kegg_sig %>%
    select(ID, Description, setSize, NES, pvalue, p.adjust) %>%
    arrange(p.adjust)
)

message(
  "KEGG full results saved as: ",
  file.path(gsea_table_dir, "GSEA_KEGG_full.csv")
)

message(
  "KEGG significant results saved as: ",
  file.path(gsea_table_dir, "GSEA_KEGG_significant.csv")
)
