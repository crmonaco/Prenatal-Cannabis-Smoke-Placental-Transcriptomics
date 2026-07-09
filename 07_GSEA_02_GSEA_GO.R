# 07B_GSEA_GO.R
#
# Purpose:
# Perform Gene Ontology Biological Process gene set enrichment analysis
# using a ranked Entrez gene list generated from gene-level limma results.
#
# Inputs:
# - results/gsea/gene_ranks_entrez.rds
#
# Outputs:
# - results/gsea/tables/GSEA_GO_full.csv
# - results/gsea/tables/GSEA_GO_significant.csv
# - results/gsea/tables/GSEA_GO.csv
# - results/gsea/figures/GSEA_GO.png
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
library(org.Mm.eg.db)    # version 3.22.0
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
# 6. Run GO Biological Process GSEA
# -----------------------------

gsea_go <- gseGO(
  geneList = gene_ranks_entrez,
  OrgDb = org.Mm.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  minGSSize = 15,
  maxGSSize = 200,
  pvalueCutoff = 0.05,
  pAdjustMethod = "BH",
  verbose = FALSE
)


# -----------------------------
# 7. Simplify redundant GO terms
# -----------------------------

# Highly similar GO terms are removed at a semantic similarity cutoff of 0.7,
# retaining the term with the lowest adjusted p-value.

gsea_go <- simplify(
  gsea_go,
  cutoff = 0.7,
  by = "p.adjust",
  select_fun = min
)

df_go <- as.data.frame(gsea_go@result)

if (nrow(df_go) > 0 && "core_enrichment" %in% colnames(df_go)) {
  df_go$core_genes <- ifelse(
    is.na(df_go$core_enrichment) | df_go$core_enrichment == "",
    0,
    str_count(df_go$core_enrichment, "/") + 1
  )
}

df_go_sig <- df_go %>%
  filter(p.adjust < 0.05)


# -----------------------------
# 8. Save GO GSEA results
# -----------------------------

write.csv(
  df_go,
  file.path(gsea_table_dir, "GSEA_GO_full.csv"),
  row.names = FALSE
)

write.csv(
  df_go_sig,
  file.path(gsea_table_dir, "GSEA_GO_significant.csv"),
  row.names = FALSE
)

# Backwards-compatible filename
write.csv(
  df_go_sig,
  file.path(gsea_table_dir, "GSEA_GO.csv"),
  row.names = FALSE
)


# -----------------------------
# 9. Generate GO dot plot
# -----------------------------

if (nrow(df_go_sig) > 0) {
  
  df_go_plot <- df_go_sig %>%
    filter(abs(NES) > 1.5) %>%
    arrange(p.adjust, desc(abs(NES))) %>%
    slice_head(n = 10)
  
  if (nrow(df_go_plot) > 0) {
    
    df_go_plot$Description <- str_wrap(
      df_go_plot$Description,
      width = 40
    )
    
    x_limit <- max(
      abs(df_go_plot$NES),
      na.rm = TRUE
    )
    
    x_limit <- ceiling(
      (x_limit + 0.2) * 2
    ) / 2
    
    p_go <- ggplot(
      df_go_plot,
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
        limits = c(-x_limit, x_limit),
        breaks = seq(-x_limit, x_limit, by = 1)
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
      theme_classic(base_size = 14) +
      theme(
        axis.text.y = element_text(size = 12),
        axis.text.x = element_text(size = 12),
        axis.title.x = element_text(size = 14),
        legend.title = element_text(size = 12),
        legend.text = element_text(size = 11)
      )
    
    ggsave(
      file.path(gsea_figure_dir, "GSEA_GO.png"),
      p_go,
      width = 8,
      height = 5,
      dpi = 300
    )
    
  } else {
    
    message("No significant GO terms passed the NES filter for plotting.")
  }
  
} else {
  
  message("No significant GO terms found at p.adjust < 0.05.")
}


# -----------------------------
# 10. Summary
# -----------------------------

message("GO GSEA complete.")
message("Genes included in ranked Entrez list: ", length(gene_ranks_entrez))
message("GO terms retained after GSEA and simplification: ", nrow(df_go))
message("Significant GO terms: ", nrow(df_go_sig))

message(
  "GO full results saved as: ",
  file.path(gsea_table_dir, "GSEA_GO_full.csv")
)

message(
  "GO significant results saved as: ",
  file.path(gsea_table_dir, "GSEA_GO_significant.csv")
)

message(
  "GO plot saved as: ",
  file.path(gsea_figure_dir, "GSEA_GO.png")
)
