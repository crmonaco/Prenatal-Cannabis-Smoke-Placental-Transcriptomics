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
  pvalueCutoff = 1,
  pAdjustMethod = "BH",
  verbose = FALSE
)



# -----------------------------
# 7. Simplify redundant GO terms
# -----------------------------

# Retain all GO enrichment results before significance
# filtering and semantic similarity-based simplification.

df_go_full <- as.data.frame(gsea_go@result)

# Retain significant GO terms before simplification.

df_go_sig_unsimplified <- df_go_full %>%
  filter(!is.na(p.adjust), p.adjust < 0.05)

# Create a separate GSEA object containing significant GO terms.

gsea_go_sig <- gsea_go

gsea_go_sig@result <- df_go_sig_unsimplified

# Highly similar significant GO terms are removed at a
# semantic similarity cutoff of 0.7, retaining the term
# with the lowest adjusted p-value.

if (nrow(df_go_sig_unsimplified) > 1) {

  gsea_go_sig <- simplify(
    gsea_go_sig,
    cutoff = 0.7,
    by = "p.adjust",
    select_fun = min
  )
}

df_go_sig <- as.data.frame(gsea_go_sig@result)

# Calculate the number of core enrichment genes.

df_go_sig$core_genes <- ifelse(
  is.na(df_go_sig$core_enrichment) |
    df_go_sig$core_enrichment == "",
  0,
  str_count(df_go_sig$core_enrichment, "/") + 1
)

# -----------------------------
# 8. Save GO GSEA results
# -----------------------------

# All GO enrichment results before simplification.

write.csv(
  df_go_full,
  file.path(gsea_table_dir, "GSEA_GO_full.csv"),
  row.names = FALSE
)

# Significant GO terms before simplification.

write.csv(
  df_go_sig_unsimplified,
  file.path(
    gsea_table_dir,
    "GSEA_GO_significant_unsimplified.csv"
  ),
  row.names = FALSE
)

# Significant GO terms following simplification.

write.csv(
  df_go_sig,
  file.path(gsea_table_dir, "GSEA_GO_significant.csv"),
  row.names = FALSE
)

# Backwards-compatible filename.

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
    mutate(
      gene_set_key = vapply(
        as.character(ID),
        function(id) paste(
          sort(unique(gsea_go@geneSets[[id]])),
          collapse = ";"
        ),
        character(1)
      )
    ) %>%
    arrange(p.adjust, desc(abs(NES)), ID) %>%
    distinct(gene_set_key, .keep_all = TRUE) %>%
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

message("Input: DABG-filtered, sex-adjusted ranked gene list.")

message(
  "Genes included in ranked Entrez list: ",
  length(gene_ranks_entrez)
)

message(
  "Total GO terms returned before simplification: ",
  nrow(df_go_full)
)

message(
  "Significant GO terms before simplification: ",
  nrow(df_go_sig_unsimplified)
)

message(
  "Significant GO terms after simplification: ",
  nrow(df_go_sig)
)

message(
  "Redundant significant GO terms removed: ",
  nrow(df_go_sig_unsimplified) - nrow(df_go_sig)
)

message(
  "Positively enriched significant GO terms: ",
  sum(df_go_sig$NES > 0)
)

message(
  "Negatively enriched significant GO terms: ",
  sum(df_go_sig$NES < 0)
)

# Display significant GO enrichment results.

print(
  df_go_sig %>%
    select(ID, Description, setSize, NES, pvalue, p.adjust) %>%
    arrange(p.adjust)
)

message(
  "GO full results saved as: ",
  file.path(gsea_table_dir, "GSEA_GO_full.csv")
)

message(
  "GO significant results saved as: ",
  file.path(gsea_table_dir, "GSEA_GO_significant.csv")
)
