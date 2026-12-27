# 07E_GSEA_REACTOME.R
#
# Purpose:
# Perform Reactome gene set enrichment analysis using a ranked Entrez gene list
# generated from gene-level limma differential-expression results.
#
# Inputs:
# - results/gsea/gene_ranks_entrez.rds
#
# Outputs:
# - results/gsea/tables/GSEA_REACTOME_full.csv
# - results/gsea/tables/GSEA_REACTOME_significant.csv
# - results/gsea/tables/GSEA_REACTOME.csv
# - results/gsea/figures/GSEA_REACTOME.png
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
# 6. Retrieve MSigDB Reactome gene sets
# -----------------------------

reactome_sets <- msigdbr(
  db_species = "HS",
  species = "Mus musculus",
  collection = "C2",
  subcollection = "CP:REACTOME"
)

reactome_term2gene <- reactome_sets %>%
  dplyr::select(
    gs_name,
    entrez_gene = ncbi_gene
  ) %>%
  dplyr::filter(
    !is.na(entrez_gene)
  ) %>%
  dplyr::distinct()

if (nrow(reactome_term2gene) == 0) {
  stop("No Reactome gene sets were retrieved from msigdbr.")
}

message(
  "MSigDB database version: ",
  paste(unique(reactome_sets$db_version), collapse = ", ")
)


# -----------------------------
# 7. Run Reactome GSEA
# -----------------------------

gsea_reactome <- GSEA(
  geneList = gene_ranks_entrez,
  TERM2GENE = reactome_term2gene,
  minGSSize = 10,
  maxGSSize = 300,
  pvalueCutoff = 1,
  pAdjustMethod = "BH",
  verbose = TRUE
)

df_reactome <- as.data.frame(gsea_reactome@result)


# -----------------------------
# 8. Add core gene counts
# -----------------------------

if (nrow(df_reactome) > 0 && "core_enrichment" %in% colnames(df_reactome)) {
  df_reactome$core_genes <- ifelse(
    is.na(df_reactome$core_enrichment) | df_reactome$core_enrichment == "",
    0,
    str_count(df_reactome$core_enrichment, "/") + 1
  )
}

df_reactome_sig <- df_reactome %>%
  filter(!is.na(p.adjust), p.adjust < 0.05)

# -----------------------------
# 9. Save Reactome GSEA results
# -----------------------------

write.csv(
  df_reactome,
  file.path(gsea_table_dir, "GSEA_REACTOME_full.csv"),
  row.names = FALSE
)

write.csv(
  df_reactome_sig,
  file.path(gsea_table_dir, "GSEA_REACTOME_significant.csv"),
  row.names = FALSE
)

# Backwards-compatible filename
write.csv(
  df_reactome_sig,
  file.path(gsea_table_dir, "GSEA_REACTOME.csv"),
  row.names = FALSE
)

# -----------------------------
# 10. Generate Reactome dot plot
# -----------------------------

if (nrow(df_reactome_sig) > 0) {

  # Select the top 10 significant pathways with distinct gene sets.

  df_reactome_plot <- df_reactome_sig %>%
    mutate(
      gene_set_key = vapply(
        as.character(ID),
        function(id) paste(
          sort(unique(gsea_reactome@geneSets[[id]])),
          collapse = ";"
        ),
        character(1)
      )
    ) %>%
    arrange(p.adjust, desc(abs(NES)), ID) %>%
    distinct(gene_set_key, .keep_all = TRUE) %>%
    slice_head(n = 10)

  if (nrow(df_reactome_plot) > 0) {

    df_reactome_plot$Description <- gsub(
      "REACTOME_",
      "",
      df_reactome_plot$Description
    )

    df_reactome_plot$Description <- gsub(
      "_",
      " ",
      df_reactome_plot$Description
    )

    df_reactome_plot$Description <- str_to_title(
      tolower(df_reactome_plot$Description)
    )
    # Correct scientific abbreviation capitalization.

df_reactome_plot$Description <- gsub(
  "\\bMrna\\b", "mRNA",
  df_reactome_plot$Description
)

df_reactome_plot$Description <- gsub(
  "\\bAtp\\b", "ATP",
  df_reactome_plot$Description
)

df_reactome_plot$Description <- gsub(
  "\\bSlc\\b", "SLC",
  df_reactome_plot$Description
)

    df_reactome_plot$Description <- str_wrap(
      df_reactome_plot$Description,
      width = 40
    )

    # Confirm that all plotted NES values fall within
    # the standardized axis limits.

    stopifnot(all(abs(df_reactome_plot$NES) <= 3))

    p_reactome <- ggplot(
      df_reactome_plot,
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
      file.path(gsea_figure_dir, "GSEA_REACTOME.png"),
      p_reactome,
      width = 8,
      height = 5,
      dpi = 300
    )

  } else {

    message("No significant Reactome pathways available for plotting.")
  }

} else {

  message("No significant Reactome pathways found at p.adjust < 0.05.")
}



# -----------------------------
# 11. Summary
# -----------------------------

message("Reactome GSEA complete.")
message("Genes included in ranked Entrez list: ", length(gene_ranks_entrez))
message("Reactome gene sets retrieved: ", length(unique(reactome_term2gene$gs_name)))
message("Reactome pathways retained after GSEA filtering: ", nrow(df_reactome))
message("Significant Reactome pathways: ", nrow(df_reactome_sig))

message(
  "Reactome full results saved as: ",
  file.path(gsea_table_dir, "GSEA_REACTOME_full.csv")
)

message(
  "Reactome significant results saved as: ",
  file.path(gsea_table_dir, "GSEA_REACTOME_significant.csv")
)

message(
  "Reactome plot saved as: ",
  file.path(gsea_figure_dir, "GSEA_REACTOME.png")
)
