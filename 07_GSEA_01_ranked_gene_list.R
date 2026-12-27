# 07A_build_gene_ranks.R
#
# Purpose:
# Build a ranked Entrez gene list for downstream gene set enrichment analysis
# using gene-level limma differential-expression results.
#
# Inputs:
# - results/differential_expression/DE_results_gene_level_collapsed.csv
#
# Outputs:
# - results/gsea/gene_ranks_entrez.rds
# - results/gsea/gene_ranks_entrez.csv
#
# R version 4.5.2


# -----------------------------
# 1. Set seed
# -----------------------------

set.seed(123)


# -----------------------------
# 2. Load libraries
# -----------------------------

library(dplyr) # version 1.2.0


# -----------------------------
# 3. Load gene-level DE results
# -----------------------------

de_output_dir <- "results/differential_expression"
gsea_output_dir <- "results/gsea"

results_collapsed <- read.csv(
  file.path(de_output_dir, "DE_results_gene_level_collapsed.csv"),
  stringsAsFactors = FALSE,
  check.names = FALSE
)


# -----------------------------
# 4. Validate input
# -----------------------------

required_columns <- c(
  "SYMBOL",
  "ENTREZID",
  "t"
)

missing_columns <- setdiff(
  required_columns,
  colnames(results_collapsed)
)

if (length(missing_columns) > 0) {
  stop(
    "Gene-level DE results are missing required column(s): ",
    paste(missing_columns, collapse = ", ")
  )
}

if (nrow(results_collapsed) == 0) {
  stop("Gene-level DE results file is empty.")
}

# Verify that the updated DABG-filtered gene-level results
# are being used.

stopifnot(nrow(results_collapsed) == 14834)
stopifnot(!anyDuplicated(results_collapsed$SYMBOL))
stopifnot(is.numeric(results_collapsed$t))

# -----------------------------
# 5. Filter genes with valid rank information
# -----------------------------

results_filtered <- results_collapsed %>%
  mutate(
    ENTREZID = trimws(as.character(ENTREZID))
  ) %>%
  filter(
    !is.na(ENTREZID),
    ENTREZID != "",
    is.finite(t)
  )

if (nrow(results_filtered) == 0) {
  stop("No genes with valid Entrez IDs and moderated t-statistics were retained.")
}

# Check whether multiple gene symbols map to the same Entrez ID.

duplicate_entrez <- results_filtered %>%
  group_by(ENTREZID) %>%
  filter(n() > 1) %>%
  ungroup() %>%
  arrange(ENTREZID)

print(duplicate_entrez)

message(
  "Number of duplicate Entrez entries: ",
  sum(duplicated(results_filtered$ENTREZID))
)

# -----------------------------
# 6. Build ranked Entrez gene list
# -----------------------------

# If multiple rows map to the same Entrez ID, retain the row with the
# strongest absolute moderated t-statistic.

df_rank <- results_filtered %>%
  group_by(ENTREZID) %>%
  slice_max(
    order_by = abs(t),
    n = 1,
    with_ties = FALSE
  ) %>%
  ungroup()

gene_ranks_entrez <- df_rank$t
names(gene_ranks_entrez) <- as.character(df_rank$ENTREZID)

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
  stop("The final ranked Entrez gene list is empty.")
}

if (any(is.na(names(gene_ranks_entrez)))) {
  stop("The final ranked Entrez gene list contains missing Entrez IDs.")
}

if (anyDuplicated(names(gene_ranks_entrez)) > 0) {
  stop("The final ranked Entrez gene list contains duplicated Entrez IDs.")
}


# -----------------------------
# 7. Save outputs
# -----------------------------

dir.create(
  gsea_output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

saveRDS(
  gene_ranks_entrez,
  file.path(gsea_output_dir, "gene_ranks_entrez.rds")
)

write.csv(
  data.frame(
    ENTREZID = names(gene_ranks_entrez),
    rank_statistic = as.numeric(gene_ranks_entrez)
  ),
  file.path(gsea_output_dir, "gene_ranks_entrez.csv"),
  row.names = FALSE
)


# -----------------------------
# 8. Summary
# -----------------------------

message("Ranked Entrez gene list built successfully.")

message("Input: DABG-filtered, sex-adjusted limma results.")

message(
  "Input gene-level rows: ",
  nrow(results_collapsed)
)

message(
  "Rows retained with valid Entrez IDs and t-statistics: ",
  nrow(results_filtered)
)

message(
  "Rows excluded due to missing Entrez IDs or invalid statistics: ",
  nrow(results_collapsed) - nrow(results_filtered)
)

message(
  "Duplicate Entrez entries removed: ",
  nrow(results_filtered) - length(gene_ranks_entrez)
)

message(
  "Unique Entrez genes in ranked list: ",
  length(gene_ranks_entrez)
)

message(
  "Positive moderated t-statistics: ",
  sum(gene_ranks_entrez > 0)
)

message(
  "Negative moderated t-statistics: ",
  sum(gene_ranks_entrez < 0)
)

message(
  "Zero moderated t-statistics: ",
  sum(gene_ranks_entrez == 0)
)

message(
  "Tied ranking statistics: ",
  sum(duplicated(gene_ranks_entrez))
)

message(
  "Ranked Entrez RDS saved as: ",
  file.path(gsea_output_dir, "gene_ranks_entrez.rds")
)

message(
  "Ranked Entrez CSV saved as: ",
  file.path(gsea_output_dir, "gene_ranks_entrez.csv")
)
