# 06_GSVA_compartment_signature_analysis.R
#
# Purpose:
# Perform gene set variation analysis on DABG-filtered,
# normalized log2-transformed expression data using curated
# murine placental compartment-associated gene sets and test
# exposure-associated differences in GSVA scores while
# adjusting for fetal sex.
#
# Inputs:
# - data/processed/expr_sampleinfo_DABG_filtered.RData
# - results/differential_expression/DE_results_annotated_filtered.csv
#
# Outputs:
# - results/gsva/tables/GSVA_gene_set_coverage.csv
# - results/gsva/tables/GSVA_scores.rds
# - results/gsva/tables/GSVA_scores.csv
# - results/gsva/tables/GSVA_limma_results.csv
# - results/gsva/tables/GSVA_plotting_data.csv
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
library(GSVA)  # version 2.4.7
library(limma) # version 3.66.0
library(tidyr) # version 1.3.2


# -----------------------------
# 3. Create output directory
# -----------------------------

gsva_table_dir <- "results/gsva/tables"

dir.create(
  gsva_table_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# -----------------------------
# 4. Load processed data
# -----------------------------

load("data/processed/expr_sampleinfo_DABG_filtered.RData")

expr <- as.matrix(expr_filtered)
sample_info <- as.data.frame(sample_info)

results_annot <- read.csv(
  "results/differential_expression/DE_results_annotated_filtered.csv",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

stopifnot(nrow(expr) == 15670)
stopifnot(ncol(expr) == 14)
stopifnot(nrow(sample_info) == 14)
stopifnot(nrow(results_annot) == 14975)


# -----------------------------
# 5. Validate inputs
# -----------------------------

required_metadata_columns <- c(
  "sample_id",
  "processed_column",
  "group",
  "sex"
)

missing_metadata_columns <- setdiff(
  required_metadata_columns,
  colnames(sample_info)
)

if (length(missing_metadata_columns) > 0) {
  stop(
    "sample_info is missing required column(s): ",
    paste(missing_metadata_columns, collapse = ", ")
  )
}

required_annotation_columns <- c(
  "PROBEID",
  "SYMBOL",
  "AveExpr"
)

missing_annotation_columns <- setdiff(
  required_annotation_columns,
  colnames(results_annot)
)

if (length(missing_annotation_columns) > 0) {
  stop(
    "Annotated DE results are missing required column(s): ",
    paste(missing_annotation_columns, collapse = ", ")
  )
}

if (is.null(rownames(expr)) || is.null(colnames(expr))) {
  stop("Expression matrix must contain both probe row names and sample column names.")
}

if (anyNA(expr)) {
  stop("Expression matrix contains missing values.")
}


# -----------------------------
# 6. Align metadata to expression matrix
# -----------------------------

sample_info$sample_id <- as.character(sample_info$sample_id)
sample_info$processed_column <- as.character(sample_info$processed_column)
sample_info$group <- as.character(sample_info$group)
sample_info$sex <- as.character(sample_info$sex)

sample_info <- sample_info[
  match(colnames(expr), sample_info$processed_column),
  ,
  drop = FALSE
]

if (any(is.na(sample_info$processed_column))) {
  stop("One or more expression-matrix columns could not be matched to sample metadata.")
}

sample_info$group <- factor(
  sample_info$group,
  levels = c("CTRL", "EXP")
)

sample_info$sex <- factor(
  sample_info$sex,
  levels = c("F", "M")
)

if (any(is.na(sample_info$group))) {
  stop("Unexpected or missing group labels. Expected CTRL and EXP.")
}

if (any(is.na(sample_info$sex))) {
  stop("Unexpected or missing sex labels. Expected F and M.")
}

if (!all(colnames(expr) == sample_info$processed_column)) {
  stop("Expression matrix columns are not aligned with sample metadata.")
}


# -----------------------------
# 7. Prepare gene-level expression matrix
# -----------------------------

probe_map <- results_annot[
  ,
  c(
    "PROBEID",
    "SYMBOL",
    "AveExpr"
  )
]

probe_map <- probe_map[
  !is.na(probe_map$SYMBOL) &
    probe_map$SYMBOL != "" &
    !is.na(probe_map$PROBEID) &
    probe_map$PROBEID %in% rownames(expr),
  ,
  drop = FALSE
]

if (nrow(probe_map) == 0) {
  stop("No annotated probes matched the expression matrix.")
}

# If multiple probes map to the same gene symbol, retain the probe with
# the highest average expression.

probe_map_gene <- probe_map %>%
  group_by(SYMBOL) %>%
  slice_max(
    order_by = AveExpr,
    n = 1,
    with_ties = FALSE
  ) %>%
  ungroup()

expr_selected <- expr[
  probe_map_gene$PROBEID,
  ,
  drop = FALSE
]

rownames(expr_selected) <- probe_map_gene$SYMBOL

expr_matrix <- expr_selected[
  ,
  sample_info$processed_column,
  drop = FALSE
]

if (!all(colnames(expr_matrix) == sample_info$processed_column)) {
  stop("Gene-level expression matrix columns are not aligned with sample metadata.")
}

# Verify gene-level expression matrix dimensions.

stopifnot(nrow(expr_matrix) == 14834)
stopifnot(ncol(expr_matrix) == 14)
stopifnot(!anyDuplicated(rownames(expr_matrix)))
stopifnot(!anyNA(expr_matrix))


# -----------------------------
# 8. Define compartment-associated gene sets
# -----------------------------

labyrinth_genes <- c(
  "Gcm1",
  "Synb",
  "Syna",
  "Dlx3",
  "Epcam",
  "Slc16a3",
  "Msx2",
  "Ovol2"
)

junctional_genes <- c(
  "Tpbpa",
  "Prl3d1",
  "Prl2c2",
  "Prl3b1",
  "Prl7b1",
  "Prl8a8",
  "Pcdh12"
)

gene_sets <- list(
  Labyrinth_Zone = labyrinth_genes,
  Junctional_Zone = junctional_genes
)


# -----------------------------
# 9. Check gene set coverage
# -----------------------------

coverage <- data.frame(
  Signature = names(gene_sets),

  Genes_in_set = sapply(gene_sets, length),

  Genes_detected = sapply(
    gene_sets,
    function(x) length(intersect(x, rownames(expr_matrix)))
  ),

  Coverage = sapply(
    gene_sets,
    function(x) length(intersect(x, rownames(expr_matrix))) /
      length(x)
  ),

  Genes_retained = sapply(
    gene_sets,
    function(x) paste(
      intersect(x, rownames(expr_matrix)),
      collapse = "; "
    )
  ),

  Genes_missing = sapply(
    gene_sets,
    function(x) paste(
      setdiff(x, rownames(expr_matrix)),
      collapse = "; "
    )
  )
)

write.csv(
  coverage,
  file.path(gsva_table_dir, "GSVA_gene_set_coverage.csv"),
  row.names = FALSE
)

print(coverage)

if (any(coverage$Coverage < 1)) {
  warning(
    "One or more compartment-associated genes are absent ",
    "from the filtered gene-level expression matrix."
  )
}

if (any(coverage$Genes_detected < 3)) {
  stop("One or more GSVA gene sets has fewer than 3 detected genes.")
}


# -----------------------------
# 10. Run GSVA
# -----------------------------

params <- gsvaParam(
  exprData = expr_matrix,
  geneSets = gene_sets,
  kcdf = "Gaussian"
)

gsva_scores <- gsva(params)

saveRDS(
  gsva_scores,
  file.path(gsva_table_dir, "GSVA_scores.rds")
)

write.csv(
  gsva_scores,
  file.path(gsva_table_dir, "GSVA_scores.csv")
)


# -----------------------------
# 11. Analyze GSVA scores with limma
# -----------------------------

design <- model.matrix(
  ~ group + sex,
  data = sample_info
)

fit <- lmFit(
  gsva_scores,
  design
)

fit <- eBayes(
  fit
)

gsva_results <- topTable(
  fit,
  coef = "groupEXP",
  number = Inf,
  sort.by = "P"
)

write.csv(
  gsva_results,
  file.path(gsva_table_dir, "GSVA_limma_results.csv"),
  row.names = TRUE
)


# -----------------------------
# 12. Prepare Prism plotting data
# -----------------------------

df_gsva <- as.data.frame(
  t(gsva_scores)
)

df_gsva$Sample <- sample_info$sample_id
df_gsva$Group <- sample_info$group
df_gsva$Sex <- sample_info$sex

df_long <- df_gsva %>%
  pivot_longer(
    cols = c(
      Labyrinth_Zone,
      Junctional_Zone
    ),
    names_to = "Signature",
    values_to = "GSVA_score"
  )

write.csv(
  df_long,
  file.path(gsva_table_dir, "GSVA_plotting_data.csv"),
  row.names = FALSE
)


# -----------------------------
# 13. Summary
# -----------------------------

message("GSVA compartment-associated gene set analysis complete.")

message("Input: DABG-filtered expression matrix.")

message("Transcript clusters retained after DABG filtering: ",
        nrow(expr))

message("Unique gene-level entries used as GSVA input: ",
        nrow(expr_matrix))

message("Gene sets analyzed: ", nrow(gsva_scores))

message("Samples included: ", ncol(gsva_scores))

message(
  "Significant GSVA gene sets at FDR < 0.05: ",
  sum(gsva_results$adj.P.Val < 0.05)
)

# Report gene set coverage.

print(coverage)

# Report exposure-associated GSVA results.

print(gsva_results)

message(
  "GSVA plotting data saved as: ",
  file.path(gsva_table_dir, "GSVA_plotting_data.csv")
)

message(
  "GSVA limma results saved as: ",
  file.path(gsva_table_dir, "GSVA_limma_results.csv")
)
