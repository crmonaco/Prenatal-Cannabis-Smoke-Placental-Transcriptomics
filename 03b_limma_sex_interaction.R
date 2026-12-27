# 03b_limma_sex_interaction.R
#
# Purpose:
# Perform an exploratory sex-by-exposure interaction analysis
# on DABG-filtered, normalized log2-transformed Clariom S Mouse
# expression data using limma to assess whether transcriptional
# responses to cannabis smoke exposure differ by fetal sex.
#
# This is a secondary analysis and is not used for downstream
# pathway enrichment or primary differential expression visualization.
#
# Inputs:
# - data/processed/expr_sampleinfo_DABG_filtered.RData
#
# Outputs:
# - results/differential_expression/DE_results_sex_interaction_full.csv
# - results/differential_expression/design_matrix_interaction.csv
# - results/differential_expression/sex_interaction_summary.txt
#
# R version 4.5.2


# -----------------------------
# 1. Load libraries
# -----------------------------

library(limma) # version 3.66.0


# -----------------------------
# 2. Load processed data
# -----------------------------

load("data/processed/expr_sampleinfo_DABG_filtered.RData")

expr <- as.matrix(expr_filtered)
sample_info <- as.data.frame(sample_info)

stopifnot(nrow(expr) == 15670)
stopifnot(ncol(expr) == 14)
stopifnot(nrow(sample_info) == 14)


# -----------------------------
# 3. Validate inputs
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

if (is.null(rownames(expr)) || is.null(colnames(expr))) {
  stop("Expression matrix must contain both feature IDs and sample IDs.")
}

if (any(!is.finite(expr))) {
  stop("Expression matrix contains non-finite values.")
}

stopifnot(!anyDuplicated(rownames(expr)))
stopifnot(!anyDuplicated(colnames(expr)))
stopifnot(!anyDuplicated(sample_info$sample_id))
stopifnot(!anyDuplicated(sample_info$processed_column))

sample_info$sample_id <- as.character(sample_info$sample_id)
sample_info$processed_column <- as.character(sample_info$processed_column)
sample_info$group <- as.character(sample_info$group)
sample_info$sex <- as.character(sample_info$sex)


# -----------------------------
# 4. Align metadata to expression matrix
# -----------------------------

sample_info <- sample_info[
  match(colnames(expr), sample_info$processed_column),
  ,
  drop = FALSE
]

if (anyNA(sample_info$processed_column)) {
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

if (anyNA(sample_info$group)) {
  stop("Unexpected or missing group labels. Expected CTRL and EXP.")
}

if (anyNA(sample_info$sex)) {
  stop("Unexpected or missing sex labels. Expected F and M.")
}

stopifnot(
  identical(colnames(expr), sample_info$processed_column)
)

print(table(sample_info$group, sample_info$sex))


# -----------------------------
# 5. Create output directory
# -----------------------------

de_output_dir <- "results/differential_expression"

dir.create(
  de_output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# -----------------------------
# 6. Set significance threshold
# -----------------------------

# Interaction effects are assessed using FDR alone,
# without an additional fold-change threshold.

FDR_cutoff <- 0.05


# -----------------------------
# 7. Build interaction design matrix
# -----------------------------

# Each sample represents one independent pregnancy/litter.
# Therefore, no dam/litter blocking factor was included.
#
# Reference levels:
# Sex: F
# Group: CTRL
#
# The interaction coefficient represents the difference
# in exposure-associated expression changes between
# male and female placentae.

design_interaction <- model.matrix(
  ~ sex * group,
  data = sample_info
)

stopifnot(
  qr(design_interaction)$rank == ncol(design_interaction)
)

write.csv(
  design_interaction,
  file.path(de_output_dir, "design_matrix_interaction.csv"),
  row.names = TRUE
)


# -----------------------------
# 8. Fit limma interaction model
# -----------------------------

fit_interaction <- lmFit(
  expr,
  design_interaction
)

fit_interaction <- eBayes(
  fit_interaction
)


# -----------------------------
# 9. Extract interaction results
# -----------------------------

# Interaction coefficient:
# (EXP_M - CTRL_M) - (EXP_F - CTRL_F)
#
# Positive coefficients indicate a more positive exposure
# effect in males relative to females.
#
# Negative coefficients indicate a more negative exposure
# effect in males relative to females.

results_interaction <- topTable(
  fit_interaction,
  coef = "sexM:groupEXP",
  number = Inf,
  adjust.method = "BH",
  sort.by = "P"
)

interaction_sig <- subset(
  results_interaction,
  adj.P.Val < FDR_cutoff
)

stopifnot(nrow(results_interaction) == nrow(expr))


# -----------------------------
# 10. Save complete interaction results
# -----------------------------

write.csv(
  results_interaction,
  file.path(
    de_output_dir,
    "DE_results_sex_interaction_full.csv"
  ),
  row.names = TRUE
)


# -----------------------------
# 11. Generate analysis summary
# -----------------------------

summary_lines <- c(
  "Exploratory sex-by-exposure interaction analysis",
  "------------------------------------------------",
  "Input: DABG-filtered expression matrix",
  "Model: ~ sex * group",
  "Coefficient tested: sexM:groupEXP",
  "Multiple-testing correction: Benjamini-Hochberg",
  paste("Samples included:", ncol(expr)),
  paste("Transcript clusters tested:", nrow(expr)),
  paste("FDR cutoff:", FDR_cutoff),
  paste(
    "Significant interactions (FDR < 0.05):",
    nrow(interaction_sig)
  ),
  paste(
    "Lowest adjusted p-value:",
    min(results_interaction$adj.P.Val)
  ),
  paste(
    "Nominally significant interactions (p < 0.05):",
    sum(results_interaction$P.Value < 0.05)
  ),
  "",
  "Sample distribution by exposure group and fetal sex:",
  capture.output(
    print(table(sample_info$group, sample_info$sex))
  )
)

writeLines(
  summary_lines,
  file.path(de_output_dir, "sex_interaction_summary.txt")
)


# -----------------------------
# 12. Summary
# -----------------------------

cat(paste(summary_lines, collapse = "\n"), "\n")

message("Sex-by-exposure interaction analysis complete.")
