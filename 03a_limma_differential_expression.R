# 03a_limma_differential_expression.R
#
# Purpose:
# Perform differential expression analysis on normalized log2-transformed
# Clariom S Mouse expression data using limma, testing the effect of
# cannabis smoke exposure while adjusting for fetal sex.
#
# Inputs:
# - data/processed/expr_sampleinfo_processed.RData
#
# Outputs:
# - results/differential_expression/DE_results_full.csv
# - results/differential_expression/DE_results_ranked.csv
# - results/differential_expression/DE_results_significant_FDR0.05_logFC0.5.csv
# - results/differential_expression/design_matrix.csv
# - results/differential_expression/limma_fit.RData
# - results/gsea/gene_ranks_unannotated.rds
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

# Verify DABG-filtered expression matrix dimensions.

stopifnot(nrow(expr) == 15670)
stopifnot(ncol(expr) == 14)
stopifnot(nrow(sample_info) == 14)
stopifnot(!anyDuplicated(rownames(expr)))
stopifnot(!anyDuplicated(sample_info$sample_id))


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

if (anyNA(expr)) {
  stop("Expression matrix contains missing values.")
}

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
# 5. Create output directories
# -----------------------------

de_output_dir <- "results/differential_expression"
gsea_output_dir <- "results/gsea"

dir.create(
  de_output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  gsea_output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# -----------------------------
# 6. Set analysis thresholds
# -----------------------------

FDR_cutoff <- 0.05
logFC_cutoff <- 0.5


# -----------------------------
# 7. Build design matrix
# -----------------------------

# Each sample represents one independent pregnancy/litter.
# Therefore, no dam/litter blocking factor was included.
#
# The primary additive model estimates the overall effect
# of cannabis smoke exposure while adjusting for fetal sex.

design <- model.matrix(
  ~ group + sex,
  data = sample_info
)

stopifnot(qr(design)$rank == ncol(design))

write.csv(
  design,
  file.path(de_output_dir, "design_matrix.csv"),
  row.names = TRUE
)


# -----------------------------
# 8. Fit limma model
# -----------------------------

fit <- lmFit(
  expr,
  design
)

# Since CTRL is the reference level, groupEXP represents EXP - CTRL.
contrast_matrix <- makeContrasts(
  EXP_vs_CTRL = groupEXP,
  levels = design
)

fit2 <- contrasts.fit(
  fit,
  contrast_matrix
)

fit2 <- eBayes(
  fit2
)


# -----------------------------
# 9. Extract differential expression results
# -----------------------------

results_full <- topTable(
  fit2,
  coef = "EXP_vs_CTRL",
  number = Inf,
  sort.by = "none"
)

results_ranked <- topTable(
  fit2,
  coef = "EXP_vs_CTRL",
  number = Inf,
  sort.by = "P"
)

results_sig <- subset(
  results_ranked,
  adj.P.Val < FDR_cutoff & abs(logFC) > logFC_cutoff
)

results_sig$Direction <- ifelse(
  results_sig$logFC > 0,
  "Upregulated in EXP vs CTRL",
  "Downregulated in EXP vs CTRL"
)


# -----------------------------
# 10. Save ranked statistic for GSEA
# -----------------------------

# Positive t-statistics indicate higher expression in EXP relative to CTRL.
# Negative t-statistics indicate lower expression in EXP relative to CTRL.

gene_ranks <- results_full$t
names(gene_ranks) <- rownames(results_full)

gene_ranks <- sort(
  gene_ranks,
  decreasing = TRUE
)

saveRDS(
  gene_ranks,
  file.path(gsea_output_dir, "gene_ranks_unannotated.rds")
)


# -----------------------------
# 11. Save differential expression outputs
# -----------------------------

write.csv(
  results_full,
  file.path(de_output_dir, "DE_results_full.csv"),
  row.names = TRUE
)

write.csv(
  results_ranked,
  file.path(de_output_dir, "DE_results_ranked.csv"),
  row.names = TRUE
)

write.csv(
  results_sig,
  file.path(de_output_dir, "DE_results_significant_FDR0.05_logFC0.5.csv"),
  row.names = TRUE
)

save(
  fit2,
  design,
  contrast_matrix,
  sample_info,
  FDR_cutoff,
  logFC_cutoff,
  file = file.path(de_output_dir, "limma_fit.RData")
)


# -----------------------------
# 12. Summary
# -----------------------------

message("Differential expression analysis complete.")
message("Input: DABG-filtered expression matrix.")
message("Model: additive model (~ group + sex).")
message("Contrast tested: EXP vs CTRL, adjusted for fetal sex.")
message("Samples included: ", ncol(expr))
message("Features tested: ", nrow(expr))
message("FDR cutoff: ", FDR_cutoff)
message("Absolute log2FC cutoff: ", logFC_cutoff)
message("Approximate fold-change cutoff: ",
        round(2^logFC_cutoff, 2), "-fold")
message("Significant features: ", nrow(results_sig))
message("Upregulated features: ", sum(results_sig$logFC > 0))
message("Downregulated features: ", sum(results_sig$logFC < 0))

print(table(sample_info$group, sample_info$sex))
