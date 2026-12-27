# 01b_DABG_expression_filtering.R
#
# Purpose:
# Apply detection-above-background (DABG) filtering to
# SST-RMA-normalized Clariom S Mouse microarray data.
#
# Transcript clusters are retained if DABG p-values are
# <0.05 in at least 50% of samples within at least one
# experimental group.
#
# The complete normalized expression matrix is preserved
# separately to facilitate reproducibility.
#
# Inputs:
# - data/processed/expr_sampleinfo_processed.RData
# - data/processed/GA_affy_DABG_p_values.txt
#
# Outputs:
# - data/processed/DABG_filtering_summary.csv
# - data/processed/expr_sampleinfo_DABG_filtered.RData
#
# R version 4.5.2

# -----------------------------
# 1. Load processed data
# -----------------------------

load("data/processed/expr_sampleinfo_processed.RData")

stopifnot(ncol(expr) == 14)
stopifnot(nrow(sample_info) == 14)
stopifnot(!anyDuplicated(sample_info$sample_id))
stopifnot(!anyDuplicated(rownames(expr)))

stopifnot(
  identical(colnames(expr), sample_info$processed_column)
)

# -----------------------------
# 2. Import DABG values
# -----------------------------

# DABG p-values were generated in TAC and exported
# alongside SST-RMA-normalized expression signals.

dabg_import <- read.delim(
  "data/processed/GA_affy_DABG_p_values.txt",
  header = TRUE,
  sep = "\t",
  skip = 4,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

if (!"ID" %in% colnames(dabg_import)) {
  stop("Transcript cluster ID column not found.")
}

dabg_cols <- grep(
  " Dabg$",
  colnames(dabg_import),
  value = TRUE
)

stopifnot(length(dabg_cols) == ncol(expr))

dabg <- as.matrix(
  dabg_import[, dabg_cols, drop = FALSE]
)

rownames(dabg) <- trimws(as.character(dabg_import$ID))
storage.mode(dabg) <- "numeric"

stopifnot(!anyDuplicated(rownames(dabg)))
stopifnot(!anyNA(dabg))
stopifnot(all(dabg >= 0 & dabg <= 1))

# -----------------------------
# 3. Match transcript clusters
# -----------------------------

if (!all(rownames(expr) %in% rownames(dabg))) {
  stop("Some expression features are missing from the DABG matrix.")
}

dabg <- dabg[rownames(expr), , drop = FALSE]

# -----------------------------
# 4. Match biological samples
# -----------------------------

dabg_sample_id <- sub(
  "_\\(Clariom_S_Mouse\\).*",
  "",
  colnames(dabg)
)

dabg_sample_id <- trimws(dabg_sample_id)

stopifnot(!anyDuplicated(dabg_sample_id))

sample_idx <- match(
  sample_info$sample_id,
  dabg_sample_id
)

if (anyNA(sample_idx)) {
  stop("DABG sample matching failed.")
}

dabg <- dabg[, sample_idx, drop = FALSE]
colnames(dabg) <- colnames(expr)

stopifnot(identical(dimnames(expr), dimnames(dabg)))

# -----------------------------
# 5. Apply DABG filtering
# -----------------------------

dabg_threshold <- 0.05
minimum_fraction <- 0.50

ctrl <- sample_info$group == "CTRL"
exp  <- sample_info$group == "EXP"

stopifnot(sum(ctrl) == 7)
stopifnot(sum(exp) == 7)

minimum_ctrl <- ceiling(sum(ctrl) * minimum_fraction)
minimum_exp  <- ceiling(sum(exp) * minimum_fraction)

# Count samples with detectable expression
# within each experimental group.

detected_ctrl <- rowSums(
  dabg[, ctrl, drop = FALSE] < dabg_threshold
)

detected_exp <- rowSums(
  dabg[, exp, drop = FALSE] < dabg_threshold
)

# Retain features detected in at least 50%
# of samples within either group.

keep <- (detected_ctrl >= minimum_ctrl) |
  (detected_exp >= minimum_exp)

expr_filtered <- expr[keep, , drop = FALSE]

stopifnot(nrow(expr_filtered) > 0)
stopifnot(ncol(expr_filtered) == ncol(expr))

# -----------------------------
# 6. Save outputs
# -----------------------------

filter_summary <- data.frame(
  ID = rownames(expr),
  detected_CTRL = detected_ctrl,
  detected_EXP = detected_exp,
  retained = keep
)

write.csv(
  filter_summary,
  "data/processed/DABG_filtering_summary.csv",
  row.names = FALSE
)

save(
  expr_filtered,
  sample_info,
  file = "data/processed/expr_sampleinfo_DABG_filtered.RData"
)

# -----------------------------
# 7. Summary
# -----------------------------

message("DABG filtering complete.")
message("Original features: ", nrow(expr))
message("Retained features: ", nrow(expr_filtered))
message("Excluded features: ", sum(!keep))
message("Biological samples: ", ncol(expr_filtered))

message(
  "Percentage retained: ",
  round(100 * mean(keep), 2),
  "%"
)

print(table(sample_info$group, sample_info$sex))
