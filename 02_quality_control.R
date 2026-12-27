# 02_Quality_control.R
#
# Purpose:
# Generate quality-control and exploratory transcriptomic visualizations
# from the processed normalized Clariom S Mouse expression matrix.
#
# Inputs:
# - data/processed/expr_sampleinfo_processed.RData
#
# Outputs:
# - results/qc/PCA_plot.png
# - results/qc/PCA_coordinates.csv
# - results/qc/expression_distribution_boxplot.png
# - results/qc/top1000_variable_features_heatmap.png
# - results/qc/top1000_variable_features.csv
#
# R version 4.5.2


# -----------------------------
# 1. Load libraries
# -----------------------------

library(ggplot2)
library(pheatmap)


# -----------------------------
# 2. Load processed data
# -----------------------------

# Load complete normalized expression matrix
# for assessment of expression distributions.

load("data/processed/expr_sampleinfo_processed.RData")

expr_unfiltered <- as.matrix(expr)

# Load DABG-filtered expression matrix
# for PCA and hierarchical clustering.

load("data/processed/expr_sampleinfo_DABG_filtered.RData")

expr <- as.matrix(expr_filtered)
sample_info <- as.data.frame(sample_info)

# Verify matrix dimensions and sample alignment.

stopifnot(nrow(expr_unfiltered) == 22206)
stopifnot(nrow(expr) == 15670)
stopifnot(ncol(expr) == 14)

stopifnot(
  identical(colnames(expr_unfiltered), colnames(expr))
)

stopifnot(
  all(rownames(expr) %in% rownames(expr_unfiltered))
)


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
# 5. Create output directory and plot settings
# -----------------------------

output_dir <- "results/qc"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

annotation_colors <- list(
  Group = c(
    "CTRL" = "#1F4E79",
    "EXP" = "#B22222"
  ),
  Sex = c(
    "F" = "#E69F00",
    "M" = "#0072B2"
  )
)

sample_labels <- paste(
  sample_info$sample_id,
  sample_info$group,
  sample_info$sex,
  sep = "_"
)


# -----------------------------
# 6. Principal component analysis
# -----------------------------

feature_variance <- apply(
  expr,
  1,
  var,
  na.rm = TRUE
)

expr_for_pca <- expr[
  is.finite(feature_variance) & feature_variance > 0,
  ,
  drop = FALSE
]

if (nrow(expr_for_pca) == 0) {
  stop("No features with non-zero variance were available for PCA.")
}

pca <- prcomp(
  t(expr_for_pca),
  center = TRUE,
  scale. = TRUE
)

percent_variance <- (
  pca$sdev^2 / sum(pca$sdev^2)
) * 100

pca_df <- data.frame(
  Sample = sample_info$sample_id,
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2],
  Group = sample_info$group,
  Sex = sample_info$sex
)

write.csv(
  pca_df,
  file.path(output_dir, "PCA_coordinates.csv"),
  row.names = FALSE
)

pca_plot <- ggplot(
  pca_df,
  aes(x = PC1, y = PC2, colour = Group)
) +
  geom_point(
    size = 4.5,
    alpha = 0.95
  ) +
  facet_wrap(~ Sex) +
  scale_colour_manual(
    values = annotation_colors$Group
  ) +
  labs(
    x = paste0(
      "PC1 (",
      round(percent_variance[1], 1),
      "%)"
    ),
    y = paste0(
      "PC2 (",
      round(percent_variance[2], 1),
      "%)"
    )
  ) +
  theme_classic(base_size = 15) +
  theme(
    axis.title = element_text(
      size = 16,
      face = "bold"
    ),
    axis.text = element_text(size = 13),
    strip.text = element_text(
      size = 14,
      face = "bold"
    ),
    legend.title = element_blank()
  )

png(
  file.path(output_dir, "PCA_plot.png"),
  width = 10,
  height = 9,
  units = "in",
  res = 300
)

print(pca_plot)

dev.off()


# -----------------------------
# 7. Expression distribution
# -----------------------------

png(
  file.path(output_dir, "expression_distribution_boxplot.png"),
  width = 11,
  height = 8,
  units = "in",
  res = 300
)

par(mar = c(12, 5, 3, 2))

boxplot(
  expr_unfiltered,
  names = sample_labels,
  col = "grey80",
  border = "grey40",
  las = 2,
  cex.axis = 0.8,
  cex.names = 0.7,
  ylab = "Normalized log2 expression",
  outline = FALSE
)

dev.off()


# -----------------------------
# 8. Top variable features heatmap
# -----------------------------

feature_variance <- apply(
  expr,
  1,
  var,
  na.rm = TRUE
)

valid_variance_features <- names(
  feature_variance[
    is.finite(feature_variance)
  ]
)

if (length(valid_variance_features) < 1000) {
  stop("Fewer than 1,000 features with finite variance were available for clustering.")
}

top_features <- names(
  sort(
    feature_variance[valid_variance_features],
    decreasing = TRUE
  )
)[1:1000]

write.csv(
  data.frame(feature_id = top_features),
  file.path(output_dir, "top1000_variable_features.csv"),
  row.names = FALSE
)

expr_top <- expr[
  top_features,
  ,
  drop = FALSE
]

expr_scaled <- t(
  scale(
    t(expr_top)
  )
)

expr_scaled <- expr_scaled[
  complete.cases(expr_scaled),
  ,
  drop = FALSE
]

if (nrow(expr_scaled) == 0) {
  stop("No features remained after z-score transformation.")
}

expr_scaled[expr_scaled > 2.5] <- 2.5
expr_scaled[expr_scaled < -2.5] <- -2.5

colnames(expr_scaled) <- sample_labels

annotation_df <- data.frame(
  Group = factor(
    sample_info$group,
    levels = c("CTRL", "EXP")
  ),
  Sex = factor(
    sample_info$sex,
    levels = c("F", "M")
  )
)

rownames(annotation_df) <- colnames(expr_scaled)

png(
  file.path(output_dir, "top1000_variable_features_heatmap.png"),
  width = 10,
  height = 9,
  units = "in",
  res = 300
)

pheatmap(
  expr_scaled,
  annotation_col = annotation_df,
  annotation_colors = annotation_colors,
  show_rownames = FALSE,
  show_colnames = FALSE,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  clustering_method = "ward.D2",
  clustering_distance_cols = "euclidean",
  clustering_distance_rows = "euclidean",
  color = colorRampPalette(
    c("#4C72B0", "#F7F7F7", "#C44E52")
  )(100),
  breaks = seq(-2.5, 2.5, length.out = 101),
  border_color = NA
)

dev.off()


# -----------------------------
# 9. Summary
# -----------------------------

message("Quality-control workflow complete.")
message("Samples included: ", ncol(expr))
message("Features included: ", nrow(expr))
message("Features included in PCA: ", nrow(expr_for_pca))
message("Top variable features included in heatmap: ", nrow(expr_scaled))

message(
  "PCA plot saved as: ",
  file.path(output_dir, "PCA_plot.png")
)

message(
  "Expression distribution plot saved as: ",
  file.path(output_dir, "expression_distribution_boxplot.png")
)

message(
  "Top variable feature heatmap saved as: ",
  file.path(output_dir, "top1000_variable_features_heatmap.png")
)
