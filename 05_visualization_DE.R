# 05_visualization_DE.R
#
# Purpose:
# Generate differential-expression visualizations from DABG-filtered,
# annotated gene-level limma results, including a volcano plot and
# a sex-adjusted heatmap of significantly differentially expressed genes.
#
# Inputs:
# - data/processed/expr_sampleinfo_DABG_filtered.RData
# - results/differential_expression/DE_results_gene_level_collapsed.csv
#
# Outputs:
# - results/visualization/volcano_plot.png
# - results/visualization/DE_genes_used_for_heatmap.csv
# - results/visualization/DE_genes_heatmap_sex_adjusted.png
# - results/visualization/DE_genes_heatmap_expression_sex_adjusted.csv
#
# R version 4.5.2


# -----------------------------
# 1. Load libraries
# -----------------------------

library(tidyverse) # version 2.0.0
library(ggrepel)   # version 0.9.7
library(pheatmap)  # version 1.0.13
library(limma)     # version 3.66.0


# -----------------------------
# 2. Load processed data and DE results
# -----------------------------

load("data/processed/expr_sampleinfo_DABG_filtered.RData")

expr <- as.matrix(expr_filtered)
sample_info <- as.data.frame(sample_info)

de_output_dir <- "results/differential_expression"

results_annot <- read.csv(
  file.path(de_output_dir, "DE_results_gene_level_collapsed.csv"),
  check.names = FALSE,
  stringsAsFactors = FALSE
)

stopifnot(nrow(expr) == 15670)
stopifnot(ncol(expr) == 14)
stopifnot(nrow(sample_info) == 14)
stopifnot(nrow(results_annot) == 14834)


# -----------------------------
# 3. Validate inputs
# -----------------------------

required_metadata_columns <- c(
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

required_results_columns <- c(
  "PROBEID",
  "SYMBOL",
  "logFC",
  "P.Value",
  "adj.P.Val"
)

missing_results_columns <- setdiff(
  required_results_columns,
  colnames(results_annot)
)

if (length(missing_results_columns) > 0) {
  stop(
    "DE results file is missing required column(s): ",
    paste(missing_results_columns, collapse = ", ")
  )
}

if (is.null(rownames(expr)) || is.null(colnames(expr))) {
  stop("Expression matrix must contain both probe row names and sample column names.")
}

if (anyNA(expr)) {
  stop("Expression matrix contains missing values.")
}


# -----------------------------
# 4. Align metadata to expression matrix
# -----------------------------

sample_info$processed_column <- as.character(sample_info$processed_column)

sample_info$group <- factor(
  as.character(sample_info$group),
  levels = c("CTRL", "EXP")
)

sample_info$sex <- factor(
  as.character(sample_info$sex),
  levels = c("F", "M")
)

sample_info <- sample_info[
  match(colnames(expr), sample_info$processed_column),
  ,
  drop = FALSE
]

if (any(is.na(sample_info$processed_column))) {
  stop("One or more expression-matrix columns could not be matched to sample metadata.")
}

if (any(is.na(sample_info$group))) {
  stop("Missing or unexpected group labels. Expected CTRL and EXP.")
}

if (any(is.na(sample_info$sex))) {
  stop("Missing or unexpected sex labels. Expected F and M.")
}

if (!all(colnames(expr) == sample_info$processed_column)) {
  stop("Expression matrix columns are not aligned with sample metadata.")
}


# -----------------------------
# 5. Filter DE results
# -----------------------------

results_annot <- results_annot %>%
  filter(
    !is.na(SYMBOL),
    SYMBOL != "",
    !is.na(PROBEID),
    !is.na(logFC),
    !is.na(adj.P.Val)
  ) %>%
  filter(PROBEID %in% rownames(expr))

if (nrow(results_annot) == 0) {
  stop("No differential-expression result probes matched row names in expr.")
}
  
stopifnot(nrow(results_annot) == 14834)
stopifnot(!anyDuplicated(results_annot$PROBEID))
stopifnot(!anyDuplicated(results_annot$SYMBOL))

# -----------------------------
# 6. Create output directory and settings
# -----------------------------

output_dir <- "results/visualization"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

logFC_cutoff <- 0.5
padj_cutoff <- 0.05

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

heatmap_colors <- colorRampPalette(
  c("#2166AC", "white", "#B2182B")
)(100)


# -----------------------------
# 7. Volcano plot
# -----------------------------

results_annot <- results_annot %>%
  mutate(
    adj.P.Val_plot = pmax(
      adj.P.Val,
      .Machine$double.xmin
    ),
    neg_log10_adjP = -log10(adj.P.Val_plot),
   DE_status = case_when(
  adj.P.Val < padj_cutoff &
    logFC > logFC_cutoff ~ "Upregulated",

  adj.P.Val < padj_cutoff &
    logFC < -logFC_cutoff ~ "Downregulated",

  TRUE ~ "Not significant"
)
  )

top_genes <- results_annot %>%
  filter(
    adj.P.Val < padj_cutoff,
    abs(logFC) > logFC_cutoff
  ) %>%
  arrange(adj.P.Val, P.Value) %>%
  slice_head(n = 15) %>%
  mutate(
    label_nudge_x = if_else(
      logFC < 0,
      -0.45,
      0.45
    ),
    label_nudge_y = 0.12
  )

volcano_x_limit <- max(
  3.4,
  ceiling(
    max(abs(results_annot$logFC), na.rm = TRUE) + 0.5
  )
)

volcano_y_limit <- max(
  results_annot$neg_log10_adjP,
  na.rm = TRUE
) + 0.5

fdr_line_y <- -log10(padj_cutoff)

negative_fc_label <- paste0(
  "log[2]~FC == ",
  format(-logFC_cutoff, trim = TRUE)
)

positive_fc_label <- paste0(
  "log[2]~FC == ",
  format(logFC_cutoff, trim = TRUE)
)

fdr_label <- paste0(
  "FDR == ",
  format(padj_cutoff, trim = TRUE)
)

volcano_plot <- ggplot(
  results_annot,
  aes(x = logFC, y = neg_log10_adjP)
) +
  geom_point(
    data = subset(
      results_annot,
      DE_status == "Not significant"
    ),
    color = "grey75",
    alpha = 0.5,
    size = 1.8
  ) +
  geom_point(
    data = subset(
      results_annot,
      DE_status != "Not significant"
    ),
    aes(color = DE_status),
    alpha = 0.85,
    size = 2.2
  ) +
  scale_color_manual(
    values = c(
      "Downregulated" = "#2166AC",
      "Upregulated" = "#B2182B"
    ),
    name = NULL
  ) +
  geom_vline(
    xintercept = c(-logFC_cutoff, logFC_cutoff),
    linetype = "dashed",
    color = "grey55",
    linewidth = 0.6
  ) +
  geom_hline(
    yintercept = fdr_line_y,
    linetype = "dashed",
    color = "grey55",
    linewidth = 0.6
  ) +
  annotate(
    "text",
    x = -logFC_cutoff,
    y = volcano_y_limit - 0.08,
    label = negative_fc_label,
    parse = TRUE,
    hjust = 1.1,
    vjust = 1,
    size = 4,
    color = "grey30"
  ) +
  annotate(
    "text",
    x = logFC_cutoff,
    y = volcano_y_limit - 0.08,
    label = positive_fc_label,
    parse = TRUE,
    hjust = -0.1,
    vjust = 1,
    size = 4,
    color = "grey30"
  ) +
  annotate(
    "text",
    x = volcano_x_limit - 0.08,
    y = fdr_line_y + 0.05,
    label = fdr_label,
    parse = TRUE,
    hjust = 1,
    vjust = 0,
    size = 4,
    color = "grey30"
  ) +
  geom_text_repel(
    data = top_genes,
    aes(label = SYMBOL),
    size = 4.2,
    box.padding = 0.9,
    point.padding = 0.8,
    segment.color = "grey40",
    segment.size = 0.4,
    min.segment.length = 0,
    force = 20,
    force_pull = 0.05,
    nudge_x = top_genes$label_nudge_x,
    nudge_y = top_genes$label_nudge_y,
    max.overlaps = Inf,
    max.iter = 20000,
    seed = 123
  ) +
  coord_cartesian(
    xlim = c(-volcano_x_limit, volcano_x_limit),
    ylim = c(0, volcano_y_limit),
    clip = "off"
  ) +
  theme_classic(base_size = 16) +
  theme(
    axis.title = element_text(size = 18),
    axis.text = element_text(size = 14),
    axis.line = element_line(linewidth = 0.8),
    legend.position = c(0.98, 0.98),
    legend.justification = c(1, 1),
    legend.background = element_blank(),
    legend.key = element_blank(),
    legend.text = element_text(size = 13),
    plot.margin = margin(20, 50, 20, 50)
  ) +
  labs(
    x = expression(log[2] ~ "(fold change, EXP versus CTRL)"),
    y = expression(-log[10] ~ "(adjusted P-value)")
  )

png(
  file.path(output_dir, "volcano_plot.png"),
  width = 8.5,
  height = 7.5,
  units = "in",
  res = 300
)

print(volcano_plot)

dev.off()


# -----------------------------
# 8. Select significant DE genes
# -----------------------------

# Identify all significant differentially expressed genes.

sig_genes_all <- results_annot %>%
  filter(
    adj.P.Val < padj_cutoff,
    abs(logFC) > logFC_cutoff
  ) %>%
  arrange(adj.P.Val, P.Value)

stopifnot(nrow(sig_genes_all) == 43)
stopifnot(sum(sig_genes_all$logFC > 0) == 10)
stopifnot(sum(sig_genes_all$logFC < 0) == 33)

# Include all significant differentially expressed genes
# in the heatmap visualization.

sig_genes <- sig_genes_all

if (anyDuplicated(sig_genes$PROBEID) > 0) {
  stop("Duplicate PROBEID values were found among selected genes.")
}

write.csv(
  sig_genes,
  file.path(output_dir, "DE_genes_used_for_heatmap.csv"),
  row.names = FALSE
)


# -----------------------------
# 9. Sex-adjusted DE gene heatmap
# -----------------------------

# Extract expression values for selected DEGs.

heatmap_matrix <- expr[
  sig_genes$PROBEID,
  ,
  drop = FALSE
]

# Preserve the exposure-group effect while removing
# variation attributable to fetal sex.

exposure_design <- model.matrix(
  ~ group,
  data = sample_info
)

heatmap_matrix_sex_adjusted <- removeBatchEffect(
  heatmap_matrix,
  batch = sample_info$sex,
  design = exposure_design
)

# Row-wise z-score transformation.

heatmap_scaled <- t(
  scale(
    t(heatmap_matrix_sex_adjusted)
  )
)

heatmap_scaled <- heatmap_scaled[
  complete.cases(heatmap_scaled),
  ,
  drop = FALSE
]

stopifnot(nrow(heatmap_scaled) == 43)
stopifnot(ncol(heatmap_scaled) == 14)

if (nrow(heatmap_scaled) == 0) {
  stop("No genes remained after sex adjustment and row-wise z-score scaling.")
}

sig_genes_for_heatmap <- sig_genes[
  match(rownames(heatmap_scaled), sig_genes$PROBEID),
  ,
  drop = FALSE
]

if (any(is.na(sig_genes_for_heatmap$SYMBOL))) {
  stop("Unable to assign gene symbols to one or more heatmap rows.")
}

rownames(heatmap_scaled) <- make.unique(
  sig_genes_for_heatmap$SYMBOL
)

write.csv(
  heatmap_scaled,
  file.path(output_dir, "DE_genes_heatmap_expression_sex_adjusted.csv"),
  row.names = TRUE
)

annotation_col <- data.frame(
  Group = factor(
    sample_info$group,
    levels = c("CTRL", "EXP")
  ),
  Sex = factor(
    sample_info$sex,
    levels = c("F", "M")
  ),
  row.names = colnames(expr)
)

annotation_col <- annotation_col[
  colnames(heatmap_scaled),
  ,
  drop = FALSE
]

if (any(is.na(annotation_col$Group)) ||
    any(is.na(annotation_col$Sex))) {
  stop("Missing group or sex annotation after alignment to heatmap columns.")
}

png(
  file.path(output_dir, "DE_genes_heatmap_sex_adjusted.png"),
  width = 10,
  height = 11,
  units = "in",
  res = 300
)

pheatmap(
  heatmap_scaled,
  annotation_col = annotation_col,
  annotation_colors = annotation_colors,
  show_rownames = TRUE,
  show_colnames = FALSE,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  clustering_distance_rows = "correlation",
  clustering_distance_cols = "correlation",
  clustering_method = "complete",
  color = heatmap_colors,
  border_color = NA,
  fontsize = 10,
  fontsize_row = 8,
  fontsize_col = 8,
  scale = "none",
  breaks = seq(-2, 2, length.out = 101),
  treeheight_row = 60,
  treeheight_col = 40,
  legend = TRUE
)

dev.off()


# -----------------------------
# 10. Summary
# -----------------------------
message("Differential-expression visualization workflow complete.")
message("Input: DABG-filtered expression matrix.")
message("Transcript clusters tested by limma: ", nrow(expr))
message("Genes plotted in volcano plot: ", nrow(results_annot))
message("Total significant DEGs: ", nrow(sig_genes_all))
message("Significant genes included in heatmap: ",
        nrow(heatmap_scaled))
message("Upregulated genes: ", sum(sig_genes_all$logFC > 0))
message("Downregulated genes: ", sum(sig_genes_all$logFC < 0))

message(
  "Volcano plot saved as: ",
  file.path(output_dir, "volcano_plot.png")
)

message(
  "DE gene heatmap saved as: ",
  file.path(output_dir, "DE_genes_heatmap_sex_adjusted.png")
)
