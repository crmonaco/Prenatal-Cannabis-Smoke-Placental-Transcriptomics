# 04_annotation.R
#
# Purpose:
# Annotate limma differential-expression results with gene symbols,
# gene names, and Entrez IDs, then generate filtered and gene-level
# collapsed result tables for downstream analyses and visualization.
#
# Inputs:
# - results/differential_expression/DE_results_full.csv
#
# Outputs:
# - results/differential_expression/DE_results_annotated_full.csv
# - results/differential_expression/DE_results_annotated_filtered.csv
# - results/differential_expression/DE_results_gene_level_collapsed.csv
#
# R version 4.5.2


# -----------------------------
# 1. Load libraries
# -----------------------------

library(AnnotationDbi) # version 1.72.0
library(clariomsmousetranscriptcluster.db) # version 8.8.0
library(dplyr) # version 1.2.0


# -----------------------------
# 2. Load differential-expression results
# -----------------------------

de_output_dir <- "results/differential_expression"

results <- read.csv(
  file.path(de_output_dir, "DE_results_full.csv"),
  row.names = 1
)

results$PROBEID <- rownames(results)


# -----------------------------
# 3. Validate input
# -----------------------------

required_columns <- c(
  "PROBEID",
  "logFC",
  "AveExpr",
  "t",
  "P.Value",
  "adj.P.Val",
  "B"
)

missing_columns <- setdiff(
  required_columns,
  colnames(results)
)

if (length(missing_columns) > 0) {
  stop(
    "DE results are missing required column(s): ",
    paste(missing_columns, collapse = ", ")
  )
}

if (anyDuplicated(results$PROBEID) > 0) {
  stop("Duplicate PROBEID values were detected in the differential-expression results.")
}


# -----------------------------
# 4. Retrieve probe annotations
# -----------------------------

annot <- AnnotationDbi::select(
  clariomsmousetranscriptcluster.db,
  keys = results$PROBEID,
  keytype = "PROBEID",
  columns = c(
    "SYMBOL",
    "GENENAME",
    "ENTREZID"
  )
)

# Keep one annotation row per probe.
annot <- annot[
  !duplicated(annot$PROBEID),
  ,
  drop = FALSE
]


# -----------------------------
# 5. Match annotations to DE results
# -----------------------------

annot_matched <- annot[
  match(results$PROBEID, annot$PROBEID),
  ,
  drop = FALSE
]

results_annot <- cbind(
  results,
  annot_matched[, c("SYMBOL", "GENENAME", "ENTREZID")]
)

results_annot <- results_annot[
  ,
  c(
    "PROBEID",
    "SYMBOL",
    "GENENAME",
    "ENTREZID",
    "logFC",
    "AveExpr",
    "t",
    "P.Value",
    "adj.P.Val",
    "B"
  )
]


# -----------------------------
# 6. Remove unannotated probes
# -----------------------------

results_annot_filtered <- results_annot[
  !is.na(results_annot$SYMBOL) &
    results_annot$SYMBOL != "",
  ,
  drop = FALSE
]


# -----------------------------
# 7. Collapse probes to gene level
# -----------------------------

# When multiple transcript clusters map to the same gene symbol,
# retain the transcript cluster with the highest average
# normalized log2 expression across samples.

results_collapsed <- results_annot_filtered %>%
  group_by(SYMBOL) %>%
  slice_max(
    order_by = AveExpr,
    n = 1,
    with_ties = FALSE
  ) %>%
  ungroup()

# -----------------------------
# 8. Save outputs
# -----------------------------

write.csv(
  results_annot,
  file.path(de_output_dir, "DE_results_annotated_full.csv"),
  row.names = FALSE
)

write.csv(
  results_annot_filtered,
  file.path(de_output_dir, "DE_results_annotated_filtered.csv"),
  row.names = FALSE
)

write.csv(
  results_collapsed,
  file.path(de_output_dir, "DE_results_gene_level_collapsed.csv"),
  row.names = FALSE
)


# -----------------------------
# 9. Summary
# -----------------------------

message("Annotation workflow complete.")

message("Total DABG-filtered transcript clusters tested: ",
        nrow(results_annot))

message("Transcript clusters annotated with gene symbols: ",
        nrow(results_annot_filtered))

message("Unannotated transcript clusters: ",
        nrow(results_annot) - nrow(results_annot_filtered))

message("Percentage annotated: ",
        round(100 * nrow(results_annot_filtered) /
                nrow(results_annot), 2), "%")

message("Unique gene-level entries after collapsing: ",
        nrow(results_collapsed))

# Significant transcript clusters before collapsing

sig_annot <- subset(
  results_annot,
  adj.P.Val < 0.05 & abs(logFC) > 0.5
)

# Significant genes after collapsing

sig_collapsed <- subset(
  results_collapsed,
  adj.P.Val < 0.05 & abs(logFC) > 0.5
)

message("Significant transcript clusters before collapsing: ",
        nrow(sig_annot))

message("Significant genes after collapsing: ",
        nrow(sig_collapsed))

message("Upregulated genes after collapsing: ",
        sum(sig_collapsed$logFC > 0))

message("Downregulated genes after collapsing: ",
        sum(sig_collapsed$logFC < 0))

# Check whether any significant transcript clusters
# were excluded during annotation or collapsing.

lost_sig <- sig_annot[
  !sig_annot$PROBEID %in% sig_collapsed$PROBEID,
  ,
  drop = FALSE
]

message("Significant transcript clusters excluded during annotation or collapsing: ",
        nrow(lost_sig))

print(lost_sig[, c("PROBEID", "SYMBOL", "logFC", "adj.P.Val")])

message(
  "Annotated full results saved as: ",
  file.path(de_output_dir, "DE_results_annotated_full.csv")
)

message(
  "Gene-level collapsed results saved as: ",
  file.path(de_output_dir, "DE_results_gene_level_collapsed.csv")
)
