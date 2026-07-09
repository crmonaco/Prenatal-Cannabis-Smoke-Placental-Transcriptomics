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

# When multiple probes map to the same gene symbol, retain the probe with
# the largest absolute log2 fold change.

results_collapsed <- results_annot_filtered %>%
  group_by(SYMBOL) %>%
  slice_max(
    order_by = abs(logFC),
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
message("Total probes tested: ", nrow(results_annot))
message("Annotated probes retained: ", nrow(results_annot_filtered))
message("Unique gene-level entries after collapsing: ", nrow(results_collapsed))
message(
  "Annotated full results saved as: ",
  file.path(de_output_dir, "DE_results_annotated_full.csv")
)
message(
  "Gene-level collapsed results saved as: ",
  file.path(de_output_dir, "DE_results_gene_level_collapsed.csv")
)
