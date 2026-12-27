# 01a_preprocess_expression_data.R
#
# Purpose:
# Import normalized Clariom S Mouse expression data and GEO-style sample metadata,
# align metadata to expression columns, create clean analysis variables,
# and save the complete unfiltered expression matrix for downstream analysis.
#
# DABG-based low-expression filtering is performed separately in
# 01b_DABG_expression_filtering.R.
#
# R version 4.5.2

# -----------------------------
# 1. Load expression matrix
# -----------------------------

expr_import <- read.csv(
  "data/processed/GA_affy_GEO_submission_processed_data.csv",
  header = TRUE,
  skip = 7,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

id_col <- intersect(c("ID", "ID_REF"), colnames(expr_import))

if (length(id_col) != 1) {
  stop("Could not identify expression matrix ID column. Expected one column named 'ID' or 'ID_REF'.")
}

expr_import <- expr_import[
  !is.na(expr_import[[id_col]]) &
    trimws(as.character(expr_import[[id_col]])) != "",
  ,
  drop = FALSE
]

rownames(expr_import) <- trimws(as.character(expr_import[[id_col]]))

expr <- as.matrix(expr_import[, setdiff(colnames(expr_import), id_col), drop = FALSE])

suppressWarnings(storage.mode(expr) <- "numeric")

if (is.null(rownames(expr)) || is.null(colnames(expr))) {
  stop("Expression matrix must contain both probe IDs and sample IDs.")
}

if (anyDuplicated(rownames(expr)) > 0) {
  duplicated_probes <- unique(rownames(expr)[duplicated(rownames(expr))])
  
  stop(
    "Duplicate probe IDs detected. Examples: ",
    paste(head(duplicated_probes, 10), collapse = ", ")
  )
}

if (anyNA(expr)) {
  missing_value_locations <- which(is.na(expr), arr.ind = TRUE)
  
  stop(
    "Missing or non-numeric expression values detected. First affected location: ",
    "probe = ", rownames(expr)[missing_value_locations[1, "row"]],
    ", sample = ", colnames(expr)[missing_value_locations[1, "col"]]
  )
}

if (ncol(expr) == 0) stop("No sample columns were detected in the expression matrix.")
if (nrow(expr) == 0) stop("No probe rows were detected in the expression matrix.")

# -----------------------------
# 2. Load metadata
# -----------------------------

metadata_lines <- readLines("metadata/metadata_file.csv", warn = FALSE)

sample_header_row <- grep("^Sample name,", metadata_lines)

if (length(sample_header_row) == 0) {
  stop("Could not find sample metadata header row starting with 'Sample name,'.")
}

metadata <- read.csv(
  text = paste(metadata_lines[sample_header_row:length(metadata_lines)], collapse = "\n"),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

metadata <- metadata[rowSums(metadata != "") > 0, , drop = FALSE]

metadata <- metadata[
  !is.na(metadata[["Sample name"]]) &
    metadata[["Sample name"]] != "",
  ,
  drop = FALSE
]

sample_info <- data.frame(
  sample_id = metadata[["Sample name"]],
  title = metadata[["title"]],
  raw_file = metadata[["CEL file"]],
  source_name = metadata[["source name"]],
  organism = metadata[["organism"]],
  tissue = metadata[["characteristics: tissue"]],
  treatment = metadata[["characteristics: treatment"]],
  sex_full = metadata[["characteristics: sex"]],
  strain = metadata[["characteristics: strain"]],
  developmental_stage = metadata[["characteristics: developmental stage"]],
  molecule = metadata[["molecule"]],
  label = metadata[["label"]],
  description = metadata[["description"]],
  platform = metadata[["chip name or GEO platform id"]],
  stringsAsFactors = FALSE
)

if (nrow(sample_info) == 0) {
  stop("No sample metadata rows were retained after import.")
}

# -----------------------------
# 3. Match metadata to expression samples
# -----------------------------

expr_sample_id <- sub("_\\(Clariom_S_Mouse\\).*", "", colnames(expr))
expr_sample_id <- trimws(expr_sample_id)
sample_info$sample_id <- trimws(sample_info$sample_id)

match_idx <- match(expr_sample_id, sample_info$sample_id)

if (any(is.na(match_idx))) {
  cat("\nUNMATCHED EXPRESSION SAMPLE IDs:\n")
  print(expr_sample_id[is.na(match_idx)])
  
  cat("\nAVAILABLE METADATA SAMPLE IDs:\n")
  print(sample_info$sample_id)
  
  stop("Metadata matching failed. Check expression column names and metadata sample names.")
}

sample_info <- sample_info[match_idx, , drop = FALSE]
sample_info$processed_column <- colnames(expr)

if (!all(expr_sample_id == sample_info$sample_id)) {
  stop("Expression sample IDs do not match metadata sample IDs after alignment.")
}

# -----------------------------
# 4. Create analysis variables
# -----------------------------

sample_info$treatment <- trimws(as.character(sample_info$treatment))

expected_treatments <- c("control", "cannabis smoke exposure")

if (!all(sample_info$treatment %in% expected_treatments)) {
  cat("\nUNEXPECTED TREATMENT VALUES:\n")
  print(unique(sample_info$treatment))
  
  stop("Unexpected treatment value found. Expected 'control' or 'cannabis smoke exposure'.")
}

sample_info$group <- ifelse(sample_info$treatment == "control", "CTRL", "EXP")

sample_info$sex_full <- trimws(as.character(sample_info$sex_full))

expected_sexes <- c("female", "male")

if (!all(sample_info$sex_full %in% expected_sexes)) {
  cat("\nUNEXPECTED SEX VALUES:\n")
  print(unique(sample_info$sex_full))
  
  stop("Unexpected sex value found. Expected 'female' or 'male'.")
}

sample_info$sex <- ifelse(sample_info$sex_full == "female", "F", "M")

sample_info$group <- factor(sample_info$group, levels = c("CTRL", "EXP"))
sample_info$sex <- factor(sample_info$sex, levels = c("F", "M"))

# -----------------------------
# 5. Create GEO-style characteristics fields
# -----------------------------

sample_info$characteristics_ch1.1 <- paste0("tissue: ", sample_info$tissue)
sample_info$characteristics_ch1.2 <- paste0("organism: ", sample_info$organism)
sample_info$characteristics_ch1.3 <- paste0("group: ", sample_info$group)
sample_info$characteristics_ch1.4 <- paste0("treatment: ", sample_info$treatment)
sample_info$characteristics_ch1.5 <- paste0("sex: ", sample_info$sex_full)
sample_info$characteristics_ch1.6 <- paste0("strain: ", sample_info$strain)
sample_info$characteristics_ch1.7 <- paste0("developmental stage: ", sample_info$developmental_stage)

sample_info <- sample_info[
  ,
  c(
    "sample_id",
    "title",
    "raw_file",
    "processed_column",
    "group",
    "treatment",
    "sex",
    "sex_full",
    "source_name",
    "organism",
    "tissue",
    "strain",
    "developmental_stage",
    "molecule",
    "label",
    "description",
    "platform",
    "characteristics_ch1.1",
    "characteristics_ch1.2",
    "characteristics_ch1.3",
    "characteristics_ch1.4",
    "characteristics_ch1.5",
    "characteristics_ch1.6",
    "characteristics_ch1.7"
  )
]

# -----------------------------
# 6. Save outputs
# -----------------------------

dir.create("metadata", recursive = TRUE, showWarnings = FALSE)
dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)

write.csv(
  sample_info,
  "metadata/sample_metadata_for_GEO.csv",
  row.names = FALSE
)

write.table(
  sample_info,
  "metadata/sample_metadata_for_GEO.txt",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

save(
  expr,
  sample_info,
  file = "data/processed/expr_sampleinfo_processed.RData"
)

# -----------------------------
# 7. Summary
# -----------------------------

message("Preprocessing complete.")
message("Expression matrix dimensions: ", nrow(expr), " features x ", ncol(expr), " samples.")
message("Metadata rows matched: ", nrow(sample_info))
message("Control samples: ", sum(sample_info$group == "CTRL"))
message("Exposed samples: ", sum(sample_info$group == "EXP"))
message("Female samples: ", sum(sample_info$sex == "F"))
message("Male samples: ", sum(sample_info$sex == "M"))
