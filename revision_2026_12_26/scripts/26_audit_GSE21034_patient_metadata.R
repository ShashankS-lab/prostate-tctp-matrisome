library(GEOquery)
library(data.table)

cat("Loading GPL10264 metadata...\n")

gse <- getGEO(
  filename = "data/metastatic/GSE21034/GSE21034-GPL10264_series_matrix.txt.gz",
  GSEMatrix = TRUE,
  getGPL = FALSE
)

pd <- as.data.frame(pData(gse))
pd$GSM <- rownames(pd)

cat("\n===== ALL METADATA COLUMN NAMES =====\n")
print(names(pd))

tumor_col <- "tumor type:ch1"

if (!tumor_col %in% names(pd)) {
  stop("Tumor type column not found.")
}

selected <- pd[
  !is.na(pd[[tumor_col]]) &
    pd[[tumor_col]] %in% c("Primary tumor", "Metastasis"),
  ,
  drop = FALSE
]

cat("\n===== SAMPLE COUNTS =====\n")
print(table(selected[[tumor_col]]))

# Identify metadata columns relevant to patient/sample identity and tissue
relevant <- grep(
  "patient|subject|individual|sample id|tumor type|metast|site|tissue|source",
  names(selected),
  ignore.case = TRUE,
  value = TRUE
)

cat("\n===== RELEVANT METADATA FIELDS =====\n")
print(relevant)

audit <- selected[, unique(c("GSM", relevant)), drop = FALSE]

fwrite(
  as.data.table(audit),
  "revision_2026_12_26/audit/GSE21034_primary_metastasis_metadata.csv"
)

metastatic <- selected[
  selected[[tumor_col]] == "Metastasis",
  ,
  drop = FALSE
]

meta_audit <- metastatic[, unique(c("GSM", relevant)), drop = FALSE]

cat("\n===== ALL 19 METASTATIC SAMPLE ANNOTATIONS =====\n")
print(meta_audit, row.names = FALSE)

# Check whether sample identifiers repeat
sample_id_col <- grep(
  "^sample id:ch1$",
  names(metastatic),
  ignore.case = TRUE,
  value = TRUE
)

if (length(sample_id_col) == 1) {
  ids <- trimws(as.character(metastatic[[sample_id_col]]))

  cat("\n===== METASTATIC SAMPLE-ID DUPLICATES =====\n")
  print(sort(table(ids), decreasing = TRUE))

  cat("\nUnique metastatic sample IDs:",
      length(unique(ids)), "\n")
} else {
  cat("\nNo unique sample ID field identified automatically.\n")
}

cat("\n===== AUDIT FILES WRITTEN =====\n")
cat("revision_2026_12_26/audit/GSE21034_primary_metastasis_metadata.csv\n")
cat("Audit complete.\n")
