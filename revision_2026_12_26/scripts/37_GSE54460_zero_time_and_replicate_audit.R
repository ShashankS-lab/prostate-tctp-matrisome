
base <- "revision_2026_12_26/external_validation/GSE54460"

f <- file.path(
  base, "raw",
  "GSE54460_FPKM-genes-TopHat2-106samples-12-4-13.txt.gz"
)

raw <- read.delim(
  gzfile(f),
  header = FALSE,
  check.names = FALSE,
  stringsAsFactors = FALSE,
  quote = "",
  fill = TRUE
)

library_id <- as.character(unlist(raw[1, 3:108]))
patient_id <- as.character(unlist(raw[2, 3:108]))

fields <- c(
  "Months to BCR", "Months total F/U", "BCR",
  "tgleason", "age", "pstage", "prepsa",
  "stage", "Gleason Score", "Surg Margins"
)

meta <- data.frame(
  library_id = library_id,
  patient_id = patient_id,
  stringsAsFactors = FALSE
)

for (field in fields) {
  idx <- which(trimws(as.character(raw[[1]])) == field)
  meta[[field]] <- as.character(unlist(raw[idx, 3:108]))
}

meta$`Months to BCR` <- suppressWarnings(as.numeric(meta$`Months to BCR`))
meta$`Months total F/U` <- suppressWarnings(as.numeric(meta$`Months total F/U`))
meta$BCR <- suppressWarnings(as.numeric(meta$BCR))

cat("=== ALL BCR-POSITIVE ZERO-TIME LIBRARIES ===\n")

zero <- meta[
  meta$BCR == 1 & meta$`Months to BCR` == 0,
  ,
  drop = FALSE
]

print(zero, row.names = FALSE)

cat("\nUnique patients with zero-month BCR:",
    length(unique(zero$patient_id)), "\n")

cat("\n=== UTPC034 REPEATED LIBRARIES ===\n")

print(
  meta[meta$patient_id == "UTPC034", ],
  row.names = FALSE
)

cat("\n=== ALL REPEATED-PATIENT CLINICAL RECORDS ===\n")

repeated <- meta[
  duplicated(meta$patient_id) |
    duplicated(meta$patient_id, fromLast = TRUE),
]

print(repeated[order(repeated$patient_id), ], row.names = FALSE)

write.csv(
  zero,
  file.path(base, "audit", "GSE54460_zero_month_BCR_libraries.csv"),
  row.names = FALSE
)

write.csv(
  repeated,
  file.path(base, "audit", "GSE54460_repeated_patient_clinical_records.csv"),
  row.names = FALSE
)

cat("\nAudit files saved.\n")
