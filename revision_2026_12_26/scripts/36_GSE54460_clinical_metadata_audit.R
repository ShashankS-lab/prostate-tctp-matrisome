suppressPackageStartupMessages({
  library(dplyr)
})

base <- "revision_2026_12_26/external_validation/GSE54460"

f <- file.path(
  base, "raw",
  "GSE54460_FPKM-genes-TopHat2-106samples-12-4-13.txt.gz"
)

outdir <- file.path(base, "audit")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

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
  "Months to BCR",
  "Months total F/U",
  "BCR",
  "tgleason",
  "age",
  "pstage",
  "prepsa",
  "race",
  "stage",
  "Gleason Score",
  "Surg Margins"
)

metadata <- data.frame(
  library_id = library_id,
  patient_id = patient_id,
  stringsAsFactors = FALSE
)

for (field in fields) {
  idx <- which(trimws(as.character(raw[[1]])) == field)

  if (length(idx) != 1) {
    stop(paste("Expected exactly one metadata row for:", field))
  }

  metadata[[field]] <- as.character(unlist(raw[idx, 3:108]))
}

# Clean missing-value representations
for (field in fields) {
  metadata[[field]][
    is.na(metadata[[field]]) |
      trimws(metadata[[field]]) %in% c("", "NA", "NaN")
  ] <- NA
}

# Convert numerical fields
numeric_fields <- c(
  "Months to BCR", "Months total F/U",
  "BCR", "tgleason", "age", "prepsa"
)

for (field in numeric_fields) {
  metadata[[field]] <- suppressWarnings(
    as.numeric(metadata[[field]])
  )
}

write.csv(
  metadata,
  file.path(outdir, "GSE54460_library_level_clinical_metadata.csv"),
  row.names = FALSE
)

# Check consistency of repeated libraries within each patient
check_fields <- setdiff(fields, "Months total F/U")

consistency <- lapply(unique(patient_id), function(pid) {
  d <- metadata[metadata$patient_id == pid, , drop = FALSE]

  data.frame(
    patient_id = pid,
    libraries = nrow(d),
    inconsistent_fields = paste(
      check_fields[
        vapply(check_fields, function(field) {
          length(unique(na.omit(d[[field]]))) > 1
        }, logical(1))
      ],
      collapse = ";"
    ),
    stringsAsFactors = FALSE
  )
})

consistency <- bind_rows(consistency)

write.csv(
  consistency,
  file.path(outdir, "GSE54460_patient_metadata_consistency.csv"),
  row.names = FALSE
)

# Build one patient-level record.
# For repeated libraries, retain the first clinical value only
# after checking consistency above.
patient_metadata <- metadata %>%
  group_by(patient_id) %>%
  summarise(
    across(all_of(check_fields), ~ {
      vals <- unique(na.omit(.x))
      if (length(vals) == 0) NA else vals[1]
    }),
    library_count = n(),
    total_followup_months = mean(
      `Months total F/U`, na.rm = TRUE
    ),
    .groups = "drop"
  )

patient_metadata$total_followup_months[
  !is.finite(patient_metadata$total_followup_months)
] <- NA

# Define observed time for descriptive audit only
patient_metadata$event_time_months <- ifelse(
  patient_metadata$BCR == 1,
  patient_metadata$`Months to BCR`,
  patient_metadata$total_followup_months
)

write.csv(
  patient_metadata,
  file.path(outdir, "GSE54460_patient_level_clinical_metadata.csv"),
  row.names = FALSE
)

cat("=== GSE54460 CLINICAL METADATA AUDIT ===\n")
cat("Libraries:", nrow(metadata), "\n")
cat("Unique patients:", nrow(patient_metadata), "\n")
cat("Patients with BCR:", sum(patient_metadata$BCR == 1, na.rm = TRUE), "\n")
cat("Patients without BCR:", sum(patient_metadata$BCR == 0, na.rm = TRUE), "\n")
cat("Missing BCR status:", sum(is.na(patient_metadata$BCR)), "\n")
cat("BCR-positive patients with missing event time:",
    sum(patient_metadata$BCR == 1 &
        is.na(patient_metadata$`Months to BCR`)), "\n")
cat("BCR-positive patients with zero event time:",
    sum(patient_metadata$BCR == 1 &
        patient_metadata$`Months to BCR` == 0, na.rm = TRUE), "\n")
cat("Patients with inconsistent repeated-library metadata:",
    sum(consistency$inconsistent_fields != ""), "\n")

cat("\nBCR status counts:\n")
print(table(patient_metadata$BCR, useNA = "ifany"))

cat("\nGleason variable distributions:\n")
print(table(patient_metadata$tgleason, useNA = "ifany"))
print(table(patient_metadata$`Gleason Score`, useNA = "ifany"))

cat("\nPathological stage distribution:\n")
print(table(patient_metadata$pstage, useNA = "ifany"))

cat("\nInconsistent records:\n")
print(consistency[consistency$inconsistent_fields != "", ])

cat("\nSaved patient-level clinical metadata and audit files.\n")
