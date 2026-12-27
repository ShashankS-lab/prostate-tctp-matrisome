suppressPackageStartupMessages({
  library(dplyr)
})

cat("=== GSE54460 EXTERNAL DMRS SCORING ===\n\n")

base <- "revision_2026_12_26/external_validation/GSE54460"

fpkm_file <- file.path(
  base, "raw",
  "GSE54460_FPKM-genes-TopHat2-106samples-12-4-13.txt.gz"
)

ref_file <- file.path(
  base, "audit",
  "TCGA_DMRS_reference_parameters.csv"
)

outdir <- file.path(base, "results")
auditdir <- file.path(base, "audit")

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(auditdir, recursive = TRUE, showWarnings = FALSE)

genes <- c(
  "DTL", "CTHRC1", "THBS3", "COL1A1",
  "MST1", "THBS2", "COL2A1", "CRISPLD1"
)

# ------------------------------------------------------------
# 1. Read source matrix without changing its original structure
# ------------------------------------------------------------

raw <- read.delim(
  gzfile(fpkm_file),
  header = FALSE,
  check.names = FALSE,
  stringsAsFactors = FALSE,
  quote = "",
  fill = TRUE
)

if (nrow(raw) < 17 || ncol(raw) != 108) {
  stop("Unexpected GSE54460 matrix dimensions.")
}

sample_ids <- as.character(unlist(raw[1, 3:108]))
patient_ids <- as.character(unlist(raw[2, 3:108]))

if (any(is.na(sample_ids)) || any(sample_ids == "") ||
    any(is.na(patient_ids)) || any(patient_ids == "")) {
  stop("Missing library or patient identifiers.")
}

# Expression starts at row 17
gene_symbols <- as.character(raw[17:nrow(raw), 2])
fpkm <- as.matrix(raw[17:nrow(raw), 3:108])

fpkm <- suppressWarnings(
  matrix(as.numeric(fpkm), nrow = nrow(fpkm), ncol = ncol(fpkm),
         dimnames = dimnames(fpkm))
)

# Audit the single documented non-numeric source entry
bad <- which(!is.finite(fpkm), arr.ind = TRUE)

if (nrow(bad) != 1 ||
    gene_symbols[bad[1, 1]] != "MIR4426" ||
    sample_ids[bad[1, 2]] != "CM.4-0021") {
  stop("Unexpected missing/non-finite FPKM values. Review source data.")
}

if (any(fpkm < 0, na.rm = TRUE)) {
  stop("Negative FPKM values detected.")
}

cat("Documented invalid source entries:", nrow(bad),
    "| Gene: MIR4426 | Library: CM.4-0021\\n")


rownames(fpkm) <- gene_symbols
colnames(fpkm) <- sample_ids

cat("Libraries:", ncol(fpkm), "\n")
cat("Expression rows:", nrow(fpkm), "\n")
cat("Unique patient IDs:", length(unique(patient_ids)), "\n")

# ------------------------------------------------------------
# 2. Convert each library from FPKM to TPM
#    Denominator uses all expression rows, before gene filtering
# ------------------------------------------------------------

# Exclude the one invalid entry from its library denominator.
library_totals <- colSums(fpkm, na.rm = TRUE)

if (any(library_totals <= 0)) {
  stop("At least one library has zero total FPKM.")
}

tpm <- sweep(fpkm, 2, library_totals, "/") * 1e6

cat("\nMedian converted TPM sum:",
    median(colSums(tpm, na.rm = TRUE)), "\n")

# ------------------------------------------------------------
# 3. Average TPM across libraries belonging to same patient
# ------------------------------------------------------------

unique_patients <- unique(patient_ids)

patient_tpm <- sapply(unique_patients, function(pid) {
  cols <- which(patient_ids == pid)
  rowMeans(tpm[, cols, drop = FALSE], na.rm = TRUE)
})

colnames(patient_tpm) <- unique_patients

cat("Patient-level samples:", ncol(patient_tpm), "\n")

# ------------------------------------------------------------
# 4. Match gene symbols using first occurrence
#    Consistent with original TCGA script duplicate handling
# ------------------------------------------------------------

first_gene_row <- !duplicated(gene_symbols)
patient_tpm_unique <- patient_tpm[first_gene_row, , drop = FALSE]
rownames(patient_tpm_unique) <- gene_symbols[first_gene_row]

missing_genes <- setdiff(genes, rownames(patient_tpm_unique))

write.csv(
  data.frame(missing_gene = missing_genes),
  file.path(auditdir, "GSE54460_missing_DMRS_genes.csv"),
  row.names = FALSE
)

if (length(missing_genes) > 0) {
  stop(paste("Missing DMRS genes:", paste(missing_genes, collapse = ", ")))
}

# ------------------------------------------------------------
# 5. Load original TCGA reference parameters
# ------------------------------------------------------------

reference <- read.csv(ref_file, stringsAsFactors = FALSE)

if (!all(genes %in% reference$gene)) {
  stop("TCGA reference parameters do not contain all eight genes.")
}

reference <- reference[match(genes, reference$gene), ]

# ------------------------------------------------------------
# 6. Calculate locked-reference DMRS
# ------------------------------------------------------------

dmrs_tpm <- patient_tpm_unique[genes, , drop = FALSE]
log_expr <- log2(dmrs_tpm + 1)

z <- sweep(log_expr, 1, reference$mean_log2_TPM, "-")
z <- sweep(z, 1, reference$sd_log2_TPM, "/")

DMRS <- colMeans(z)

# TPT1 is reported separately, not included in DMRS
tpt1 <- if ("TPT1" %in% rownames(patient_tpm_unique)) {
  log2(patient_tpm_unique["TPT1", ] + 1)
} else {
  rep(NA_real_, ncol(patient_tpm_unique))
}

result <- data.frame(
  patient_id = colnames(patient_tpm_unique),
  DMRS_locked_TCGA_reference = as.numeric(DMRS),
  TPT1_log2_TPM = as.numeric(tpt1),
  stringsAsFactors = FALSE
)

write.csv(
  result,
  file.path(outdir, "GSE54460_patient_level_DMRS.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------
# 7. Save gene-wise expression and standardised values
# ------------------------------------------------------------

gene_audit <- data.frame(
  gene = genes,
  mean_TCGA = reference$mean_log2_TPM,
  sd_TCGA = reference$sd_log2_TPM,
  mean_GSE54460_log2TPM = rowMeans(log_expr),
  sd_GSE54460_log2TPM = apply(log_expr, 1, sd),
  stringsAsFactors = FALSE
)

write.csv(
  gene_audit,
  file.path(outdir, "GSE54460_gene_expression_audit.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------
# 8. Save patient/library mapping
# ------------------------------------------------------------

mapping <- data.frame(
  library_id = sample_ids,
  patient_id = patient_ids,
  stringsAsFactors = FALSE
)

write.csv(
  mapping,
  file.path(auditdir, "GSE54460_library_patient_mapping.csv"),
  row.names = FALSE
)

cat("\n=== EXTERNAL DMRS RESULTS ===\n")
cat("Patients scored:", nrow(result), "\n")
cat("DMRS genes:", length(genes), "\n")
cat("Missing DMRS genes:", length(missing_genes), "\n")
cat("\nDMRS summary:\n")
print(summary(result$DMRS_locked_TCGA_reference))

cat("\nSaved patient-level DMRS and gene audit.\n")
