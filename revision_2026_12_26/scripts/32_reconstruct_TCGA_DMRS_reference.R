suppressPackageStartupMessages({
  library(dplyr)
})

cat("=== RECONSTRUCTING ORIGINAL TCGA DMRS REFERENCE PARAMETERS ===\n\n")

tpm_file <- "data/cancer/TCGA_PRAD/TCGA_PRAD_TPM.csv"
meta_file <- "data/cancer/TCGA_PRAD/TCGA_PRAD_sample_metadata.csv"

outdir <- "revision_2026_12_26/external_validation/GSE54460/audit"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

dmrs_genes <- c(
  "DTL", "CTHRC1", "THBS3", "COL1A1",
  "MST1", "THBS2", "COL2A1", "CRISPLD1"
)

# Read the same source files used by original Script 19
tpm <- read.csv(
  tpm_file,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

meta <- read.csv(
  meta_file,
  stringsAsFactors = FALSE
)

# Reproduce original gene filtering and duplicate handling
tpm <- tpm[
  !is.na(tpm$gene_name) & tpm$gene_name != "",
]

tpm <- tpm[!duplicated(tpm$gene_name), ]
rownames(tpm) <- tpm$gene_name

# Select primary tumours exactly as in Script 19
tumor_meta <- meta %>%
  filter(sample_type == "Primary Tumor")

samples <- intersect(tumor_meta$sample_id, colnames(tpm))

cat("Primary tumour samples:", length(samples), "\n")

if (length(samples) != 501) {
  stop("Expected 501 primary tumour samples. Check sample selection.")
}

if (!all(dmrs_genes %in% rownames(tpm))) {
  stop("One or more DMRS genes are missing.")
}

# Extract the eight genes and apply original transformation
expr <- as.matrix(tpm[dmrs_genes, samples, drop = FALSE])
storage.mode(expr) <- "numeric"

if (any(!is.finite(expr)) || any(expr < 0)) {
  stop("Invalid or negative TPM values detected.")
}

log_expr <- log2(expr + 1)

# Reconstruct the exact gene-wise means and sample SDs
reference <- data.frame(
  gene = dmrs_genes,
  mean_log2_TPM = apply(log_expr, 1, mean),
  sd_log2_TPM = apply(log_expr, 1, sd),
  n_samples = ncol(log_expr),
  stringsAsFactors = FALSE
)

if (any(!is.finite(reference$sd_log2_TPM)) ||
    any(reference$sd_log2_TPM == 0)) {
  stop("Invalid or zero standard deviation detected.")
}

# Save reference parameters
write.csv(
  reference,
  file.path(outdir, "TCGA_DMRS_reference_parameters.csv"),
  row.names = FALSE
)

# Independently reconstruct scores and verify the original calculation
z <- t(scale(t(log_expr)))
DMRS <- colMeans(z, na.rm = TRUE)

score_audit <- data.frame(
  sample_id = names(DMRS),
  DMRS_reconstructed = as.numeric(DMRS)
)

write.csv(
  score_audit,
  file.path(outdir, "TCGA_DMRS_reconstructed_scores_audit.csv"),
  row.names = FALSE
)

cat("\nReference parameters:\n")
print(reference, row.names = FALSE)

cat("\nReconstructed score summary:\n")
print(summary(DMRS))

cat("\nNumber of reconstructed samples:", length(DMRS), "\n")
cat("\nFiles saved successfully in:", outdir, "\n")
