suppressPackageStartupMessages({
  library(dplyr)
})

base <- "revision_2026_12_26/external_validation/GSE54460"

fpkm_file <- file.path(
  base, "raw",
  "GSE54460_FPKM-genes-TopHat2-106samples-12-4-13.txt.gz"
)

clinical_file <- file.path(
  base, "audit",
  "GSE54460_patient_level_clinical_metadata.csv"
)

dmrs_file <- file.path(
  base, "results",
  "GSE54460_patient_level_DMRS.csv"
)

outdir <- file.path(base, "results")

genes <- c(
  "DTL", "CTHRC1", "THBS3", "COL1A1",
  "MST1", "THBS2", "COL2A1", "CRISPLD1"
)

# 1. Read original expression matrix
raw <- read.delim(
  gzfile(fpkm_file),
  header = FALSE,
  check.names = FALSE,
  stringsAsFactors = FALSE,
  quote = "",
  fill = TRUE
)

sample_ids <- as.character(unlist(raw[1, 3:108]))
patient_ids <- as.character(unlist(raw[2, 3:108]))

gene_symbols <- as.character(raw[17:nrow(raw), 2])

fpkm <- as.matrix(raw[17:nrow(raw), 3:108])

fpkm <- suppressWarnings(
  matrix(
    as.numeric(fpkm),
    nrow = nrow(fpkm),
    ncol = ncol(fpkm),
    dimnames = dimnames(fpkm)
  )
)

bad <- which(!is.finite(fpkm), arr.ind = TRUE)

if (
  nrow(bad) != 1 ||
  gene_symbols[bad[1, 1]] != "MIR4426" ||
  sample_ids[bad[1, 2]] != "CM.4-0021"
) {
  stop("Unexpected invalid FPKM entries.")
}

# 2. Convert FPKM to TPM
library_totals <- colSums(fpkm, na.rm = TRUE)

tpm <- sweep(fpkm, 2, library_totals, "/") * 1e6

# 3. Average repeated libraries at patient level
unique_patients <- unique(patient_ids)

patient_tpm <- sapply(unique_patients, function(pid) {
  cols <- which(patient_ids == pid)
  rowMeans(tpm[, cols, drop = FALSE], na.rm = TRUE)
})

colnames(patient_tpm) <- unique_patients

# 4. Retain first occurrence of each gene symbol
first_gene_row <- !duplicated(gene_symbols)

patient_tpm <- patient_tpm[first_gene_row, , drop = FALSE]
rownames(patient_tpm) <- gene_symbols[first_gene_row]

if (!all(genes %in% rownames(patient_tpm))) {
  stop("One or more DMRS genes are missing.")
}

# 5. Transform individual gene expression
gene_expression <- t(
  log2(patient_tpm[genes, , drop = FALSE] + 1)
)

gene_expression <- as.data.frame(gene_expression)
gene_expression$patient_id <- rownames(gene_expression)

# 6. Load clinical metadata and original DMRS
clinical <- read.csv(clinical_file, stringsAsFactors = FALSE)
dmrs <- read.csv(dmrs_file, stringsAsFactors = FALSE)

dat <- clinical %>%
  inner_join(dmrs, by = "patient_id") %>%
  inner_join(gene_expression, by = "patient_id") %>%
  filter(!is.na(BCR))

if (
  nrow(dat) != 100 ||
  sum(dat$BCR == 1) != 49 ||
  sum(dat$BCR == 0) != 51
) {
  stop("Patient counts differ from the established validation cohort.")
}

# 7. Compare DMRS and each component gene
features <- c("DMRS_locked_TCGA_reference", genes)

results <- lapply(features, function(feature) {

  x <- dat[[feature]]
  y <- dat$BCR

  wt <- wilcox.test(x ~ y, exact = FALSE)

  model_dat <- data.frame(
    BCR = y,
    expression_z = as.numeric(scale(x))
  )

  fit <- glm(
    BCR ~ expression_z,
    data = model_dat,
    family = binomial()
  )

  co <- summary(fit)$coefficients
  ci <- suppressMessages(confint.default(fit))

  data.frame(
    feature = feature,
    n = length(y),
    mean_BCR_negative = mean(x[y == 0]),
    mean_BCR_positive = mean(x[y == 1]),
    median_BCR_negative = median(x[y == 0]),
    median_BCR_positive = median(x[y == 1]),
    wilcoxon_p = wt$p.value,
    odds_ratio_per_SD = exp(co[2, 1]),
    OR_CI_lower = exp(ci[2, 1]),
    OR_CI_upper = exp(ci[2, 2]),
    logistic_p = co[2, 4]
  )
})

results <- bind_rows(results)

# Correct for nine comparisons
results$wilcoxon_FDR <- p.adjust(
  results$wilcoxon_p,
  method = "BH"
)

results$logistic_FDR <- p.adjust(
  results$logistic_p,
  method = "BH"
)

write.csv(
  results,
  file.path(outdir, "GSE54460_DMRS_component_BCR_comparison.csv"),
  row.names = FALSE
)

write.csv(
  dat,
  file.path(outdir, "GSE54460_DMRS_component_patient_dataset.csv"),
  row.names = FALSE
)

cat("Patients analysed:", nrow(dat), "\n")
cat("BCR positive:", sum(dat$BCR == 1), "\n")
cat("BCR negative:", sum(dat$BCR == 0), "\n")

cat("\n=== DMRS AND COMPONENT GENE COMPARISON ===\n")
print(results)

cat("\nAnalysis completed.\n")
