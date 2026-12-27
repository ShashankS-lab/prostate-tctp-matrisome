# ============================================================
# GSE90772 developmental prostate fibroblast analysis
#
# EPF = fetal prostate fibroblasts
# CAF = prostate cancer-associated fibroblasts
#
# One RNA-seq library per condition.
# Therefore this is descriptive analysis only.
# No DE p-values/FDR are calculated.
# ============================================================

library(data.table)
library(dplyr)
library(MatrisomeAnalyzeR)

raw_dir <- "data/fetal/GSE90772/raw"
out_dir <- "results/development/GSE90772"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)


# ------------------------------------------------------------
# Read featureCounts files
# First line is a featureCounts command/comment
# ------------------------------------------------------------

cat("Reading GSE90772 files...\n")

EPF <- fread(
  file.path(raw_dir, "GSM2412297_EPF-RNAseq-counts.txt.gz"),
  skip = 1,
  header = TRUE,
  showProgress = FALSE
)

CAF <- fread(
  file.path(raw_dir, "GSM2412298_CAF-RNAseq-counts.txt.gz"),
  skip = 1,
  header = TRUE,
  showProgress = FALSE
)

cat("\nRaw dimensions:\n")
cat("EPF:", nrow(EPF), "genes x", ncol(EPF), "columns\n")
cat("CAF:", nrow(CAF), "genes x", ncol(CAF), "columns\n")

cat("\nEPF columns:\n")
print(colnames(EPF))

cat("\nCAF columns:\n")
print(colnames(CAF))


# ------------------------------------------------------------
# Keep gene symbol, raw count and provided TPM
# fread makes syntactically valid/unique column names where needed.
# We use column positions because the final three columns correspond
# to raw count, reads/length, and TPM.
# ------------------------------------------------------------

EPF_gene <- data.frame(
  GENE = as.character(EPF[[1]]),
  EPF_count = as.numeric(EPF[[7]]),
  EPF_TPM = as.numeric(EPF[[9]])
)

CAF_gene <- data.frame(
  GENE = as.character(CAF[[1]]),
  CAF_count = as.numeric(CAF[[7]]),
  CAF_TPM = as.numeric(CAF[[9]])
)


# ------------------------------------------------------------
# Remove invalid gene identifiers
# ------------------------------------------------------------

# Remove invalid identifiers and ambiguous Excel/date-corrupted
# gene symbols present in the source files (01-Mar and 02-Mar).

ambiguous_genes <- c("01-Mar", "02-Mar")

EPF_gene <- EPF_gene %>%
  filter(
    !is.na(GENE),
    GENE != "",
    !is.na(EPF_TPM),
    !GENE %in% ambiguous_genes
  )

CAF_gene <- CAF_gene %>%
  filter(
    !is.na(GENE),
    GENE != "",
    !is.na(CAF_TPM),
    !GENE %in% ambiguous_genes
  )

# Stop if any duplicate gene identifiers remain.
stopifnot(!anyDuplicated(EPF_gene$GENE))
stopifnot(!anyDuplicated(CAF_gene$GENE))


# ------------------------------------------------------------
# Merge EPF and CAF
# ------------------------------------------------------------

merged <- full_join(
  EPF_gene,
  CAF_gene,
  by = "GENE"
)

merged[is.na(merged)] <- 0


# ------------------------------------------------------------
# Matrisome annotation
# ------------------------------------------------------------

annotated <- matriannotate(
  data = as.data.frame(merged),
  gene.column = "GENE",
  species = "human"
)

matrisome <- annotated %>%
  filter(
    `Annotated Matrisome Division` != "Non-matrisome"
  )


# ------------------------------------------------------------
# Descriptive EPF vs CAF comparison
#
# TPM is used for abundance comparison.
# Pseudocount avoids division by zero.
# ------------------------------------------------------------

pseudo <- 1

matrisome <- matrisome %>%
  mutate(
    log2_EPF_vs_CAF =
      log2((EPF_TPM + pseudo) / (CAF_TPM + pseudo))
  )


# ------------------------------------------------------------
# Rank fetal fibroblast-associated matrisome genes
# ------------------------------------------------------------

matrisome_ranked <- matrisome %>%
  arrange(desc(log2_EPF_vs_CAF))


# ------------------------------------------------------------
# Save outputs
# ------------------------------------------------------------

write.csv(
  merged,
  file.path(
    out_dir,
    "GSE90772_all_genes.csv"
  ),
  row.names = FALSE
)

write.csv(
  matrisome,
  file.path(
    out_dir,
    "GSE90772_matrisome.csv"
  ),
  row.names = FALSE
)

write.csv(
  matrisome_ranked,
  file.path(
    out_dir,
    "GSE90772_matrisome_ranked_EPF_vs_CAF.csv"
  ),
  row.names = FALSE
)


# ------------------------------------------------------------
# Summary
# ------------------------------------------------------------

cat("\n========== GSE90772 SUMMARY ==========\n")

cat("\nGenes in EPF:", nrow(EPF_gene), "\n")
cat("Genes in CAF:", nrow(CAF_gene), "\n")
cat("Merged genes:", nrow(merged), "\n")
cat("Matrisome rows:", nrow(matrisome), "\n")

cat("\nMatrisome divisions:\n")
print(
  table(
    matrisome$`Annotated Matrisome Division`
  )
)

cat("\nMatrisome categories:\n")
print(
  table(
    matrisome$`Annotated Matrisome Category`
  )
)

cat("\nTop fetal fibroblast-enriched matrisome entries:\n")

print(
  matrisome_ranked %>%
    select(
      `Annotated Gene`,
      `Annotated Matrisome Division`,
      `Annotated Matrisome Category`,
      EPF_TPM,
      CAF_TPM,
      log2_EPF_vs_CAF
    ) %>%
    head(20)
)

cat("\nAnalysis complete.\n")
