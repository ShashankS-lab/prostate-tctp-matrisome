cat("=== EXPRESSION SCALE COMPATIBILITY AUDIT ===\n\n")

# TCGA TPM
tcga <- read.csv(
  "data/cancer/TCGA_PRAD/TCGA_PRAD_TPM.csv",
  check.names = FALSE
)

meta <- read.csv(
  "data/cancer/TCGA_PRAD/TCGA_PRAD_sample_metadata.csv"
)

tumours <- intersect(
  meta$sample_id[meta$sample_type == "Primary Tumor"],
  colnames(tcga)
)

tcga_genes <- tcga[
  !is.na(tcga$gene_name) & tcga$gene_name != "",
]
tcga_genes <- tcga_genes[!duplicated(tcga_genes$gene_name), ]

tcga_mat <- as.matrix(tcga_genes[, tumours, drop = FALSE])
storage.mode(tcga_mat) <- "numeric"

cat("TCGA tumour samples:", length(tumours), "\n")
cat("TCGA median TPM sum:",
    median(colSums(tcga_mat, na.rm = TRUE)), "\n")
cat("TCGA TPM sum range:\n")
print(range(colSums(tcga_mat, na.rm = TRUE)))

# GSE54460 FPKM matrix
gse_file <- "revision_2026_12_26/external_validation/GSE54460/raw/GSE54460_FPKM-genes-TopHat2-106samples-12-4-13.txt.gz"

gse <- read.delim(
  gzfile(gse_file),
  header = FALSE,
  check.names = FALSE,
  stringsAsFactors = FALSE,
  quote = "",
  fill = TRUE
)

cat("\nGSE54460 dimensions:", nrow(gse), "x", ncol(gse), "\n")
cat("First 18 rows, first 4 columns:\n")
print(gse[1:min(18, nrow(gse)), 1:min(4, ncol(gse))])

cat("\nAudit complete. No expression conversion performed.\n")
