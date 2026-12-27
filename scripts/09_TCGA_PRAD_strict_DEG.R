library(data.table)

input_file <- "results/cancer/TCGA_PRAD/developmental_candidates_TCGA_DESeq2.csv"

x <- fread(input_file)

# Standard DEG classification:
# FDR < 0.05 and absolute log2FC >= 1

x[, DEG_status := fifelse(
  !is.na(padj) & padj < 0.05 & log2FoldChange >= 1,
  "Upregulated",
  fifelse(
    !is.na(padj) & padj < 0.05 & log2FoldChange <= -1,
    "Downregulated",
    "Not_DEG"
  )
)]

up <- x[DEG_status == "Upregulated"]
down <- x[DEG_status == "Downregulated"]

setorder(up, -log2FoldChange)
setorder(down, log2FoldChange)

dir.create(
  "results/cancer/TCGA_PRAD/strict_DEG",
  recursive = TRUE,
  showWarnings = FALSE
)

fwrite(
  x,
  "results/cancer/TCGA_PRAD/strict_DEG/all_52_strict_DEG_classification.csv"
)

fwrite(
  up,
  "results/cancer/TCGA_PRAD/strict_DEG/reactivated_log2FC1_FDR005.csv"
)

fwrite(
  down,
  "results/cancer/TCGA_PRAD/strict_DEG/downregulated_log2FCminus1_FDR005.csv"
)

cat("\n========== STRICT DEG RESULTS ==========\n")
cat("Total developmental candidates:", nrow(x), "\n")
cat("Upregulated (log2FC >= 1, FDR < 0.05):", nrow(up), "\n")
cat("Downregulated (log2FC <= -1, FDR < 0.05):", nrow(down), "\n")
cat("Not strict DEG:", sum(x$DEG_status == "Not_DEG"), "\n")

cat("\nReactivated strict DEGs:\n")
print(
  up[, .(
    GENE,
    log2FoldChange,
    padj,
    Fetal_support,
    Strong_fetal_support
  )]
)

cat("\nAnalysis complete.\n")
