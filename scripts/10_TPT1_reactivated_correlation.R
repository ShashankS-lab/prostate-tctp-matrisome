library(data.table)

cat("Reading TCGA-PRAD TPM data...\n")

tpm_file <- "data/cancer/TCGA_PRAD/TCGA_PRAD_TPM.csv"
metadata_file <- "data/cancer/TCGA_PRAD/TCGA_PRAD_sample_metadata.csv"
reactivated_file <- paste0(
  "results/cancer/TCGA_PRAD/",
  "reactivated_developmental_matrisome.csv"
)

tpm <- fread(tpm_file)
metadata <- fread(metadata_file)
reactivated <- fread(reactivated_file)

# ------------------------------------------------------------
# Keep primary tumors only
# ------------------------------------------------------------

tumor_meta <- metadata[
  sample_type == "Primary Tumor"
]

tumor_samples <- tumor_meta$sample_id

stopifnot(all(tumor_samples %in% colnames(tpm)))

cat("Primary tumors:", length(tumor_samples), "\n")

# ------------------------------------------------------------
# TPT1 expression
# ------------------------------------------------------------

tpt1_row <- tpm[gene_name == "TPT1"]

if (nrow(tpt1_row) != 1) {
  stop("Expected exactly one TPT1 row.")
}

tpt1_expr <- as.numeric(
  tpt1_row[, ..tumor_samples]
)

# log2(TPM + 1)
tpt1_log <- log2(tpt1_expr + 1)

# ------------------------------------------------------------
# Reactivated genes
# ------------------------------------------------------------

genes <- unique(reactivated$GENE)

cat("Reactivated genes:", length(genes), "\n")

results <- list()

for (gene in genes) {

  gene_row <- tpm[gene_name == gene]

  if (nrow(gene_row) != 1) {
    cat("Skipping", gene, "- rows found:", nrow(gene_row), "\n")
    next
  }

  gene_expr <- as.numeric(
    gene_row[, ..tumor_samples]
  )

  gene_log <- log2(gene_expr + 1)

  test <- cor.test(
    tpt1_log,
    gene_log,
    method = "spearman",
    exact = FALSE
  )

  results[[gene]] <- data.frame(
    GENE = gene,
    Spearman_rho = unname(test$estimate),
    pvalue = test$p.value
  )
}

cor_results <- rbindlist(results)

# BH multiple-testing correction
cor_results[, FDR := p.adjust(pvalue, method = "BH")]

# Direction
cor_results[, Direction := fifelse(
  Spearman_rho > 0,
  "Positive",
  fifelse(
    Spearman_rho < 0,
    "Negative",
    "None"
  )
)]

# Statistical significance
cor_results[, Significant := FDR < 0.05]

setorder(cor_results, -Spearman_rho)

# ------------------------------------------------------------
# Add cancer-reactivation information
# ------------------------------------------------------------

reactivation_info <- reactivated[
  ,
  .(
    GENE,
    log2FoldChange,
    padj,
    Fetal_support,
    Strong_fetal_support
  )
]

cor_results <- merge(
  cor_results,
  reactivation_info,
  by = "GENE",
  all.x = TRUE
)

setorder(cor_results, -Spearman_rho)

# ------------------------------------------------------------
# Save
# ------------------------------------------------------------

dir.create(
  "results/tpt1",
  recursive = TRUE,
  showWarnings = FALSE
)

fwrite(
  cor_results,
  "results/tpt1/TPT1_reactivated_genes_spearman.csv"
)

significant <- cor_results[FDR < 0.05]

fwrite(
  significant,
  "results/tpt1/TPT1_significant_reactivated_genes.csv"
)

# ------------------------------------------------------------
# Summary
# ------------------------------------------------------------

cat("\n========== TPT1 CORRELATION RESULTS ==========\n")

cat("Tumor samples:", length(tumor_samples), "\n")
cat("Reactivated genes tested:", nrow(cor_results), "\n")
cat(
  "Significant TPT1-associated genes (FDR < 0.05):",
  nrow(significant),
  "\n"
)

cat(
  "Significant positive:",
  nrow(significant[Spearman_rho > 0]),
  "\n"
)

cat(
  "Significant negative:",
  nrow(significant[Spearman_rho < 0]),
  "\n"
)

cat("\nResults:\n")

print(
  cor_results[
    ,
    .(
      GENE,
      Spearman_rho,
      pvalue,
      FDR,
      Direction,
      log2FoldChange
    )
  ]
)

cat("\nAnalysis complete.\n")
