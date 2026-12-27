# ============================================================
# Integrated developmental -> cancer -> metastasis evidence
# ============================================================

cat("Building integrated progression table...\n")

# ------------------------------------------------------------
# 1. Developmental / fetal-adult high-confidence candidates
# ------------------------------------------------------------

dev_file <- paste0(
  "results/development/final_candidates/",
  "fetal_high_adult_suppressed_high_confidence.csv"
)

dev <- read.csv(dev_file, stringsAsFactors = FALSE)

cat("Developmental candidates:", nrow(dev), "\n")
cat("Columns in developmental file:\n")
print(colnames(dev))

# ------------------------------------------------------------
# 2. TCGA primary cancer reactivation results
# ------------------------------------------------------------

tcga_file <- paste0(
  "results/cancer/TCGA_PRAD/",
  "developmental_candidates_TCGA_DESeq2.csv"
)

tcga <- read.csv(tcga_file, stringsAsFactors = FALSE)

cat("\nTCGA candidates:", nrow(tcga), "\n")
cat("Columns in TCGA file:\n")
print(colnames(tcga))

# ------------------------------------------------------------
# 3. GSE21034 primary -> metastasis results
# ------------------------------------------------------------

meta_file <- paste0(
  "results/metastatic/GSE21034/",
  "primary_vs_metastasis_12genes.csv"
)

meta <- read.csv(meta_file, stringsAsFactors = FALSE)

cat("\nGSE21034 tested genes:", nrow(meta), "\n")

# ------------------------------------------------------------
# 4. Standardize gene column
# ------------------------------------------------------------

find_gene_column <- function(df) {

  candidates <- c(
    "GENE", "Gene", "gene", "SYMBOL", "Symbol",
    "gene_symbol", "Gene_symbol"
   )

  hit <- candidates[candidates %in% colnames(df)]

  if (length(hit) == 0) {
    stop("Could not identify gene-symbol column.")
  }

  hit[1]
}

dev_gene <- find_gene_column(dev)
tcga_gene <- find_gene_column(tcga)

dev$Gene <- dev[[dev_gene]]
tcga$Gene <- tcga[[tcga_gene]]

# ------------------------------------------------------------
# 5. Keep the 11 TCGA-reactivated developmental genes
# ------------------------------------------------------------

reactivated_genes <- c(
  "COL2A1",
  "CTHRC1",
  "CXCL14",
  "MST1",
  "THBS2",
  "IGFBP2",
  "CRISPLD1",
  "THBS3",
  "DTL",
  "COL1A1",
  "MDK"
)

dev11 <- dev[
  match(reactivated_genes, dev$Gene),
  ,
  drop = FALSE
]

tcga11 <- tcga[
  match(reactivated_genes, tcga$Gene),
  ,
  drop = FALSE
]

meta11 <- meta[
  match(reactivated_genes, meta$Gene),
  ,
  drop = FALSE
]

# ------------------------------------------------------------
# 6. Build integrated table
# ------------------------------------------------------------

integrated <- data.frame(
  Gene = reactivated_genes,

  Developmental_support =
    dev11$Fetal_support,

  Strong_developmental_support =
    dev11$Strong_fetal_support,

  TCGA_log2FC =
    tcga11$log2FoldChange,

  TCGA_FDR =
    tcga11$padj,

  Metastasis_delta =
    meta11$Delta_Meta_vs_Primary,

  Metastasis_FDR =
    meta11$FDR,

  stringsAsFactors = FALSE
)

# ------------------------------------------------------------
# 7. Classify evidence
# ------------------------------------------------------------

integrated$Fetal_to_adult <- "Fetal-high / Adult-suppressed"

integrated$Cancer_reactivation <- ifelse(
  integrated$TCGA_FDR < 0.05 &
  integrated$TCGA_log2FC > 0,
  "Reactivated",
  "Not_reactivated"
)

integrated$Strict_TCGA_reactivation <- ifelse(
  integrated$TCGA_FDR < 0.05 &
  integrated$TCGA_log2FC >= 1,
  "Yes",
  "No"
)

integrated$Metastatic_progression <- ifelse(
  integrated$Metastasis_FDR < 0.05 &
  integrated$Metastasis_delta > 0,
  "Higher_in_metastasis",
  ifelse(
    integrated$Metastasis_FDR < 0.05 &
    integrated$Metastasis_delta < 0,
    "Lower_in_metastasis",
    "Not_significant"
  )
)

integrated$Full_progression_support <- ifelse(
  integrated$Cancer_reactivation == "Reactivated" &
  integrated$Metastatic_progression == "Higher_in_metastasis",
  "Yes",
  "No"
)

# ------------------------------------------------------------
# 8. Sort by strongest progression evidence
# ------------------------------------------------------------

integrated <- integrated[
  order(
    integrated$Full_progression_support != "Yes",
    integrated$Metastasis_FDR,
    -integrated$TCGA_log2FC
  ),
]

# ------------------------------------------------------------
# 9. Save
# ------------------------------------------------------------

outdir <- "results/reactivation/integrated_progression"

dir.create(
  outdir,
  recursive = TRUE,
  showWarnings = FALSE
)

write.csv(
  integrated,
  file.path(
    outdir,
    "developmental_cancer_metastasis_integrated.csv"
  ),
  row.names = FALSE
)

cat("\n========== INTEGRATED PROGRESSION ==========\n")

print(
  integrated[
    ,
    c(
      "Gene",
      "TCGA_log2FC",
      "TCGA_FDR",
      "Metastasis_delta",
      "Metastasis_FDR",
      "Strict_TCGA_reactivation",
      "Metastatic_progression",
      "Full_progression_support"
    )
  ],
  row.names = FALSE
)

cat(
  "\nGenes with complete progression support:",
  sum(integrated$Full_progression_support == "Yes"),
  "/",
  nrow(integrated),
  "\n"
)

cat("\nGenes:\n")

print(
  integrated$Gene[
    integrated$Full_progression_support == "Yes"
  ]
)

cat("\nIntegrated table saved to:\n")
cat(
  file.path(
    outdir,
    "developmental_cancer_metastasis_integrated.csv"
  ),
  "\n"
)

cat("\nDone.\n")
