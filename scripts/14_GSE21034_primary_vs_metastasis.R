library(GEOquery)
library(AnnotationDbi)
library(org.Hs.eg.db)

cat("Loading GSE21034...\n")

gse <- getGEO(
  filename = "data/metastatic/GSE21034/GSE21034-GPL10264_series_matrix.txt.gz",
  GSEMatrix = TRUE,
  getGPL = FALSE
)

expr <- exprs(gse)
pd <- pData(gse)

# ------------------------------------------------------------
# 1. Select primary and metastatic tumors only
# ------------------------------------------------------------

tumor_type <- pd[["tumor type:ch1"]]

keep <- !is.na(tumor_type) &
        tumor_type %in% c("Primary tumor", "Metastasis")

expr <- expr[, keep, drop = FALSE]
pd <- pd[keep, , drop = FALSE]

group <- factor(
  pd[["tumor type:ch1"]],
  levels = c("Primary tumor", "Metastasis")
)

cat("\nSamples used:\n")
print(table(group))

# ------------------------------------------------------------
# 2. Load our previously generated GPL annotation
# ------------------------------------------------------------

annot <- read.csv(
  "results/metastatic/GSE21034/GPL10264_gene_annotation.csv",
  stringsAsFactors = FALSE
)

# Match feature IDs
annot <- annot[annot$ID %in% rownames(expr), ]

expr2 <- expr[
  match(annot$ID, rownames(expr)),
  ,
  drop = FALSE
]

rownames(expr2) <- annot$SYMBOL

# ------------------------------------------------------------
# 3. Collapse multiple transcripts belonging to same gene
#    using mean expression
# ------------------------------------------------------------

expr_gene <- rowsum(
  expr2,
  group = rownames(expr2),
  reorder = FALSE
)

n_transcripts <- table(rownames(expr2))

expr_gene <- expr_gene /
  as.numeric(n_transcripts[rownames(expr_gene)])

cat("\nGene-level matrix:\n")
cat("Genes:", nrow(expr_gene), "\n")
cat("Samples:", ncol(expr_gene), "\n")

# ------------------------------------------------------------
# 4. Genes identified from TCGA analysis
# ------------------------------------------------------------

genes_interest <- c(
  "TPT1",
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

# ------------------------------------------------------------
# 5. Primary vs metastatic statistics
# ------------------------------------------------------------

results <- lapply(genes_interest, function(gene) {

  x_primary <- expr_gene[gene, group == "Primary tumor"]
  x_meta    <- expr_gene[gene, group == "Metastasis"]

  # Difference on processed log-expression scale
  delta <- mean(x_meta, na.rm = TRUE) -
           mean(x_primary, na.rm = TRUE)

  # Wilcoxon rank-sum test
  test <- wilcox.test(
    x_meta,
    x_primary,
    exact = FALSE
  )

  data.frame(
    Gene = gene,
    Primary_mean = mean(x_primary, na.rm = TRUE),
    Metastasis_mean = mean(x_meta, na.rm = TRUE),
    Delta_Meta_vs_Primary = delta,
    P_value = test$p.value
  )
})

results <- do.call(rbind, results)

# BH correction across the 12 genes tested
results$FDR <- p.adjust(
  results$P_value,
  method = "BH"
)

results$Direction <- ifelse(
  results$Delta_Meta_vs_Primary > 0,
  "Higher_in_metastasis",
  "Lower_in_metastasis"
)

results <- results[
  order(results$FDR),
]

# ------------------------------------------------------------
# 6. Save results
# ------------------------------------------------------------

write.csv(
  results,
  "results/metastatic/GSE21034/primary_vs_metastasis_12genes.csv",
  row.names = FALSE
)

cat("\n========== PRIMARY VS METASTASIS ==========\n")
print(results, row.names = FALSE)

cat("\nSignificant at FDR < 0.05:",
    sum(results$FDR < 0.05), "/", nrow(results), "\n")

cat("\nHigher in metastasis and FDR < 0.05:",
    sum(
      results$FDR < 0.05 &
      results$Delta_Meta_vs_Primary > 0
    ),
    "\n")

cat("\nLower in metastasis and FDR < 0.05:",
    sum(
      results$FDR < 0.05 &
      results$Delta_Meta_vs_Primary < 0
    ),
    "\n")

cat("\nAnalysis complete.\n")
