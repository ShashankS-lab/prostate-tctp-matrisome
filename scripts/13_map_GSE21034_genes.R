library(GEOquery)
library(AnnotationDbi)
library(org.Hs.eg.db)

cat("Loading GSE21034 expression matrix...\n")

gse <- getGEO(
  filename = "data/metastatic/GSE21034/GSE21034-GPL10264_series_matrix.txt.gz",
  GSEMatrix = TRUE,
  getGPL = FALSE
)

expr <- exprs(gse)

cat("Expression features:", nrow(expr), "\n")
cat("Samples:", ncol(expr), "\n")

# Load GPL10264 annotation
cat("\nLoading GPL10264 annotation...\n")

gpl <- getGEO("GPL10264")
annot <- Table(gpl)

cat("Annotation rows:", nrow(annot), "\n")

# Remove RefSeq version numbers if present
annot$REFSEQ <- sub("\\..*$", "", annot$GB_ACC)

# Map RefSeq accessions to official gene symbols
mapping <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = unique(annot$REFSEQ),
  keytype = "REFSEQ",
  columns = c("SYMBOL", "ENTREZID")
)

mapping <- mapping[
  !is.na(mapping$SYMBOL) &
  mapping$SYMBOL != "",
]

# Join GPL feature IDs with gene symbols
annot2 <- merge(
  annot,
  mapping,
  by.x = "REFSEQ",
  by.y = "REFSEQ",
  all.x = FALSE
)

cat("\nMapped GPL features:", length(unique(annot2$ID)), "\n")
cat("Unique gene symbols:", length(unique(annot2$SYMBOL)), "\n")

# Genes of interest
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

present <- genes_interest %in% annot2$SYMBOL

check <- data.frame(
  Gene = genes_interest,
  Present = present
)

cat("\n========== GENES OF INTEREST ==========\n")
print(check, row.names = FALSE)

cat("\nPresent:", sum(present), "/", length(present), "\n")

if (any(!present)) {
  cat("\nMissing genes:\n")
  print(genes_interest[!present])
}

# Save annotation
dir.create(
  "results/metastatic/GSE21034",
  recursive = TRUE,
  showWarnings = FALSE
)

write.csv(
  annot2,
  "results/metastatic/GSE21034/GPL10264_gene_annotation.csv",
  row.names = FALSE
)

cat("\nAnnotation saved.\n")
