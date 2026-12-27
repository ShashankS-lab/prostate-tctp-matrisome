library(DESeq2)
library(data.table)

cat("Reading TCGA-PRAD data...\n")

counts_file <- "data/cancer/TCGA_PRAD/TCGA_PRAD_raw_counts.csv"
metadata_file <- "data/cancer/TCGA_PRAD/TCGA_PRAD_sample_metadata.csv"

candidate_file <- paste0(
  "results/development/final_candidates/",
  "fetal_high_adult_suppressed_high_confidence.csv"
)

counts <- fread(counts_file)
metadata <- fread(metadata_file)
candidates <- fread(candidate_file)

cat("Genes in matrix:", nrow(counts), "\n")
cat("Samples in metadata:", nrow(metadata), "\n")

# ------------------------------------------------------------
# Prepare raw count matrix
# ------------------------------------------------------------

gene_info <- counts[, .(gene_id, gene_name, gene_type)]

sample_columns <- metadata$sample_id

stopifnot(all(sample_columns %in% colnames(counts)))

count_matrix <- as.matrix(
  counts[, ..sample_columns]
)

rownames(count_matrix) <- counts$gene_id

storage.mode(count_matrix) <- "integer"

# ------------------------------------------------------------
# Prepare metadata
# Reference = Solid Tissue Normal
# ------------------------------------------------------------

coldata <- data.frame(
  sample_id = metadata$sample_id,
  condition = ifelse(
    metadata$sample_type == "Primary Tumor",
    "Tumor",
    "Normal"
  )
)

rownames(coldata) <- coldata$sample_id

coldata$condition <- factor(
  coldata$condition,
  levels = c("Normal", "Tumor")
)

cat("\nSample groups:\n")
print(table(coldata$condition))

# Ensure exact same sample order
stopifnot(
  identical(
    colnames(count_matrix),
    rownames(coldata)
  )
)

# ------------------------------------------------------------
# Remove extremely low-expression genes
# ------------------------------------------------------------

keep <- rowSums(count_matrix >= 10) >= 5

cat("\nGenes before filtering:", nrow(count_matrix), "\n")
cat("Genes after filtering:", sum(keep), "\n")

count_matrix_filtered <- count_matrix[keep, ]

# ------------------------------------------------------------
# DESeq2
# ------------------------------------------------------------

cat("\nRunning DESeq2...\n")

dds <- DESeqDataSetFromMatrix(
  countData = count_matrix_filtered,
  colData = coldata,
  design = ~ condition
)

dds <- DESeq(dds)

res <- results(
  dds,
  contrast = c("condition", "Tumor", "Normal"),
  alpha = 0.05
)

res_df <- as.data.frame(res)
res_df$gene_id <- rownames(res_df)

res_df <- merge(
  gene_info,
  res_df,
  by = "gene_id",
  all.y = TRUE
)

res_df <- res_df[
  order(res_df$padj, -res_df$log2FoldChange),
]

dir.create(
  "results/cancer/TCGA_PRAD",
  recursive = TRUE,
  showWarnings = FALSE
)

write.csv(
  res_df,
  "results/cancer/TCGA_PRAD/TCGA_PRAD_all_DESeq2.csv",
  row.names = FALSE
)

# ------------------------------------------------------------
# Extract 52 developmental candidates
# ------------------------------------------------------------

candidate_genes <- unique(candidates$GENE)

candidate_res <- res_df[
  res_df$gene_name %in% candidate_genes,
]

# Add developmental information
candidate_res <- merge(
  candidates,
  candidate_res,
  by.x = "GENE",
  by.y = "gene_name",
  all.x = TRUE
)

# Cancer-reactivation classification
candidate_res$Cancer_status <- ifelse(
  !is.na(candidate_res$padj) &
  candidate_res$padj < 0.05 &
  candidate_res$log2FoldChange > 0,
  "Reactivated",
  ifelse(
    !is.na(candidate_res$padj) &
    candidate_res$padj < 0.05 &
    candidate_res$log2FoldChange < 0,
    "Further_reduced",
    "Not_significant"
  )
)

candidate_res <- candidate_res[
  order(
    candidate_res$Cancer_status != "Reactivated",
    -candidate_res$log2FoldChange
  ),
]

write.csv(
  candidate_res,
  paste0(
    "results/cancer/TCGA_PRAD/",
    "developmental_candidates_TCGA_DESeq2.csv"
  ),
  row.names = FALSE
)

reactivated <- candidate_res[
  candidate_res$Cancer_status == "Reactivated",
]

write.csv(
  reactivated,
  paste0(
    "results/cancer/TCGA_PRAD/",
    "reactivated_developmental_matrisome.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# Summary
# ------------------------------------------------------------

cat("\n========== TCGA-PRAD RESULTS ==========\n")

cat("Developmental candidates:", nrow(candidate_res), "\n")

cat(
  "Significantly reactivated in cancer:",
  sum(candidate_res$Cancer_status == "Reactivated"),
  "\n"
)

cat(
  "Significantly further reduced:",
  sum(candidate_res$Cancer_status == "Further_reduced"),
  "\n"
)

cat(
  "Not significant:",
  sum(candidate_res$Cancer_status == "Not_significant"),
  "\n"
)

cat("\nTop reactivated developmental genes:\n")

print(
  reactivated[
    ,
    c(
      "GENE",
      "log2FoldChange",
      "padj",
      "Fetal_support",
      "Strong_fetal_support"
    )
  ][1:min(20, nrow(reactivated)), ]
)

cat("\nAnalysis complete.\n")
