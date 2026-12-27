library(DESeq2)
library(data.table)

cat("Starting paired TCGA-PRAD analysis...\n")

counts_file <- "data/cancer/TCGA_PRAD/TCGA_PRAD_raw_counts.csv"
metadata_file <- "data/cancer/TCGA_PRAD/TCGA_PRAD_sample_metadata.csv"
candidate_file <- "results/development/final_candidates/fetal_high_adult_suppressed_high_confidence.csv"
original_file <- "results/cancer/TCGA_PRAD/TCGA_PRAD_all_DESeq2.csv"

outdir <- "revision_2026_12_26/results/tcga"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

counts <- fread(counts_file)
metadata <- fread(metadata_file)
candidates <- fread(candidate_file)

# Identify patients with both tumour and normal samples
metadata[, patient_id := substr(sample_id, 1, 12)]

tumour <- metadata[sample_type == "Primary Tumor"]
normal <- metadata[sample_type == "Solid Tissue Normal"]

paired_ids <- intersect(unique(tumour$patient_id),
                        unique(normal$patient_id))

# Select one tumour sample per patient:
# Prefer 01A when duplicate tumour samples exist.
tumour[, vial := substr(sample_id, 14, 16)]
tumour[, priority := fifelse(vial == "01A", 1L, 2L)]
setorder(tumour, patient_id, priority, sample_id)
tumour <- tumour[patient_id %in% paired_ids, .SD[1], by = patient_id]

normal <- normal[patient_id %in% paired_ids]
normal <- normal[!duplicated(patient_id)]

selected <- rbind(
  tumour[, .(patient_id, sample_id, condition = "Tumor")],
  normal[, .(patient_id, sample_id, condition = "Normal")]
)

setorder(selected, patient_id, condition)

stopifnot(
  nrow(selected) == 2 * length(paired_ids),
  all(selected[, .N, by = patient_id]$N == 2)
)

cat("Matched patients:", length(paired_ids), "\n")
cat("Selected samples:", nrow(selected), "\n")

# Confirm sample columns exist
stopifnot(all(selected$sample_id %in% names(counts)))

# Build raw count matrix
sample_columns <- selected$sample_id

count_matrix <- as.matrix(counts[, ..sample_columns])
rownames(count_matrix) <- counts$gene_id
storage.mode(count_matrix) <- "integer"

# Reorder metadata to match count matrix
coldata <- as.data.frame(selected)
rownames(coldata) <- coldata$sample_id
coldata <- coldata[colnames(count_matrix), , drop = FALSE]

coldata$patient_id <- factor(coldata$patient_id)
coldata$condition <- factor(coldata$condition,
                            levels = c("Normal", "Tumor"))

stopifnot(identical(rownames(coldata), colnames(count_matrix)))

# Original low-expression filtering rule
keep <- rowSums(count_matrix >= 10) >= 5
count_matrix <- count_matrix[keep, , drop = FALSE]

gene_info <- as.data.frame(counts[, .(gene_id, gene_name, gene_type)])
gene_info <- gene_info[!duplicated(gene_info$gene_id), ]

cat("Genes retained after filtering:", nrow(count_matrix), "\n")

# Paired DESeq2 model
dds <- DESeqDataSetFromMatrix(
  countData = count_matrix,
  colData = coldata,
  design = ~ patient_id + condition
)


dds <- DESeq(dds)

# ------------------------------------------------------------
# DESeq2 beta-convergence quality-control audit
# ------------------------------------------------------------

beta_conv <- as.data.frame(S4Vectors::mcols(dds)$betaConv)
failed_idx <- which(is.na(beta_conv[[1]]) | !beta_conv[[1]])

failed_ids <- rownames(dds)[failed_idx]

failed_genes <- data.table(
  gene_id = failed_ids
)

failed_genes <- merge(
  failed_genes,
  unique(as.data.table(gene_info)[, .(gene_id, gene_name)]),
  by = "gene_id",
  all.x = TRUE
)

candidate_names <- unique(candidates$GENE)

failed_genes[, Is_developmental_candidate :=
  gene_name %in% candidate_names]

fwrite(
  failed_genes,
  file.path(outdir, "TCGA_paired_beta_convergence_failures.csv")
)

cat("\\n===== DESEQ2 CONVERGENCE AUDIT =====\\n")
cat("Genes failing beta convergence:", nrow(failed_genes), "\\n")
cat("Developmental candidates among failures:",
    sum(failed_genes$Is_developmental_candidate), "\\n")
print(failed_genes)

res <- results(
  dds,
  contrast = c("condition", "Tumor", "Normal"),
  alpha = 0.05
)

res_df <- as.data.frame(res)
res_df$gene_id <- rownames(res_df)

res_df <- merge(gene_info, res_df, by = "gene_id", all.y = TRUE)
setorder(res_df, padj)

fwrite(res_df, file.path(outdir, "TCGA_paired_all_DESeq2.csv"))

# Extract developmental high-confidence candidates
candidate_res <- merge(
  as.data.table(candidates),
  as.data.table(res_df),
  by.x = "GENE",
  by.y = "gene_name",
  all.x = TRUE
)

candidate_res[, Cancer_status := fifelse(
  !is.na(padj) & padj < 0.05 & log2FoldChange > 0,
  "Reactivated",
  fifelse(
    !is.na(padj) & padj < 0.05 & log2FoldChange < 0,
    "Further_reduced",
    "Not_significant"
  )
)]

fwrite(
  candidate_res,
  file.path(outdir, "TCGA_paired_developmental_candidates.csv")
)

# Compare with original unpaired results
if (file.exists(original_file)) {
  original <- fread(original_file)
  paired_dt <- as.data.table(res_df)

  comparison <- merge(
    original[, .(gene_name, unpaired_log2FC = log2FoldChange,
                 unpaired_padj = padj)],
    paired_dt[, .(gene_name, paired_log2FC = log2FoldChange,
                  paired_padj = padj)],
    by = "gene_name"
  )

  comparison[, direction_agreement :=
    sign(unpaired_log2FC) == sign(paired_log2FC)]

  fwrite(
    comparison,
    file.path(outdir, "TCGA_paired_vs_unpaired_comparison.csv")
  )

  cat("Direction agreement:",
      mean(comparison$direction_agreement, na.rm = TRUE), "\n")
}

cat("\nPaired DESeq2 results:\n")
cat("Significant genes:", sum(res_df$padj < 0.05, na.rm = TRUE), "\n")
cat("Reactivated candidates:",
    sum(candidate_res$Cancer_status == "Reactivated"), "\n")
cat("Further-reduced candidates:",
    sum(candidate_res$Cancer_status == "Further_reduced"), "\n")

cat("\nPaired analysis completed.\n")
