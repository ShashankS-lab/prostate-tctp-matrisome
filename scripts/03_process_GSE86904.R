# ============================================================
# GSE86904 - Developmental prostate epithelial analysis
# Using GEO processed series-matrix expression data
#
# GSM2310176 = FC: pooled fetal prostate epithelial profile
# GSM2310177-183 = SC: adult tubule-initiating cells
# GSM2310184-190 = PC: adult basal cells
# GSM2310191-194 = LC: adult luminal cells
#
# IMPORTANT:
# Fetal material is represented by one pooled expression profile.
# Comparisons are therefore descriptive; no fetal-vs-adult
# statistical DE p-values/FDR are calculated.
# ============================================================

library(data.table)
library(dplyr)
library(AnnotationDbi)
library(hgu133plus2.db)
library(MatrisomeAnalyzeR)

infile <- "data/fetal/GSE86904/GSE86904_series_matrix.txt.gz"
outdir <- "results/development/GSE86904"

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

cat("Reading GEO processed series matrix...\n")

# ------------------------------------------------------------
# Locate expression table inside GEO series matrix
# ------------------------------------------------------------

con <- gzfile(infile, "rt")
lines <- readLines(con)
close(con)

begin <- grep("!series_matrix_table_begin", lines)
end   <- grep("!series_matrix_table_end", lines)

if (length(begin) != 1 || length(end) != 1) {
  stop("Could not uniquely identify GEO expression table.")
}

expr_lines <- lines[(begin + 1):(end - 1)]

expr <- fread(
  text = paste(expr_lines, collapse = "\n"),
  sep = "\t",
  header = TRUE,
  quote = "\"",
  data.table = FALSE,
  check.names = FALSE
)

cat(
  "Expression matrix:",
  nrow(expr),
  "probe sets x",
  ncol(expr) - 1,
  "samples\n"
)

if (ncol(expr) - 1 != 19) {
  stop("Expected exactly 19 expression samples.")
}

names(expr)[1] <- "PROBEID"


# ------------------------------------------------------------
# Define sample groups
# ------------------------------------------------------------

FC <- "GSM2310176"

SC <- paste0(
  "GSM",
  2310177:2310183
)

PC <- paste0(
  "GSM",
  2310184:2310190
)

LC <- paste0(
  "GSM",
  2310191:2310194
)

expected_samples <- c(FC, SC, PC, LC)

if (!all(expected_samples %in% colnames(expr))) {
  stop("One or more expected GSM samples are missing.")
}

metadata <- data.frame(
  Sample = expected_samples,
  Group = c(
    "FC",
    rep("SC", 7),
    rep("PC", 7),
    rep("LC", 4)
  )
)

cat("\nSample groups:\n")
print(table(metadata$Group))

write.csv(
  metadata,
  file.path(outdir, "GSE86904_sample_metadata.csv"),
  row.names = FALSE
)


# ------------------------------------------------------------
# Convert expression columns to numeric
# ------------------------------------------------------------

expr[expected_samples] <- lapply(
  expr[expected_samples],
  as.numeric
)


# ------------------------------------------------------------
# Map Affymetrix GPL570 probe IDs to gene symbols
# ------------------------------------------------------------

cat("\nMapping probes to gene symbols...\n")

annotation <- AnnotationDbi::select(
  hgu133plus2.db,
  keys = expr$PROBEID,
  keytype = "PROBEID",
  columns = "SYMBOL"
)

annotation <- annotation %>%
  filter(
    !is.na(SYMBOL),
    SYMBOL != ""
  ) %>%
  distinct(PROBEID, SYMBOL)

annot_expr <- inner_join(
  annotation,
  expr,
  by = "PROBEID"
)

cat(
  "Annotated probe-symbol mappings:",
  nrow(annot_expr),
  "\n"
)


# ------------------------------------------------------------
# Collapse multiple probes to gene-symbol level
#
# Series-matrix values are already on log2 expression scale.
# Mean expression is used for multiple probes mapping to a gene.
# ------------------------------------------------------------

gene_expr <- annot_expr %>%
  dplyr::select(-PROBEID) %>%
  group_by(SYMBOL) %>%
  summarise(
    across(
      all_of(expected_samples),
      ~ mean(.x, na.rm = TRUE)
    ),
    .groups = "drop"
  )

names(gene_expr)[1] <- "GENE"

cat(
  "Unique gene symbols:",
  nrow(gene_expr),
  "\n"
)


# ------------------------------------------------------------
# Calculate fetal and adult epithelial expression
# ------------------------------------------------------------

gene_summary <- gene_expr %>%
  mutate(

    FC_expr = .data[[FC]],

    SC_mean = rowMeans(
      as.matrix(dplyr::select(., all_of(SC))),
      na.rm = TRUE
    ),

    PC_mean = rowMeans(
      as.matrix(dplyr::select(., all_of(PC))),
      na.rm = TRUE
    ),

    LC_mean = rowMeans(
      as.matrix(dplyr::select(., all_of(LC))),
      na.rm = TRUE
    )
  )


# Equal weighting of the three adult epithelial populations

gene_summary <- gene_summary %>%
  mutate(

    Adult_mean = (
      SC_mean +
      PC_mean +
      LC_mean
    ) / 3,

    log2_FC_vs_SC =
      FC_expr - SC_mean,

    log2_FC_vs_PC =
      FC_expr - PC_mean,

    log2_FC_vs_LC =
      FC_expr - LC_mean,

    log2_FC_vs_Adult =
      FC_expr - Adult_mean
  )


# ------------------------------------------------------------
# Matrisome annotation
# ------------------------------------------------------------

cat("\nAnnotating matrisome genes...\n")

annotated <- matriannotate(
  data = as.data.frame(gene_summary),
  gene.column = "GENE",
  species = "human"
)

matrisome <- annotated %>%
  filter(
    `Annotated Matrisome Division` != "Non-matrisome"
  )

matrisome_ranked <- matrisome %>%
  arrange(
    desc(log2_FC_vs_Adult)
  )


# ------------------------------------------------------------
# Save results
# ------------------------------------------------------------

write.csv(
  gene_expr,
  file.path(
    outdir,
    "GSE86904_gene_expression_processed.csv"
  ),
  row.names = FALSE
)

write.csv(
  gene_summary,
  file.path(
    outdir,
    "GSE86904_all_genes_summary.csv"
  ),
  row.names = FALSE
)

write.csv(
  matrisome,
  file.path(
    outdir,
    "GSE86904_matrisome.csv"
  ),
  row.names = FALSE
)

write.csv(
  matrisome_ranked,
  file.path(
    outdir,
    "GSE86904_matrisome_ranked_FC_vs_adult.csv"
  ),
  row.names = FALSE
)


# ------------------------------------------------------------
# Summary
# ------------------------------------------------------------

cat("\n========== GSE86904 SUMMARY ==========\n")

cat(
  "\nGene-level genes:",
  nrow(gene_expr),
  "\n"
)

cat(
  "Matrisome rows:",
  nrow(matrisome),
  "\n"
)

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

cat(
  "\nTop fetal epithelial-enriched matrisome entries:\n"
)

print(
  matrisome_ranked %>%
    dplyr::select(
      `Annotated Gene`,
      `Annotated Matrisome Division`,
      `Annotated Matrisome Category`,
      FC_expr,
      SC_mean,
      PC_mean,
      LC_mean,
      Adult_mean,
      log2_FC_vs_Adult
    ) %>%
    head(20)
)

cat("\nAnalysis complete.\n")
