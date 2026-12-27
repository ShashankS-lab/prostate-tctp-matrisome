suppressPackageStartupMessages({
  library(dplyr)
})

cat("=== TCGA-PRAD clinical validation ===\n\n")

# ------------------------------------------------------------
# Paths
# ------------------------------------------------------------

tpm_file <- "data/cancer/TCGA_PRAD/TCGA_PRAD_TPM.csv"
meta_file <- "data/cancer/TCGA_PRAD/TCGA_PRAD_sample_metadata.csv"
clinical_file <- "data/cancer/TCGA_PRAD/TCGA_PRAD_clinical.csv"

outdir <- "results/cancer/TCGA_PRAD/clinical_validation"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# Genes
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

progression_genes <- c(
  "DTL",
  "CTHRC1",
  "THBS3",
  "COL1A1",
  "MST1",
  "THBS2",
  "COL2A1",
  "CRISPLD1"
)

genes <- c("TPT1", reactivated_genes)

# ------------------------------------------------------------
# Read data
# ------------------------------------------------------------

tpm <- read.csv(
  tpm_file,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

meta <- read.csv(
  meta_file,
  stringsAsFactors = FALSE
)

clinical <- read.csv(
  clinical_file,
  stringsAsFactors = FALSE
)

cat("Clinical cases:", nrow(clinical), "\n")

# ------------------------------------------------------------
# Identify gene-symbol column
# ------------------------------------------------------------

gene_col <- "gene_name"

cat("TPM gene column:", gene_col, "\n")

# Remove rows without gene symbols
tpm <- tpm[
  !is.na(tpm[[gene_col]]) &
  tpm[[gene_col]] != "",
]

# Ensure unique gene symbols
tpm <- tpm[
  !duplicated(tpm[[gene_col]]),
]

rownames(tpm) <- tpm[[gene_col]]

# Remove annotation columns, leaving expression only
tpm <- tpm[
  ,
  !colnames(tpm) %in% c("gene_id", "gene_name", "gene_type"),
  drop = FALSE
]

# ------------------------------------------------------------
# Primary tumors only
# ------------------------------------------------------------

tumor_meta <- meta %>%
  filter(sample_type == "Primary Tumor")

cat("Primary tumor expression samples:", nrow(tumor_meta), "\n")

# ------------------------------------------------------------
# Match expression columns to sample IDs
# ------------------------------------------------------------

sample_columns <- intersect(
  tumor_meta$sample_id,
  colnames(tpm)
)

cat("Matched tumor expression samples:", length(sample_columns), "\n")

# If matrix columns are case IDs instead of sample IDs,
# try matching case IDs.

if (length(sample_columns) < 400) {

  cat("Trying case-ID matching...\n")

  sample_columns <- intersect(
    tumor_meta$case_id,
    colnames(tpm)
  )
}

cat("Final matched expression columns:", length(sample_columns), "\n")

# ------------------------------------------------------------
# Build expression table
# ------------------------------------------------------------

available_genes <- intersect(genes, rownames(tpm))

cat("Genes requested:", length(genes), "\n")
cat("Genes available:", length(available_genes), "\n\n")

expr <- tpm[
  available_genes,
  sample_columns,
  drop = FALSE
]

expr <- log2(expr + 1)

expr_long <- data.frame(
  sample_column = colnames(expr),
  t(expr),
  check.names = FALSE
)

# ------------------------------------------------------------
# Link sample column to TCGA case ID
# ------------------------------------------------------------

if (all(expr_long$sample_column %in% tumor_meta$sample_id)) {

  link <- tumor_meta %>%
    select(sample_id, case_id) %>%
    rename(sample_column = sample_id)

} else {

  link <- tumor_meta %>%
    select(case_id) %>%
    distinct() %>%
    mutate(sample_column = case_id)
}

dat <- expr_long %>%
  left_join(link, by = "sample_column") %>%
  left_join(clinical, by = "case_id")

cat("Expression-clinical matched rows:", nrow(dat), "\n")
cat(
  "Rows with Gleason:",
  sum(!is.na(dat$gleason_score)),
  "\n"
)

# ------------------------------------------------------------
# Clinical group definitions
# ------------------------------------------------------------

dat <- dat %>%
  mutate(

    T_group = case_when(
      grepl("^T2", pathologic_T) ~ "T2",
      grepl("^T3|^T4", pathologic_T) ~ "T3_T4",
      TRUE ~ NA_character_
    ),

    N_group = case_when(
      pathologic_N == "N0" ~ "N0",
      pathologic_N == "N1" ~ "N1",
      TRUE ~ NA_character_
    )
  )

cat("\nT-stage groups:\n")
print(table(dat$T_group, useNA = "ifany"))

cat("\nN-stage groups:\n")
print(table(dat$N_group, useNA = "ifany"))

# ------------------------------------------------------------
# 1. Gleason analysis
# ------------------------------------------------------------

gleason_results <- lapply(
  available_genes,
  function(g) {

    x <- dat[[g]]
    y <- dat$gleason_score

    keep <- complete.cases(x, y)

    test <- cor.test(
      x[keep],
      y[keep],
      method = "spearman",
      exact = FALSE
    )

    data.frame(
      Gene = g,
      N = sum(keep),
      Spearman_rho = unname(test$estimate),
      P_value = test$p.value
    )
  }
)

gleason_results <- bind_rows(gleason_results)

gleason_results$FDR <- p.adjust(
  gleason_results$P_value,
  method = "BH"
)

gleason_results$Direction <- ifelse(
  gleason_results$Spearman_rho > 0,
  "Higher_with_Gleason",
  "Lower_with_Gleason"
)

gleason_results$Progression_gene <- ifelse(
  gleason_results$Gene %in% progression_genes,
  "Yes",
  "No"
)

# ------------------------------------------------------------
# 2. Pathological T stage
# ------------------------------------------------------------

t_results <- lapply(
  available_genes,
  function(g) {

    temp <- dat[
      !is.na(dat$T_group) &
      !is.na(dat[[g]]),
    ]

    x1 <- temp[temp$T_group == "T2", g]
    x2 <- temp[temp$T_group == "T3_T4", g]

    test <- wilcox.test(
      x2,
      x1,
      exact = FALSE
    )

    data.frame(
      Gene = g,
      T2_N = length(x1),
      T3_T4_N = length(x2),
      T2_median = median(x1),
      T3_T4_median = median(x2),
      Delta_median = median(x2) - median(x1),
      P_value = test$p.value
    )
  }
)

t_results <- bind_rows(t_results)

t_results$FDR <- p.adjust(
  t_results$P_value,
  method = "BH"
)

t_results$Direction <- ifelse(
  t_results$Delta_median > 0,
  "Higher_in_T3_T4",
  "Lower_in_T3_T4"
)

t_results$Progression_gene <- ifelse(
  t_results$Gene %in% progression_genes,
  "Yes",
  "No"
)

# ------------------------------------------------------------
# 3. Pathological N stage
# ------------------------------------------------------------

n_results <- lapply(
  available_genes,
  function(g) {

    temp <- dat[
      !is.na(dat$N_group) &
      !is.na(dat[[g]]),
    ]

    x0 <- temp[temp$N_group == "N0", g]
    x1 <- temp[temp$N_group == "N1", g]

    test <- wilcox.test(
      x1,
      x0,
      exact = FALSE
    )

    data.frame(
      Gene = g,
      N0_N = length(x0),
      N1_N = length(x1),
      N0_median = median(x0),
      N1_median = median(x1),
      Delta_median = median(x1) - median(x0),
      P_value = test$p.value
    )
  }
)

n_results <- bind_rows(n_results)

n_results$FDR <- p.adjust(
  n_results$P_value,
  method = "BH"
)

n_results$Direction <- ifelse(
  n_results$Delta_median > 0,
  "Higher_in_N1",
  "Lower_in_N1"
)

n_results$Progression_gene <- ifelse(
  n_results$Gene %in% progression_genes,
  "Yes",
  "No"
)

# ------------------------------------------------------------
# Save
# ------------------------------------------------------------

write.csv(
  gleason_results,
  file.path(outdir, "Gleason_association.csv"),
  row.names = FALSE
)

write.csv(
  t_results,
  file.path(outdir, "Pathologic_T_association.csv"),
  row.names = FALSE
)

write.csv(
  n_results,
  file.path(outdir, "Pathologic_N_association.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------
# Print significant findings
# ------------------------------------------------------------

cat("\n====================================\n")
cat("GLEASON: FDR < 0.05\n")
cat("====================================\n")

print(
  gleason_results %>%
    filter(FDR < 0.05) %>%
    arrange(FDR)
)

cat("\n====================================\n")
cat("PATHOLOGICAL T: FDR < 0.05\n")
cat("====================================\n")

print(
  t_results %>%
    filter(FDR < 0.05) %>%
    arrange(FDR)
)

cat("\n====================================\n")
cat("PATHOLOGICAL N: FDR < 0.05\n")
cat("====================================\n")

print(
  n_results %>%
    filter(FDR < 0.05) %>%
    arrange(FDR)
)

cat("\nClinical validation complete.\n")
cat("Results saved to:", outdir, "\n")
