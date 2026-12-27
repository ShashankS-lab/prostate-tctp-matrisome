suppressPackageStartupMessages({
  library(dplyr)
})

tpm_file <- "data/cancer/TCGA_PRAD/TCGA_PRAD_TPM.csv"
meta_file <- "data/cancer/TCGA_PRAD/TCGA_PRAD_sample_metadata.csv"
clinical_file <- "data/cancer/TCGA_PRAD/TCGA_PRAD_clinical.csv"

outdir <- "revision_2026_12_26/results/TCGA_patient_level_clinical_sensitivity"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

reactivated_genes <- c(
  "COL2A1", "CTHRC1", "CXCL14", "MST1", "THBS2",
  "IGFBP2", "CRISPLD1", "THBS3", "DTL", "COL1A1", "MDK"
)

genes <- c("TPT1", reactivated_genes)

tpm <- read.csv(tpm_file, check.names = FALSE)
meta <- read.csv(meta_file, stringsAsFactors = FALSE)
clinical <- read.csv(clinical_file, stringsAsFactors = FALSE)

tpm <- tpm[!is.na(tpm$gene_name) & tpm$gene_name != "", ]
tpm <- tpm[!duplicated(tpm$gene_name), ]
rownames(tpm) <- tpm$gene_name

tpm <- tpm[, !colnames(tpm) %in% c("gene_id", "gene_name", "gene_type"),
           drop = FALSE]

tumor_meta <- meta %>% filter(sample_type == "Primary Tumor")

sample_columns <- intersect(tumor_meta$sample_id, colnames(tpm))

if (length(sample_columns) < 400) {
  stop("Expected sample-ID matching failed; inspect metadata and TPM columns.")
}

available_genes <- intersect(genes, rownames(tpm))

expr <- tpm[available_genes, sample_columns, drop = FALSE]
expr <- log2(expr + 1)

expr_long <- data.frame(
  sample_id = colnames(expr),
  t(expr),
  check.names = FALSE
)

link <- tumor_meta %>%
  select(sample_id, case_id)

dat_sample <- expr_long %>%
  left_join(link, by = "sample_id") %>%
  inner_join(clinical, by = "case_id")

if (any(is.na(dat_sample$case_id))) {
  stop("Unmatched expression samples detected.")
}

gene_columns <- available_genes

dat_patient <- dat_sample %>%
  group_by(case_id) %>%
  summarise(
    across(all_of(gene_columns), ~ mean(.x, na.rm = TRUE)),
    .groups = "drop"
  ) %>%
  left_join(clinical, by = "case_id")

stopifnot(nrow(dat_patient) == length(unique(dat_patient$case_id)))

dat_patient <- dat_patient %>%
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

cat("Expression sample rows:", nrow(dat_sample), "\n")
cat("Unique patient rows:", nrow(dat_patient), "\n")
cat("Genes analysed:", length(available_genes), "\n")

gleason_results <- bind_rows(lapply(available_genes, function(g) {
  keep <- complete.cases(dat_patient[[g]], dat_patient$gleason_score)
  test <- cor.test(
    dat_patient[[g]][keep],
    dat_patient$gleason_score[keep],
    method = "spearman",
    exact = FALSE
  )
  data.frame(
    Gene = g,
    N = sum(keep),
    Spearman_rho = unname(test$estimate),
    P_value = test$p.value
  )
}))

gleason_results$FDR <- p.adjust(gleason_results$P_value, method = "BH")

t_results <- bind_rows(lapply(available_genes, function(g) {
  temp <- dat_patient[!is.na(dat_patient$T_group) &
                      !is.na(dat_patient[[g]]), ]
  x1 <- temp[[g]][temp$T_group == "T2"]
  x2 <- temp[[g]][temp$T_group == "T3_T4"]
  test <- wilcox.test(x2, x1, exact = FALSE)
  data.frame(
    Gene = g,
    T2_N = length(x1),
    T3_T4_N = length(x2),
    T2_median = median(x1),
    T3_T4_median = median(x2),
    Delta_median = median(x2) - median(x1),
    P_value = test$p.value
  )
}))

t_results$FDR <- p.adjust(t_results$P_value, method = "BH")

n_results <- bind_rows(lapply(available_genes, function(g) {
  temp <- dat_patient[!is.na(dat_patient$N_group) &
                      !is.na(dat_patient[[g]]), ]
  x0 <- temp[[g]][temp$N_group == "N0"]
  x1 <- temp[[g]][temp$N_group == "N1"]
  test <- wilcox.test(x1, x0, exact = FALSE)
  data.frame(
    Gene = g,
    N0_N = length(x0),
    N1_N = length(x1),
    N0_median = median(x0),
    N1_median = median(x1),
    Delta_median = median(x1) - median(x0),
    P_value = test$p.value
  )
}))

n_results$FDR <- p.adjust(n_results$P_value, method = "BH")

write.csv(gleason_results, file.path(outdir, "Gleason_patient_level.csv"),
          row.names = FALSE)
write.csv(t_results, file.path(outdir, "Pathologic_T_patient_level.csv"),
          row.names = FALSE)
write.csv(n_results, file.path(outdir, "Pathologic_N_patient_level.csv"),
          row.names = FALSE)

cat("\nPatient-level sensitivity analysis complete.\n")
cat("\nTPT1 results:\n")
print(gleason_results %>% filter(Gene == "TPT1"))
print(t_results %>% filter(Gene == "TPT1"))
print(n_results %>% filter(Gene == "TPT1"))

cat("\nResults saved in:", outdir, "\n")
