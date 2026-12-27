library(data.table)
library(dplyr)

# Read original developmental datasets
g1 <- fread("results/development/GSE25018/GSE25018_matrisome.csv",
            data.table = FALSE)

g3 <- fread("results/development/GSE86904/GSE86904_matrisome.csv",
            data.table = FALSE)

fa <- fread("results/development/fetal_vs_adult/GSE86904_fetal_high_adult_suppressed.csv",
            data.table = FALSE)

original52 <- fread("results/development/final_candidates/fetal_high_adult_suppressed_high_confidence.csv",
                    data.table = FALSE)

# Prepare gene-level fold changes
d1 <- g1 %>%
  transmute(
    GENE = `Annotated Gene`,
    GSE25018_log2FC = log2_EMB_vs_NPF
  ) %>%
  distinct(GENE, .keep_all = TRUE)

d3 <- g3 %>%
  transmute(
    GENE = `Annotated Gene`,
    GSE86904_log2FC = log2_FC_vs_Adult
  ) %>%
  distinct(GENE, .keep_all = TRUE)

# Recalculate strong consensus using only two datasets
two_dataset <- full_join(d1, d3, by = "GENE") %>%
  mutate(
    Strong_GSE25018 = !is.na(GSE25018_log2FC) & GSE25018_log2FC >= 1,
    Strong_GSE86904 = !is.na(GSE86904_log2FC) & GSE86904_log2FC >= 1,
    Strong_support_two = as.integer(Strong_GSE25018) +
                         as.integer(Strong_GSE86904)
  )

# Both remaining datasets must meet log2FC >= 1
highconf_two <- two_dataset %>%
  filter(Strong_support_two == 2)

# Intersect with the unchanged epithelial shortlist
fa2 <- fa %>%
  rename(GENE = `Annotated Gene`) %>%
  distinct(GENE, .keep_all = TRUE)

sensitivity_candidates <- fa2 %>%
  inner_join(highconf_two, by = "GENE") %>%
  arrange(desc(log2_FC_vs_Adult))

# Compare against the original 52 candidates
original_genes <- unique(original52$GENE)
sensitivity_genes <- unique(sensitivity_candidates$GENE)

retained <- intersect(original_genes, sensitivity_genes)
lost <- setdiff(original_genes, sensitivity_genes)
additional <- setdiff(sensitivity_genes, original_genes)

# Save separately; do not overwrite original results
outdir <- "revision_2026_12_26/sensitivity_excluding_GSE90772"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

fwrite(two_dataset,
       file.path(outdir, "two_dataset_gene_support.csv"))

fwrite(highconf_two,
       file.path(outdir, "high_confidence_without_GSE90772.csv"))

fwrite(sensitivity_candidates,
       file.path(outdir, "revised_epithelial_candidate_set.csv"))

fwrite(data.frame(GENE = retained),
       file.path(outdir, "retained_from_original_52.csv"))

fwrite(data.frame(GENE = lost),
       file.path(outdir, "lost_from_original_52.csv"))

fwrite(data.frame(GENE = additional),
       file.path(outdir, "additional_candidates.csv"))

cat("\n===== SENSITIVITY ANALYSIS: GSE90772 EXCLUDED =====\n")
cat("Original shortlist:", length(original_genes), "\n")
cat("Revised shortlist:", length(sensitivity_genes), "\n")
cat("Original genes retained:", length(retained), "\n")
cat("Original genes lost:", length(lost), "\n")
cat("Additional genes:", length(additional), "\n")

cat("\nRetained genes:\n")
print(retained)

cat("\nLost genes:\n")
print(lost)

cat("\nAdditional genes:\n")
print(additional)

cat("\nOutputs saved in:", outdir, "\n")
