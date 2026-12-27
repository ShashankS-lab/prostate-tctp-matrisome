library(dplyr)


f <- "revision_2026_12_26/results/tcga/TCGA_DMRS_7_vs_8_gene_sample_scores.csv"
d <- read.csv(f)

# Compare top 1%, 5%, and 10% COL2A1 samples
for (q in c(0.90, 0.95, 0.99)) {
  cutoff <- quantile(d$COL2A1_log2TPM, q, na.rm=TRUE)
  sub <- d %>% filter(COL2A1_log2TPM <= cutoff)

  cat("\n===== EXCLUDING TOP", (1-q)*100, "% COL2A1 SAMPLES =====\n")
  cat("Cutoff:", cutoff, "\n")
  cat("Samples retained:", nrow(sub), "\n")

  cat("8-gene vs 7-gene score correlation:\n")
  print(cor(sub$DMRS_8_gene, sub$DMRS_7_gene,
            method="spearman", use="complete.obs"))

  cat("TPT1 correlation, 8-gene:\n")
  print(cor.test(sub$DMRS_8_gene, sub$TPT1_log2TPM,
                 method="spearman", exact=FALSE))

  cat("TPT1 correlation, 7-gene:\n")
  print(cor.test(sub$DMRS_7_gene, sub$TPT1_log2TPM,
                 method="spearman", exact=FALSE))
}
