suppressPackageStartupMessages({
  library(dplyr)
})


outdir <- "revision_2026_12_26/results/tcga"
dir.create(outdir, recursive=TRUE, showWarnings=FALSE)

tpm <- read.csv(
  "data/cancer/TCGA_PRAD/TCGA_PRAD_TPM.csv",
  check.names=FALSE
)

meta <- read.csv(
  "data/cancer/TCGA_PRAD/TCGA_PRAD_sample_metadata.csv",
  stringsAsFactors=FALSE
)

clinical <- read.csv(
  "data/cancer/TCGA_PRAD/TCGA_PRAD_clinical.csv",
  stringsAsFactors=FALSE
)

genes8 <- c(
  "DTL","CTHRC1","THBS3","COL1A1",
  "MST1","THBS2","COL2A1","CRISPLD1"
)

genes7 <- setdiff(genes8, "COL2A1")

tpm <- tpm[
  !is.na(tpm$gene_name) & tpm$gene_name != "",
]
tpm <- tpm[!duplicated(tpm$gene_name),]
rownames(tpm) <- tpm$gene_name

tumour_meta <- meta %>%
  filter(sample_type=="Primary Tumor")

samples <- intersect(tumour_meta$sample_id, colnames(tpm))

if(length(samples)!=501) {
  stop(paste("Expected 501 primary tumours; found",length(samples)))
}

expr <- log2(
  as.matrix(tpm[c(genes8,"TPT1"),samples,drop=FALSE]) + 1
)

# Gene-wise standardisation across the same 501 tumours
z8 <- t(scale(t(expr[genes8,,drop=FALSE])))
z7 <- z8[genes7,,drop=FALSE]

score8 <- colMeans(z8)
score7 <- colMeans(z7)

score_df <- data.frame(
  sample_id=samples,
  DMRS_8_gene=as.numeric(score8),
  DMRS_7_gene=as.numeric(score7),
  COL2A1_log2TPM=as.numeric(expr["COL2A1",]),
  TPT1_log2TPM=as.numeric(expr["TPT1",])
)

score_df <- score_df %>%
  left_join(
    tumour_meta %>% select(sample_id,case_id),
    by="sample_id"
  ) %>%
  left_join(clinical,by="case_id") %>%
  mutate(
    T_group=case_when(
      grepl("^T2",pathologic_T) ~ "T2",
      grepl("^T3|^T4",pathologic_T) ~ "T3/T4",
      TRUE ~ NA_character_
    ),
    N_group=case_when(
      pathologic_N=="N0" ~ "N0",
      pathologic_N=="N1" ~ "N1",
      TRUE ~ NA_character_
    )
  )

write.csv(
  score_df,
  file.path(outdir,"TCGA_DMRS_7_vs_8_gene_sample_scores.csv"),
  row.names=FALSE
)

cat("\n=== SCORE DISTRIBUTIONS ===\n")
print(summary(score_df[,c("DMRS_8_gene","DMRS_7_gene")]))

cat("\n=== CORRELATION BETWEEN SCORES ===\n")
print(cor.test(score_df$DMRS_8_gene,score_df$DMRS_7_gene,
               method="spearman",exact=FALSE))

cat("\n=== COL2A1 CONTRIBUTION ===\n")
print(cor.test(score_df$COL2A1_log2TPM,
               score_df$DMRS_7_gene,
               method="spearman",exact=FALSE))

cat("\n=== TPT1 CORRELATIONS ===\n")
for(v in c("DMRS_8_gene","DMRS_7_gene")) {
  cat("\n",v,"\n")
  print(cor.test(score_df[[v]],score_df$TPT1_log2TPM,
                 method="spearman",exact=FALSE))
}

cat("\n=== GLEASON CORRELATIONS ===\n")
for(v in c("DMRS_8_gene","DMRS_7_gene")) {
  cat("\n",v,"\n")
  print(cor.test(score_df[[v]],score_df$gleason_score,
                 method="spearman",exact=FALSE))
}

cat("\n=== T STAGE COMPARISON ===\n")
for(v in c("DMRS_8_gene","DMRS_7_gene")) {
  cat("\n",v,"\n")
  d <- score_df %>% filter(!is.na(T_group))
  print(wilcox.test(d[[v]] ~ d$T_group))
}

cat("\n=== N STAGE COMPARISON ===\n")
for(v in c("DMRS_8_gene","DMRS_7_gene")) {
  cat("\n",v,"\n")
  d <- score_df %>% filter(!is.na(N_group))
  print(wilcox.test(d[[v]] ~ d$N_group))
}

cat("\n=== COL2A1 EXTREME EXPRESSION SAMPLES ===\n")
print(
  score_df %>%
    arrange(desc(COL2A1_log2TPM)) %>%
    select(sample_id,COL2A1_log2TPM,DMRS_8_gene,DMRS_7_gene) %>%
    head(15)
)

cat("\nAnalysis completed.\n")
