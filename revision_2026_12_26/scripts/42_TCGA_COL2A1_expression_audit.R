suppressPackageStartupMessages(library(dplyr))


out <- "revision_2026_12_26/results/tcga"
dir.create(out, recursive=TRUE, showWarnings=FALSE)

tpm <- read.csv(
  "data/cancer/TCGA_PRAD/TCGA_PRAD_TPM.csv",
  check.names=FALSE
)

meta <- read.csv(
  "data/cancer/TCGA_PRAD/TCGA_PRAD_sample_metadata.csv",
  stringsAsFactors=FALSE
)

tpm <- tpm[
  !is.na(tpm$gene_name) & tpm$gene_name != "",
]
tpm <- tpm[!duplicated(tpm$gene_name), ]
rownames(tpm) <- tpm$gene_name

if (!"COL2A1" %in% rownames(tpm)) {
  stop("COL2A1 not found in TPM matrix")
}

meta <- meta %>%
  filter(sample_type %in% c("Primary Tumor", "Solid Tissue Normal"))

samples <- intersect(meta$sample_id, colnames(tpm))
meta <- meta[match(samples, meta$sample_id), ]

x <- as.numeric(tpm["COL2A1", samples])

dat <- data.frame(
  sample_id=samples,
  sample_type=meta$sample_type,
  TPM=x,
  log2_TPM=log2(x + 1)
)

summary_table <- dat %>%
  group_by(sample_type) %>%
  summarise(
    n=n(),
    detected_n=sum(TPM > 0, na.rm=TRUE),
    detection_percent=100*mean(TPM > 0, na.rm=TRUE),
    mean_TPM=mean(TPM, na.rm=TRUE),
    median_TPM=median(TPM, na.rm=TRUE),
    q25_TPM=quantile(TPM, 0.25, na.rm=TRUE),
    q75_TPM=quantile(TPM, 0.75, na.rm=TRUE),
    max_TPM=max(TPM, na.rm=TRUE),
    mean_log2=mean(log2_TPM, na.rm=TRUE),
    median_log2=median(log2_TPM, na.rm=TRUE),
    .groups="drop"
  )

write.csv(
  dat,
  file.path(out, "COL2A1_sample_level_TPM.csv"),
  row.names=FALSE
)

write.csv(
  summary_table,
  file.path(out, "COL2A1_TPM_group_summary.csv"),
  row.names=FALSE
)

cat("\n=== COL2A1 TPM SUMMARY ===\n")
print(summary_table)

cat("\n=== HIGHEST COL2A1 TUMOUR TPM VALUES ===\n")
print(
  head(
    dat %>% filter(sample_type=="Primary Tumor") %>%
      arrange(desc(TPM)),
    10
  )
)

cat("\nAudit completed.\n")
