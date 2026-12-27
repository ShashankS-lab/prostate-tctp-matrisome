# ============================================================
# GSE25018 developmental prostate analysis
# EMB = fetal prostate
# NPF = normal adult prostate fibroblasts
# CAF = prostate cancer-associated fibroblasts
#
# IMPORTANT:
# One library per condition -> descriptive analysis only.
# No differential-expression p-values are calculated.
# ============================================================

library(data.table)
library(dplyr)
library(MatrisomeAnalyzeR)

raw_dir <- "data/fetal/GSE25018/raw"
out_dir <- "results/development/GSE25018"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cols <- c(
  "number_seen", "tag", "hittype", "numberhits",
  "chromosome", "position", "strand", "class",
  "name", "type", "UG", "GENE", "GENE_ID",
  "CHR", "CYTOBAND", "DESCRIPTION", "SIZE"
)

read_tag_file <- function(file, has_header = TRUE) {

  x <- fread(
    file,
    header = has_header,
    fill = TRUE,
    showProgress = FALSE
  )

  if (!has_header) {
    setnames(x, cols)
  }

  x
}

cat("Reading GSE25018 files...\n")

CAF <- read_tag_file(
  file.path(raw_dir, "GSM614543_CAFannotfinal.txt.gz"),
  TRUE
)

NPF <- read_tag_file(
  file.path(raw_dir, "GSM614544_NPFannotfinal.txt.gz"),
  FALSE
)

EMB <- read_tag_file(
  file.path(raw_dir, "GSM614545_EMBannotfinal.txt.gz"),
  TRUE
)

cat("Raw rows:\n")
cat("EMB:", nrow(EMB), "\n")
cat("NPF:", nrow(NPF), "\n")
cat("CAF:", nrow(CAF), "\n")


# ------------------------------------------------------------
# Convert tag-level data to gene-level counts
# ------------------------------------------------------------

gene_counts <- function(x, sample_name) {

  x <- x %>%
    mutate(
      number_seen = as.numeric(number_seen),
      GENE = trimws(as.character(GENE))
    ) %>%
    filter(
      !is.na(GENE),
      GENE != "",
      GENE != "N/A",
      !is.na(number_seen)
    )

  gene <- x %>%
    group_by(GENE) %>%
    summarise(
      count = sum(number_seen, na.rm = TRUE),
      .groups = "drop"
    )

  total <- sum(gene$count)

  gene <- gene %>%
    mutate(
      TPM_tag = (count / total) * 1e6
    )

  names(gene)[2:3] <- c(
    paste0(sample_name, "_count"),
    paste0(sample_name, "_TPM")
  )

  return(gene)
}


EMB_gene <- gene_counts(EMB, "EMB")
NPF_gene <- gene_counts(NPF, "NPF")
CAF_gene <- gene_counts(CAF, "CAF")


# ------------------------------------------------------------
# Merge samples
# ------------------------------------------------------------

merged <- full_join(EMB_gene, NPF_gene, by = "GENE") %>%
  full_join(CAF_gene, by = "GENE")

merged[is.na(merged)] <- 0


# ------------------------------------------------------------
# Add matrisome annotation
# ------------------------------------------------------------

annotated <- matriannotate(
  data = as.data.frame(merged),
  gene.column = "GENE",
  species = "human"
)

matrisome <- annotated %>%
  filter(`Annotated Matrisome Division` != "Non-matrisome")


# ------------------------------------------------------------
# Descriptive expression ratios
# pseudocount prevents log2(0)
# ------------------------------------------------------------

pseudo <- 1

matrisome <- matrisome %>%
  mutate(
    log2_EMB_vs_NPF =
      log2((EMB_TPM + pseudo) / (NPF_TPM + pseudo)),

    log2_CAF_vs_NPF =
      log2((CAF_TPM + pseudo) / (NPF_TPM + pseudo)),

    log2_EMB_vs_CAF =
      log2((EMB_TPM + pseudo) / (CAF_TPM + pseudo))
  )


# ------------------------------------------------------------
# Save outputs
# ------------------------------------------------------------

write.csv(
  merged,
  file.path(out_dir, "GSE25018_all_genes.csv"),
  row.names = FALSE
)

write.csv(
  matrisome,
  file.path(out_dir, "GSE25018_matrisome.csv"),
  row.names = FALSE
)

matrisome_ranked <- matrisome %>%
  arrange(desc(log2_EMB_vs_NPF))

write.csv(
  matrisome_ranked,
  file.path(out_dir, "GSE25018_matrisome_ranked_EMB_vs_NPF.csv"),
  row.names = FALSE
)


# ------------------------------------------------------------
# Summary
# ------------------------------------------------------------

cat("\n========== GSE25018 SUMMARY ==========\n")

cat("Gene-level genes:\n")
cat("EMB:", nrow(EMB_gene), "\n")
cat("NPF:", nrow(NPF_gene), "\n")
cat("CAF:", nrow(CAF_gene), "\n")

cat("\nMerged genes:", nrow(merged), "\n")
cat("Matrisome rows:", nrow(matrisome), "\n")

cat("\nMatrisome divisions:\n")
print(table(matrisome$`Annotated Matrisome Division`))

cat("\nMatrisome categories:\n")
print(table(matrisome$`Annotated Matrisome Category`))

cat("\nTop fetal-enriched matrisome entries:\n")

print(
  matrisome_ranked %>%
    select(
      `Annotated Gene`,
      `Annotated Matrisome Division`,
      `Annotated Matrisome Category`,
      EMB_TPM,
      NPF_TPM,
      CAF_TPM,
      log2_EMB_vs_NPF
    ) %>%
    head(20)
)

cat("\nAnalysis complete.\n")
