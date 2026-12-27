library(data.table)
library(dplyr)

cat("Reading developmental matrisome datasets...\n")

g25018 <- fread(
  "results/development/GSE25018/GSE25018_matrisome.csv",
  data.table = FALSE
)

g90772 <- fread(
  "results/development/GSE90772/GSE90772_matrisome.csv",
  data.table = FALSE
)

g86904 <- fread(
  "results/development/GSE86904/GSE86904_matrisome.csv",
  data.table = FALSE
)

cat("GSE25018:", nrow(g25018), "rows\n")
cat("GSE90772:", nrow(g90772), "rows\n")
cat("GSE86904:", nrow(g86904), "rows\n")


# ------------------------------------------------------------
# Keep gene, matrisome classification and developmental effect
# ------------------------------------------------------------

d1 <- g25018 %>%
  transmute(
    GENE = `Annotated Gene`,
    Division = `Annotated Matrisome Division`,
    Category = `Annotated Matrisome Category`,
    GSE25018_log2FC = log2_EMB_vs_NPF
  ) %>%
  distinct(GENE, .keep_all = TRUE)

d2 <- g90772 %>%
  transmute(
    GENE = `Annotated Gene`,
    GSE90772_log2FC = log2_EPF_vs_CAF
  ) %>%
  distinct(GENE, .keep_all = TRUE)

d3 <- g86904 %>%
  transmute(
    GENE = `Annotated Gene`,
    GSE86904_log2FC = log2_FC_vs_Adult
  ) %>%
  distinct(GENE, .keep_all = TRUE)


# ------------------------------------------------------------
# Combine datasets
# ------------------------------------------------------------

consensus <- full_join(d1, d2, by = "GENE") %>%
  full_join(d3, by = "GENE")


# Recover matrisome classification if gene was absent from GSE25018

classification <- bind_rows(
  g25018 %>%
    transmute(
      GENE = `Annotated Gene`,
      Division = `Annotated Matrisome Division`,
      Category = `Annotated Matrisome Category`
    ),
  g90772 %>%
    transmute(
      GENE = `Annotated Gene`,
      Division = `Annotated Matrisome Division`,
      Category = `Annotated Matrisome Category`
    ),
  g86904 %>%
    transmute(
      GENE = `Annotated Gene`,
      Division = `Annotated Matrisome Division`,
      Category = `Annotated Matrisome Category`
    )
) %>%
  filter(!is.na(GENE), GENE != "") %>%
  distinct(GENE, .keep_all = TRUE)

consensus <- consensus %>%
  dplyr::select(
    -Division,
    -Category
  ) %>%
  left_join(
    classification,
    by = "GENE"
  )


# ------------------------------------------------------------
# Determine presence and fetal-enriched direction
# ------------------------------------------------------------

consensus <- consensus %>%
  mutate(

    Present_GSE25018 = !is.na(GSE25018_log2FC),
    Present_GSE90772 = !is.na(GSE90772_log2FC),
    Present_GSE86904 = !is.na(GSE86904_log2FC),

    Datasets_present =
      Present_GSE25018 +
      Present_GSE90772 +
      Present_GSE86904,

    Fetal_enriched_GSE25018 =
      !is.na(GSE25018_log2FC) &
      GSE25018_log2FC > 0,

    Fetal_enriched_GSE90772 =
      !is.na(GSE90772_log2FC) &
      GSE90772_log2FC > 0,

    Fetal_enriched_GSE86904 =
      !is.na(GSE86904_log2FC) &
      GSE86904_log2FC > 0,

    Fetal_support =
      Fetal_enriched_GSE25018 +
      Fetal_enriched_GSE90772 +
      Fetal_enriched_GSE86904
  )


# ------------------------------------------------------------
# Stronger developmental enrichment
#
# log2FC >= 1 = at least ~2-fold developmental enrichment
# within the corresponding dataset.
# ------------------------------------------------------------

consensus <- consensus %>%
  mutate(

    Strong_GSE25018 =
      !is.na(GSE25018_log2FC) &
      GSE25018_log2FC >= 1,

    Strong_GSE90772 =
      !is.na(GSE90772_log2FC) &
      GSE90772_log2FC >= 1,

    Strong_GSE86904 =
      !is.na(GSE86904_log2FC) &
      GSE86904_log2FC >= 1,

    Strong_fetal_support =
      Strong_GSE25018 +
      Strong_GSE90772 +
      Strong_GSE86904
  )


# ------------------------------------------------------------
# Consensus classes
# ------------------------------------------------------------

consensus <- consensus %>%
  mutate(
    Consensus_class = case_when(

      Strong_fetal_support >= 2 ~
        "High-confidence developmental",

      Fetal_support >= 2 ~
        "Supported developmental",

      Strong_fetal_support == 1 ~
        "Dataset-specific strong",

      Fetal_support == 1 ~
        "Dataset-specific weak",

      TRUE ~
        "Not fetal-enriched"
    )
  )


# ------------------------------------------------------------
# Sort
# ------------------------------------------------------------

consensus <- consensus %>%
  arrange(
    desc(Strong_fetal_support),
    desc(Fetal_support),
    desc(Datasets_present)
  )


# ------------------------------------------------------------
# Main developmental signature
#
# Require fetal enrichment in at least 2 independent datasets.
# ------------------------------------------------------------

developmental_signature <- consensus %>%
  filter(
    Fetal_support >= 2
  )

high_confidence <- consensus %>%
  filter(
    Strong_fetal_support >= 2
  )


# ------------------------------------------------------------
# Save
# ------------------------------------------------------------

outdir <- "results/development/consensus"

dir.create(
  outdir,
  recursive = TRUE,
  showWarnings = FALSE
)

write.csv(
  consensus,
  file.path(
    outdir,
    "developmental_matrisome_all_genes.csv"
  ),
  row.names = FALSE
)

write.csv(
  developmental_signature,
  file.path(
    outdir,
    "developmental_matrisome_signature.csv"
  ),
  row.names = FALSE
)

write.csv(
  high_confidence,
  file.path(
    outdir,
    "developmental_matrisome_high_confidence.csv"
  ),
  row.names = FALSE
)


# ------------------------------------------------------------
# Summary
# ------------------------------------------------------------

cat("\n========== DEVELOPMENTAL CONSENSUS ==========\n")

cat(
  "\nTotal unique matrisome genes:",
  nrow(consensus),
  "\n"
)

cat(
  "Fetal-enriched in >=2 datasets:",
  nrow(developmental_signature),
  "\n"
)

cat(
  "Strongly fetal-enriched in >=2 datasets:",
  nrow(high_confidence),
  "\n"
)

cat("\nConsensus classes:\n")
print(table(consensus$Consensus_class))

cat("\nMatrisome categories in developmental signature:\n")
print(table(developmental_signature$Category))

cat("\nHigh-confidence developmental genes:\n")

print(
  high_confidence %>%
    dplyr::select(
      GENE,
      Division,
      Category,
      GSE25018_log2FC,
      GSE90772_log2FC,
      GSE86904_log2FC,
      Fetal_support,
      Strong_fetal_support
    ) %>%
    head(40)
)

cat("\nConsensus analysis complete.\n")
