library(data.table)
library(dplyr)

cat("Reading datasets...\n")

# Fetal-high / adult-suppressed genes from GSE86904
fa <- fread(
  "results/development/fetal_vs_adult/GSE86904_fetal_high_adult_suppressed.csv",
  data.table = FALSE
)

# Developmental consensus: fetal-enriched in >=2 datasets
consensus <- fread(
  "results/development/consensus/developmental_matrisome_signature.csv",
  data.table = FALSE
)

# High-confidence developmental consensus:
# strongly fetal-enriched in >=2 datasets
highconf <- fread(
  "results/development/consensus/developmental_matrisome_high_confidence.csv",
  data.table = FALSE
)

cat("Fetal-high/adult-suppressed:", nrow(fa), "\n")
cat("Developmental consensus:", nrow(consensus), "\n")
cat("High-confidence developmental:", nrow(highconf), "\n")


# ------------------------------------------------------------
# Gene names
# ------------------------------------------------------------

fa2 <- fa %>%
  rename(GENE = `Annotated Gene`) %>%
  distinct(GENE, .keep_all = TRUE)


# ------------------------------------------------------------
# Candidate set 1:
# fetal-high/adult-suppressed AND developmental consensus
# ------------------------------------------------------------

candidate_consensus <- fa2 %>%
  inner_join(
    consensus %>%
      dplyr::select(
        GENE,
        Fetal_support,
        Strong_fetal_support,
        Consensus_class
      ),
    by = "GENE"
  ) %>%
  arrange(
    desc(Strong_fetal_support),
    desc(Fetal_support),
    desc(log2_FC_vs_Adult)
  )


# ------------------------------------------------------------
# Candidate set 2:
# fetal-high/adult-suppressed AND high-confidence developmental
# ------------------------------------------------------------

candidate_highconf <- fa2 %>%
  inner_join(
    highconf %>%
      dplyr::select(
        GENE,
        Fetal_support,
        Strong_fetal_support,
        Consensus_class
      ),
    by = "GENE"
  ) %>%
  arrange(
    desc(Strong_fetal_support),
    desc(log2_FC_vs_Adult)
  )


# ------------------------------------------------------------
# Save
# ------------------------------------------------------------

outdir <- "results/development/final_candidates"

dir.create(
  outdir,
  recursive = TRUE,
  showWarnings = FALSE
)

write.csv(
  candidate_consensus,
  file.path(
    outdir,
    "fetal_high_adult_suppressed_consensus.csv"
  ),
  row.names = FALSE
)

write.csv(
  candidate_highconf,
  file.path(
    outdir,
    "fetal_high_adult_suppressed_high_confidence.csv"
  ),
  row.names = FALSE
)


# ------------------------------------------------------------
# Summary
# ------------------------------------------------------------

cat("\n========== FINAL DEVELOPMENTAL CANDIDATES ==========\n")

cat(
  "\nFetal-high/adult-suppressed + developmental consensus:",
  nrow(candidate_consensus),
  "\n"
)

cat(
  "Fetal-high/adult-suppressed + HIGH-CONFIDENCE developmental:",
  nrow(candidate_highconf),
  "\n"
)

cat("\nHigh-confidence candidate genes:\n")

print(
  candidate_highconf %>%
    dplyr::select(
      GENE,
      `Annotated Matrisome Division`,
      `Annotated Matrisome Category`,
      FC_expr,
      Adult_mean,
      log2_FC_vs_Adult,
      Fetal_support,
      Strong_fetal_support
    )
)

cat("\nAnalysis complete.\n")
