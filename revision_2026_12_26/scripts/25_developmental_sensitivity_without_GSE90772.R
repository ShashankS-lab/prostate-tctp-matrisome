library(data.table)

cat("Starting developmental sensitivity analysis...\n")
cat("Datasets: GSE25018 + GSE86904\n")
cat("Excluded: GSE90772\n\n")

# Input files
g25018 <- fread(
  "results/development/GSE25018/GSE25018_matrisome.csv"
)

g86904 <- fread(
  "results/development/GSE86904/GSE86904_matrisome.csv"
)

fa <- fread(
  "results/development/fetal_vs_adult/GSE86904_fetal_high_adult_suppressed.csv"
)

# Original reference gene sets
original_consensus <- fread(
  "results/development/consensus/developmental_matrisome_signature.csv"
)

original_highconf <- fread(
  "results/development/consensus/developmental_matrisome_high_confidence.csv"
)

original_candidate <- fread(
  "results/development/final_candidates/fetal_high_adult_suppressed_consensus.csv"
)

original_candidate_highconf <- fread(
  "results/development/final_candidates/fetal_high_adult_suppressed_high_confidence.csv"
)

outdir <- "revision_2026_12_26/results/developmental"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# Prepare the two datasets
# ------------------------------------------------------------

d1 <- g25018[, .(
  GENE = `Annotated Gene`,
  Division = `Annotated Matrisome Division`,
  Category = `Annotated Matrisome Category`,
  GSE25018_log2FC = log2_EMB_vs_NPF
)]

d2 <- g86904[, .(
  GENE = `Annotated Gene`,
  Division = `Annotated Matrisome Division`,
  Category = `Annotated Matrisome Category`,
  GSE86904_log2FC = log2_FC_vs_Adult
)]

# Audit duplicate gene rows before applying original first-row rule
cat("GSE25018 duplicate gene rows:",
    sum(duplicated(d1$GENE)), "\n")
cat("GSE86904 duplicate gene rows:",
    sum(duplicated(d2$GENE)), "\n")

d1 <- unique(d1, by = "GENE")
d2 <- unique(d2, by = "GENE")

d1 <- d1[!is.na(GENE) & GENE != ""]
d2 <- d2[!is.na(GENE) & GENE != ""]

# ------------------------------------------------------------
# Join datasets
# ------------------------------------------------------------

consensus <- merge(
  d1,
  d2[, .(GENE, GSE86904_log2FC)],
  by = "GENE",
  all = TRUE
)

# ------------------------------------------------------------
# Two-dataset support
# ------------------------------------------------------------

consensus[, Present_GSE25018 := !is.na(GSE25018_log2FC)]
consensus[, Present_GSE86904 := !is.na(GSE86904_log2FC)]

consensus[, Datasets_present :=
  as.integer(Present_GSE25018) +
  as.integer(Present_GSE86904)]

consensus[, Fetal_enriched_GSE25018 :=
  !is.na(GSE25018_log2FC) & GSE25018_log2FC > 0]

consensus[, Fetal_enriched_GSE86904 :=
  !is.na(GSE86904_log2FC) & GSE86904_log2FC > 0]

consensus[, Fetal_support :=
  as.integer(Fetal_enriched_GSE25018) +
  as.integer(Fetal_enriched_GSE86904)]

consensus[, Strong_GSE25018 :=
  !is.na(GSE25018_log2FC) & GSE25018_log2FC >= 1]

consensus[, Strong_GSE86904 :=
  !is.na(GSE86904_log2FC) & GSE86904_log2FC >= 1]

consensus[, Strong_fetal_support :=
  as.integer(Strong_GSE25018) +
  as.integer(Strong_GSE86904)]

# ------------------------------------------------------------
# Classification
# Require both datasets to support the direction
# ------------------------------------------------------------

consensus[, Consensus_class := fcase(
  Fetal_support == 2 & Strong_fetal_support == 2,
  "High-confidence two-dataset support",

  Fetal_support == 2,
  "Two-dataset directional support",

  Fetal_support == 1,
  "Single-dataset directional support",

  default = "No fetal enrichment"
)]

setorder(consensus, -Strong_fetal_support,
         -Fetal_support, -Datasets_present)

# Both datasets positive
developmental_signature <- consensus[Fetal_support == 2]

# Both datasets log2FC >= 1
high_confidence <- consensus[Strong_fetal_support == 2]

# ------------------------------------------------------------
# Intersect with GSE86904 fetal-high/adult-suppressed genes
# ------------------------------------------------------------

fa[, GENE := `Annotated Gene`]
fa <- unique(fa, by = "GENE")

candidate_consensus <- merge(
  fa,
  developmental_signature[, .(
    GENE, GSE25018_log2FC, GSE86904_log2FC,
    Fetal_support, Strong_fetal_support, Consensus_class
  )],
  by = "GENE"
)

candidate_highconf <- merge(
  fa,
  high_confidence[, .(
    GENE, GSE25018_log2FC, GSE86904_log2FC,
    Fetal_support, Strong_fetal_support, Consensus_class
  )],
  by = "GENE"
)

# ------------------------------------------------------------
# Save results
# ------------------------------------------------------------

fwrite(consensus,
       file.path(outdir, "two_dataset_all_genes.csv"))

fwrite(developmental_signature,
       file.path(outdir, "two_dataset_developmental_signature.csv"))

fwrite(high_confidence,
       file.path(outdir, "two_dataset_high_confidence.csv"))

fwrite(candidate_consensus,
       file.path(outdir, "two_dataset_fetal_adult_candidates.csv"))

fwrite(candidate_highconf,
       file.path(outdir, "two_dataset_high_confidence_candidates.csv"))

# ------------------------------------------------------------
# Compare with original gene sets
# ------------------------------------------------------------

compare_sets <- function(original, revised, label) {
  original_genes <- unique(original$GENE)
  revised_genes <- unique(revised$GENE)

  data.table(
    Set = label,
    Original_count = length(original_genes),
    Revised_count = length(revised_genes),
    Retained = length(intersect(original_genes, revised_genes)),
    Lost = length(setdiff(original_genes, revised_genes)),
    Newly_included = length(setdiff(revised_genes, original_genes))
  )
}

comparison <- rbindlist(list(
  compare_sets(original_consensus, developmental_signature,
               "Developmental consensus"),
  compare_sets(original_highconf, high_confidence,
               "High-confidence consensus"),
  compare_sets(original_candidate, candidate_consensus,
               "Fetal-adult consensus candidates"),
  compare_sets(original_candidate_highconf, candidate_highconf,
               "Fetal-adult high-confidence candidates")
))

fwrite(comparison,
       file.path(outdir, "two_dataset_vs_original_comparison.csv"))

# ------------------------------------------------------------
# Summary
# ------------------------------------------------------------

cat("\n========== TWO-DATASET SENSITIVITY RESULTS ==========\n")

cat("GSE25018 unique genes:", nrow(d1), "\n")
cat("GSE86904 unique genes:", nrow(d2), "\n")
cat("Combined unique genes:", nrow(consensus), "\n")

cat("Genes positive in BOTH datasets:",
    nrow(developmental_signature), "\n")

cat("Genes with log2FC >= 1 in BOTH datasets:",
    nrow(high_confidence), "\n")

cat("Fetal-high/adult-suppressed input genes:",
    uniqueN(fa$GENE), "\n")

cat("Two-dataset candidate intersection:",
    nrow(candidate_consensus), "\n")

cat("Two-dataset high-confidence candidate intersection:",
    nrow(candidate_highconf), "\n")

cat("\n===== ORIGINAL VS TWO-DATASET COMPARISON =====\n")
print(comparison)

cat("\nAnalysis completed. Original files were not modified.\n")
