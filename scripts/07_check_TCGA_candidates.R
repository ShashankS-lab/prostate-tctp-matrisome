library(data.table)

tcga_file <- "data/cancer/TCGA_PRAD/TCGA_PRAD_raw_counts.csv"

candidate_file <- paste0(
  "results/development/final_candidates/",
  "fetal_high_adult_suppressed_high_confidence.csv"
)

cat("Reading TCGA matrix...\n")

tcga <- fread(tcga_file)
candidates <- fread(candidate_file)

candidate_genes <- unique(candidates$GENE)

cat("\nDevelopmental candidates:", length(candidate_genes), "\n")

present <- candidate_genes[candidate_genes %in% tcga$gene_name]
missing <- candidate_genes[!candidate_genes %in% tcga$gene_name]

cat("Candidates present in TCGA:", length(present), "\n")
cat("Candidates missing:", length(missing), "\n")

if (length(missing) > 0) {
  cat("\nMissing genes:\n")
  print(missing)
}

cat("\nTPT1 present:", "TPT1" %in% tcga$gene_name, "\n")

cat("\nCandidate genes present:\n")
print(present)

write.csv(
  data.frame(GENE = present),
  "results/cancer/TCGA_PRAD_candidate_genes_present.csv",
  row.names = FALSE
)

cat("\nAnalysis complete.\n")
