library(GEOquery)

file <- "data/metastatic/GSE21034/GSE21034-GPL5188_series_matrix.txt.gz"

cat("Reading local GSE21034 matrix...\n")

gse <- getGEO(
  filename = file,
  GSEMatrix = TRUE,
  getGPL = FALSE
)

cat("\n========== GSE21034 ==========\n")
cat("Platform:", annotation(gse), "\n")
cat("Features:", nrow(exprs(gse)), "\n")
cat("Samples:", ncol(exprs(gse)), "\n")

pd <- pData(gse)

cat("\nMetadata columns:\n")
print(colnames(pd))

cat("\nSource names:\n")
if ("source_name_ch1" %in% colnames(pd)) {
  print(table(pd$source_name_ch1, useNA = "ifany"))
}

cat("\nCharacteristics:\n")

char_cols <- grep(
  "characteristics",
  colnames(pd),
  value = TRUE
)

for (x in char_cols) {
  cat("\n---", x, "---\n")
  print(table(pd[[x]], useNA = "ifany"))
}

cat("\nFirst 20 sample titles:\n")
print(head(pd$title, 20))

cat("\nInspection complete.\n")
