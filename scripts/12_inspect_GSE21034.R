
library(GEOquery)

options(timeout = 3600)

cat("Downloading GSE21034 processed data...\n")

gse <- getGEO(
  "GSE21034",
  GSEMatrix = TRUE,
  getGPL = FALSE
)

cat("Number of ExpressionSets:", length(gse), "\n")

for (i in seq_along(gse)) {

  eset <- gse[[i]]

  cat("\n============================\n")
  cat("ExpressionSet:", i, "\n")
  cat("Platform:", annotation(eset), "\n")
  cat("Genes/probes:", nrow(exprs(eset)), "\n")
  cat("Samples:", ncol(exprs(eset)), "\n")

  pd <- pData(eset)

  cat("\nMetadata columns:\n")
  print(colnames(pd))

  cat("\nSample titles:\n")
  print(table(pd$title))

  cat("\nSource names:\n")
  if ("source_name_ch1" %in% colnames(pd)) {
    print(table(pd$source_name_ch1))
  }

  cat("\nCharacteristics columns:\n")

  char_cols <- grep(
    "characteristics",
    colnames(pd),
    value = TRUE
  )

  for (x in char_cols) {
    cat("\n---", x, "---\n")
    print(table(pd[[x]], useNA = "ifany"))
  }
}

cat("\nInspection complete.\n")
