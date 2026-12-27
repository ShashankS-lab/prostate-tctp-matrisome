
f <- "revision_2026_12_26/external_validation/GSE54460/raw/GSE54460_FPKM-genes-TopHat2-106samples-12-4-13.txt.gz"

raw <- read.delim(
  gzfile(f),
  header = FALSE,
  check.names = FALSE,
  stringsAsFactors = FALSE,
  quote = "",
  fill = TRUE
)

cat("Dimensions:", dim(raw), "\n")

# Inspect expression area only (row 17 onward, columns 3-108)
x <- as.matrix(raw[17:nrow(raw), 3:108])
numeric_x <- suppressWarnings(
  matrix(as.numeric(x), nrow = nrow(x), ncol = ncol(x))
)

bad <- which(
  is.na(numeric_x) & !is.na(x) & trimws(x) != "",
  arr.ind = TRUE
)

cat("\nNon-empty non-numeric entries:", nrow(bad), "\n")

if (nrow(bad) > 0) {
  examples <- head(bad, 30)

  for (i in seq_len(nrow(examples))) {
    r <- examples[i, 1] + 16
    c <- examples[i, 2] + 2

    cat(
      "Row:", r,
      "| Gene:", raw[r, 2],
      "| Library:", raw[1, c],
      "| Value:", as.character(raw[r, c]),
      "\n"
    )
  }
}

cat("\nGenuine missing values:", sum(is.na(numeric_x)), "\n")
cat("Negative numeric values:",
    sum(numeric_x < 0, na.rm = TRUE), "\n")

cat("\nRows with non-numeric entries:\n")
if (nrow(bad) > 0) {
  print(head(unique(bad[, 1] + 16), 30))
}
