library(GEOquery)

cat("\n===== FETCHING GSE21034 SERIES METADATA =====\n")

series <- getGEO(
  "GSE21034",
  GSEMatrix = FALSE
)

cat("\n===== SERIES ACCESSION =====\n")
print(Meta(series)$geo_accession)

cat("\n===== SERIES TITLE =====\n")
print(Meta(series)$title)

cat("\n===== SERIES SUMMARY =====\n")
print(Meta(series)$summary)

cat("\n===== SERIES OVERALL DESIGN =====\n")
print(Meta(series)$overall_design)

cat("\n===== SERIES PUBLICATION REFERENCES =====\n")
print(Meta(series)$pubmed_id)
print(Meta(series)$relation)

cat("\n===== SUPPLEMENTARY FILES =====\n")
print(Meta(series)$supplementary_file)

cat("\n===== SERIES CONTACT AND CONTRIBUTOR INFORMATION =====\n")
print(Meta(series)$contributor)

cat("\n===== AUDIT COMPLETE =====\n")
