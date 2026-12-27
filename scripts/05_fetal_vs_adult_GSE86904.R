library(data.table)
library(dplyr)

cat("Reading GSE86904 matrisome data...\n")

df <- fread(
  "results/development/GSE86904/GSE86904_matrisome.csv",
  data.table = FALSE
)

cat("Matrisome genes:", nrow(df), "\n")

# ------------------------------------------------------------
# Classify fetal -> adult expression pattern
#
# FC_expr     = fetal epithelial expression
# Adult_mean  = mean of SC, PC and LC adult populations
#
# Processed Affymetrix values are log2-like expression values.
# We separate:
#   1. Fetal-high / adult-very-low
#   2. Fetal-high / adult-reduced
#   3. Other
# ------------------------------------------------------------

result <- df %>%
  mutate(

    Fetal_high = FC_expr >= 7,

    Adult_very_low = Adult_mean < 5,

    Adult_reduced =
      log2_FC_vs_Adult >= 1,

    Fetal_adult_class = case_when(

      Fetal_high &
        Adult_very_low &
        log2_FC_vs_Adult >= 2 ~
        "Fetal-high_Adult-very-low",

      Fetal_high &
        log2_FC_vs_Adult >= 1 ~
        "Fetal-high_Adult-reduced",

      log2_FC_vs_Adult >= 1 ~
        "Fetal-enriched",

      TRUE ~
        "Other"
    )
  ) %>%
  arrange(desc(log2_FC_vs_Adult))


# ------------------------------------------------------------
# Main fetal -> adult suppressed set
# ------------------------------------------------------------

fetal_adult_suppressed <- result %>%
  filter(
    Fetal_adult_class %in%
      c(
        "Fetal-high_Adult-very-low",
        "Fetal-high_Adult-reduced"
      )
  )


# Very-low adult subset

fetal_adult_very_low <- result %>%
  filter(
    Fetal_adult_class ==
      "Fetal-high_Adult-very-low"
  )


# ------------------------------------------------------------
# Save
# ------------------------------------------------------------

outdir <- "results/development/fetal_vs_adult"

dir.create(
  outdir,
  recursive = TRUE,
  showWarnings = FALSE
)

write.csv(
  result,
  file.path(
    outdir,
    "GSE86904_fetal_adult_all_matrisome.csv"
  ),
  row.names = FALSE
)

write.csv(
  fetal_adult_suppressed,
  file.path(
    outdir,
    "GSE86904_fetal_high_adult_suppressed.csv"
  ),
  row.names = FALSE
)

write.csv(
  fetal_adult_very_low,
  file.path(
    outdir,
    "GSE86904_fetal_high_adult_very_low.csv"
  ),
  row.names = FALSE
)


# ------------------------------------------------------------
# Summary
# ------------------------------------------------------------

cat("\n========== FETAL -> ADULT ANALYSIS ==========\n")

cat("\nClassification counts:\n")
print(table(result$Fetal_adult_class))

cat(
  "\nFetal-high / adult-suppressed genes:",
  nrow(fetal_adult_suppressed),
  "\n"
)

cat(
  "Fetal-high / adult-very-low genes:",
  nrow(fetal_adult_very_low),
  "\n"
)

cat("\nTop fetal-high / adult-suppressed genes:\n")

print(
  fetal_adult_suppressed %>%
    dplyr::select(
      `Annotated Gene`,
      `Annotated Matrisome Division`,
      `Annotated Matrisome Category`,
      FC_expr,
      SC_mean,
      PC_mean,
      LC_mean,
      Adult_mean,
      log2_FC_vs_Adult,
      Fetal_adult_class
    ) %>%
    head(40)
)

cat("\nAnalysis complete.\n")
