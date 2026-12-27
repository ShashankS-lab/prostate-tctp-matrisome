suppressPackageStartupMessages({
  library(dplyr)
})

base <- "revision_2026_12_26/external_validation/GSE54460"
file <- file.path(
  base, "results",
  "GSE54460_DMRS_component_patient_dataset.csv"
)

outdir <- file.path(base, "results")
dat <- read.csv(file, stringsAsFactors = FALSE)

dat$age_z <- as.numeric(scale(dat$age))

features <- c(
  "DMRS_locked_TCGA_reference",
  "DTL", "CTHRC1", "THBS3", "COL1A1",
  "MST1", "THBS2", "COL2A1", "CRISPLD1"
)

results <- lapply(features, function(feature) {

  dat$feature_z <- as.numeric(scale(dat[[feature]]))

  fit <- glm(
    BCR ~ feature_z + age_z + tgleason,
    data = dat,
    family = binomial()
  )

  co <- summary(fit)$coefficients
  ci <- suppressMessages(confint.default(fit))

  i <- which(rownames(co) == "feature_z")

  data.frame(
    feature = feature,
    n = nrow(dat),
    events = sum(dat$BCR == 1),
    OR_per_SD = exp(co[i, 1]),
    CI_lower = exp(ci[i, 1]),
    CI_upper = exp(ci[i, 2]),
    p_value = co[i, 4]
  )
})

results <- bind_rows(results)

results$adjusted_p_BH <- p.adjust(
  results$p_value,
  method = "BH"
)

write.csv(
  results,
  file.path(outdir, "GSE54460_all_features_adjusted_BCR.csv"),
  row.names = FALSE
)

cat("Patients:", nrow(dat), "\n")
cat("BCR events:", sum(dat$BCR == 1), "\n")
cat("\n=== ALL AGE/GLEASON-ADJUSTED FEATURES ===\n")
print(results)

cat("\nAnalysis completed.\n")
