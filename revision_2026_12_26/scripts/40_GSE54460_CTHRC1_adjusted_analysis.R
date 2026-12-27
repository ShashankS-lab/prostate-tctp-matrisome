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

dat$CTHRC1_z <- as.numeric(scale(dat$CTHRC1))
dat$age_z <- as.numeric(scale(dat$age))

# Unadjusted and adjusted models
fit1 <- glm(
  BCR ~ CTHRC1_z,
  data = dat,
  family = binomial()
)

fit2 <- glm(
  BCR ~ CTHRC1_z + age_z + tgleason,
  data = dat,
  family = binomial()
)

extract <- function(model, name) {
  co <- summary(model)$coefficients
  ci <- suppressMessages(confint.default(model))

  data.frame(
    model = name,
    term = rownames(co),
    beta = co[, 1],
    OR = exp(co[, 1]),
    CI_lower = exp(ci[, 1]),
    CI_upper = exp(ci[, 2]),
    p_value = co[, 4],
    row.names = NULL
  )
}

results <- bind_rows(
  extract(fit1, "Unadjusted"),
  extract(fit2, "Adjusted_age_Gleason")
)

write.csv(
  results,
  file.path(outdir, "GSE54460_CTHRC1_adjusted_results.csv"),
  row.names = FALSE
)

cat("Patients:", nrow(dat), "\n")
cat("BCR events:", sum(dat$BCR == 1), "\n")
cat("\n=== CTHRC1 ADJUSTED ANALYSIS ===\n")
print(results)

cat("\nAnalysis completed.\n")
