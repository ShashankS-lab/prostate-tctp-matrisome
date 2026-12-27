suppressPackageStartupMessages({
  library(dplyr)
})

base <- "revision_2026_12_26/external_validation/GSE54460"

dmrs_file <- file.path(
  base, "results", "GSE54460_patient_level_DMRS.csv"
)

clinical_file <- file.path(
  base, "audit", "GSE54460_patient_level_clinical_metadata.csv"
)

outdir <- file.path(base, "results")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

dmrs <- read.csv(dmrs_file, stringsAsFactors = FALSE)
clinical <- read.csv(clinical_file, stringsAsFactors = FALSE)

dat <- inner_join(dmrs, clinical, by = c("patient_id" = "patient_id"))

dat <- dat %>%
  filter(!is.na(BCR), !is.na(DMRS_locked_TCGA_reference))

cat("Patients included:", nrow(dat), "\n")
cat("BCR-positive:", sum(dat$BCR == 1), "\n")
cat("BCR-negative:", sum(dat$BCR == 0), "\n")

if (nrow(dat) != 100 || sum(dat$BCR == 1) != 49 ||
    sum(dat$BCR == 0) != 51) {
  stop("Unexpected patient counts. Check patient-level merge.")
}

# Descriptive group statistics
group_summary <- dat %>%
  group_by(BCR) %>%
  summarise(
    n = n(),
    mean_DMRS = mean(DMRS_locked_TCGA_reference),
    sd_DMRS = sd(DMRS_locked_TCGA_reference),
    median_DMRS = median(DMRS_locked_TCGA_reference),
    IQR_DMRS = IQR(DMRS_locked_TCGA_reference),
    .groups = "drop"
  )

write.csv(
  group_summary,
  file.path(outdir, "GSE54460_BCR_DMRS_group_summary.csv"),
  row.names = FALSE
)

# Wilcoxon rank-sum test
wilcox <- wilcox.test(
  DMRS_locked_TCGA_reference ~ BCR,
  data = dat,
  exact = FALSE,
  conf.int = TRUE
)

# Standardise DMRS for interpretable odds ratio per SD
dat$DMRS_z <- as.numeric(scale(dat$DMRS_locked_TCGA_reference))
dat$age_z <- as.numeric(scale(dat$age))

# Unadjusted logistic regression
fit_unadjusted <- glm(
  BCR ~ DMRS_z,
  data = dat,
  family = binomial()
)

# Adjusted model: age and total Gleason score
adjusted_dat <- dat %>%
  filter(
    is.finite(age_z),
    is.finite(tgleason)
  )

fit_adjusted <- glm(
  BCR ~ DMRS_z + age_z + tgleason,
  data = adjusted_dat,
  family = binomial()
)

extract_or <- function(model, model_name) {
  co <- summary(model)$coefficients
  ci <- suppressMessages(confint.default(model))

  data.frame(
    model = model_name,
    term = rownames(co),
    beta = co[, 1],
    standard_error = co[, 2],
    odds_ratio = exp(co[, 1]),
    CI_lower = exp(ci[, 1]),
    CI_upper = exp(ci[, 2]),
    p_value = co[, 4],
    row.names = NULL
  )
}

or_results <- bind_rows(
  extract_or(fit_unadjusted, "Unadjusted"),
  extract_or(fit_adjusted, "Adjusted_age_Gleason")
)

write.csv(
  or_results,
  file.path(outdir, "GSE54460_BCR_logistic_regression.csv"),
  row.names = FALSE
)

# ROC AUC using the Mann-Whitney rank formulation
ranks <- rank(dat$DMRS_locked_TCGA_reference)
n1 <- sum(dat$BCR == 1)
n0 <- sum(dat$BCR == 0)

auc <- (
  sum(ranks[dat$BCR == 1]) - n1 * (n1 + 1) / 2
) / (n1 * n0)

auc_result <- data.frame(
  outcome = "Biochemical recurrence",
  n = nrow(dat),
  events = n1,
  non_events = n0,
  AUC = auc
)

write.csv(
  auc_result,
  file.path(outdir, "GSE54460_BCR_ROC_AUC.csv"),
  row.names = FALSE
)

# Save analysis dataset
write.csv(
  dat,
  file.path(outdir, "GSE54460_BCR_analysis_dataset.csv"),
  row.names = FALSE
)

cat("\n=== GROUP SUMMARY ===\n")
print(group_summary)

cat("\n=== WILCOXON TEST ===\n")
print(wilcox)

cat("\n=== LOGISTIC REGRESSION ===\n")
print(or_results)

cat("\n=== ROC AUC ===\n")
print(auc_result)

cat("\nAdjusted model sample size:", nrow(adjusted_dat), "\n")
cat("\nAnalysis completed.\n")
