suppressPackageStartupMessages({
  library(tidyestimate)
  library(dplyr)
  library(ggplot2)
})

cat("=== Stromal-adjusted DMRS/TPT1 analysis ===\n\n")

# ============================================================
# 1. PATHS
# ============================================================

tpm_file <- "data/cancer/TCGA_PRAD/TCGA_PRAD_TPM.csv"
meta_file <- "data/cancer/TCGA_PRAD/TCGA_PRAD_sample_metadata.csv"
dmrs_file <- "results/reactivation/DMRS/TCGA_PRAD_DMRS_per_sample.csv"

outdir <- "results/reactivation/stromal_adjustment"
figdir <- "figures/stromal_adjustment"

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(figdir, recursive = TRUE, showWarnings = FALSE)


# ============================================================
# 2. READ DATA
# ============================================================

tpm <- read.csv(
  tpm_file,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

meta <- read.csv(
  meta_file,
  stringsAsFactors = FALSE
)

dmrs <- read.csv(
  dmrs_file,
  stringsAsFactors = FALSE
)

cat("TPM genes:", nrow(tpm), "\n")
cat("DMRS samples:", nrow(dmrs), "\n")


# ============================================================
# 3. CLEAN GENE SYMBOLS
# ============================================================

tpm <- tpm[
  !is.na(tpm$gene_name) &
  tpm$gene_name != "",
]

tpm <- tpm[
  !duplicated(tpm$gene_name),
]

cat(
  "Unique gene symbols:",
  nrow(tpm),
  "\n"
)


# ============================================================
# 4. SELECT PRIMARY TUMORS
# ============================================================

tumor_meta <- meta %>%
  filter(sample_type == "Primary Tumor")

samples <- intersect(
  tumor_meta$sample_id,
  colnames(tpm)
)

cat(
  "Primary tumor samples:",
  length(samples),
  "\n"
)

if (length(samples) == 0) {
  stop("No primary tumor samples matched.")
}


# ============================================================
# 5. CREATE ESTIMATE EXPRESSION MATRIX
#
# IMPORTANT:
# Genes must be ROW NAMES.
# Samples must be COLUMNS.
# ============================================================

estimate_input <- tpm[
  ,
  samples,
  drop = FALSE
]

rownames(estimate_input) <- tpm$gene_name

# Force numeric matrix
estimate_input <- as.matrix(estimate_input)

storage.mode(estimate_input) <- "numeric"

# ESTIMATE works on log-scale expression.
estimate_input <- log2(
  estimate_input + 1
)

cat(
  "ESTIMATE input dimensions:",
  nrow(estimate_input),
  "genes x",
  ncol(estimate_input),
  "samples\n"
)

cat(
  "Example gene symbols:",
  paste(
    head(rownames(estimate_input), 10),
    collapse = ", "
  ),
  "\n"
)


# ============================================================
# 6. FILTER TO ESTIMATE COMMON GENES
# ============================================================

cat(
  "\nFiltering to ESTIMATE common genes...\n"
)

filtered <- tidyestimate::filter_common_genes(
  estimate_input,
  id = "hgnc_symbol",
  tidy = FALSE,
  tell_missing = FALSE,
  find_alias = TRUE
)

cat(
  "Genes retained for ESTIMATE:",
  nrow(filtered),
  "\n"
)

cat(
  "Samples retained:",
  ncol(filtered),
  "\n"
)

if (nrow(filtered) == 0) {
  stop(
    "No ESTIMATE genes matched. Check gene identifiers."
  )
}


# ============================================================
# 7. CALCULATE ESTIMATE SCORES
# ============================================================

cat(
  "\nCalculating ESTIMATE scores...\n"
)

scores <- tidyestimate::estimate_score(
  filtered,
  is_affymetrix = FALSE
)

cat(
  "\nESTIMATE output dimensions:",
  nrow(scores),
  "x",
  ncol(scores),
  "\n"
)

cat("\nESTIMATE output columns:\n")
print(colnames(scores))

cat("\nFirst rows:\n")
print(head(scores))

write.csv(
  scores,
  file.path(
    outdir,
    "TCGA_PRAD_ESTIMATE_scores.csv"
  ),
  row.names = FALSE
)


# ============================================================
# 8. STANDARDIZE SCORE COLUMN NAMES
# ============================================================

names(scores) <- tolower(
  names(scores)
)

cat(
  "\nLowercase score columns:\n"
)

print(
  colnames(scores)
)

# Identify sample column automatically
sample_candidates <- c(
  "sample",
  "samples",
  "sample_id",
  "id"
)

score_sample_col <- sample_candidates[
  sample_candidates %in% names(scores)
][1]

if (is.na(score_sample_col)) {

  # If sample IDs are stored as rownames
  if (
    !is.null(rownames(scores)) &&
    !all(rownames(scores) == as.character(seq_len(nrow(scores))))
  ) {

    scores$sample_id <- rownames(scores)
    score_sample_col <- "sample_id"

  } else {

    stop(
      "Could not identify sample column in ESTIMATE output."
    )
  }
}

names(scores)[
  names(scores) == score_sample_col
] <- "sample_id"


# Identify stromal column
stromal_col <- grep(
  "stromal",
  names(scores),
  value = TRUE
)[1]

immune_col <- grep(
  "immune",
  names(scores),
  value = TRUE
)[1]

if (is.na(stromal_col)) {
  stop("Could not identify stromal score column.")
}

names(scores)[
  names(scores) == stromal_col
] <- "stromal"

if (!is.na(immune_col)) {
  names(scores)[
    names(scores) == immune_col
  ] <- "immune"
}


# ============================================================
# 9. MERGE WITH DMRS
# ============================================================

analysis_df <- dmrs %>%
  inner_join(
    scores,
    by = "sample_id"
  )

cat(
  "\nMatched samples:",
  nrow(analysis_df),
  "\n"
)

if (nrow(analysis_df) < 400) {
  warning(
    "Unexpectedly low number of matched samples."
  )
}

write.csv(
  analysis_df,
  file.path(
    outdir,
    "TCGA_PRAD_DMRS_TPT1_stromal_scores.csv"
  ),
  row.names = FALSE
)


# ============================================================
# 10. DMRS VS STROMAL SCORE
# ============================================================

test_dmrs_stroma <- cor.test(
  analysis_df$DMRS,
  analysis_df$stromal,
  method = "spearman",
  exact = FALSE
)


# ============================================================
# 11. TPT1 VS STROMAL SCORE
# ============================================================

test_tpt1_stroma <- cor.test(
  analysis_df$TPT1,
  analysis_df$stromal,
  method = "spearman",
  exact = FALSE
)


# ============================================================
# 12. TPT1 VS DMRS — UNADJUSTED
# ============================================================

test_tpt1_dmrs <- cor.test(
  analysis_df$TPT1,
  analysis_df$DMRS,
  method = "spearman",
  exact = FALSE
)


# ============================================================
# 13. PARTIAL SPEARMAN:
#     TPT1 VS DMRS ADJUSTED FOR STROMA
# ============================================================

complete_idx <- complete.cases(
  analysis_df$DMRS,
  analysis_df$TPT1,
  analysis_df$stromal
)

partial_df <- analysis_df[
  complete_idx,
]

rank_dmrs <- rank(
  partial_df$DMRS
)

rank_tpt1 <- rank(
  partial_df$TPT1
)

rank_stromal <- rank(
  partial_df$stromal
)

dmrs_model <- lm(
  rank_dmrs ~ rank_stromal
)

tpt1_model <- lm(
  rank_tpt1 ~ rank_stromal
)

dmrs_residual <- residuals(
  dmrs_model
)

tpt1_residual <- residuals(
  tpt1_model
)

partial_test <- cor.test(
  dmrs_residual,
  tpt1_residual,
  method = "pearson"
)

partial_rho <- unname(
  partial_test$estimate
)


# ============================================================
# 14. OPTIONAL IMMUNE ANALYSIS
# ============================================================

immune_available <- "immune" %in%
  names(analysis_df)

if (immune_available) {

  test_dmrs_immune <- cor.test(
    analysis_df$DMRS,
    analysis_df$immune,
    method = "spearman",
    exact = FALSE
  )

  test_tpt1_immune <- cor.test(
    analysis_df$TPT1,
    analysis_df$immune,
    method = "spearman",
    exact = FALSE
  )

} else {

  test_dmrs_immune <- NULL
  test_tpt1_immune <- NULL
}


# ============================================================
# 15. SAVE STATISTICAL SUMMARY
# ============================================================

summary_df <- data.frame(

  Analysis = c(
    "DMRS_vs_Stromal",
    "TPT1_vs_Stromal",
    "TPT1_vs_DMRS_unadjusted",
    "TPT1_vs_DMRS_adjusted_for_Stromal"
  ),

  Correlation = c(
    unname(
      test_dmrs_stroma$estimate
    ),

    unname(
      test_tpt1_stroma$estimate
    ),

    unname(
      test_tpt1_dmrs$estimate
    ),

    partial_rho
  ),

  P_value = c(
    test_dmrs_stroma$p.value,
    test_tpt1_stroma$p.value,
    test_tpt1_dmrs$p.value,
    partial_test$p.value
  )
)

if (immune_available) {

  summary_df <- rbind(

    summary_df,

    data.frame(

      Analysis = c(
        "DMRS_vs_Immune",
        "TPT1_vs_Immune"
      ),

      Correlation = c(
        unname(
          test_dmrs_immune$estimate
        ),

        unname(
          test_tpt1_immune$estimate
        )
      ),

      P_value = c(
        test_dmrs_immune$p.value,
        test_tpt1_immune$p.value
      )
    )
  )
}

write.csv(
  summary_df,
  file.path(
    outdir,
    "stromal_adjustment_summary.csv"
  ),
  row.names = FALSE
)


# ============================================================
# 16. PRINT MAIN RESULTS
# ============================================================

cat(
  "\n====================================\n"
)

cat(
  "DMRS vs STROMAL SCORE\n"
)

cat(
  "====================================\n"
)

cat(
  "Spearman rho:",
  round(
    unname(
      test_dmrs_stroma$estimate
    ),
    4
  ),
  "\n"
)

cat(
  "P-value:",
  format(
    test_dmrs_stroma$p.value,
    scientific = TRUE
  ),
  "\n"
)


cat(
  "\n====================================\n"
)

cat(
  "TPT1 vs STROMAL SCORE\n"
)

cat(
  "====================================\n"
)

cat(
  "Spearman rho:",
  round(
    unname(
      test_tpt1_stroma$estimate
    ),
    4
  ),
  "\n"
)

cat(
  "P-value:",
  format(
    test_tpt1_stroma$p.value,
    scientific = TRUE
  ),
  "\n"
)


cat(
  "\n====================================\n"
)

cat(
  "TPT1 vs DMRS — UNADJUSTED\n"
)

cat(
  "====================================\n"
)

cat(
  "Spearman rho:",
  round(
    unname(
      test_tpt1_dmrs$estimate
    ),
    4
  ),
  "\n"
)

cat(
  "P-value:",
  format(
    test_tpt1_dmrs$p.value,
    scientific = TRUE
  ),
  "\n"
)


cat(
  "\n====================================\n"
)

cat(
  "TPT1 vs DMRS — STROMAL ADJUSTED\n"
)

cat(
  "====================================\n"
)

cat(
  "Partial Spearman rho:",
  round(
    partial_rho,
    4
  ),
  "\n"
)

cat(
  "P-value:",
  format(
    partial_test$p.value,
    scientific = TRUE
  ),
  "\n"
)


if (immune_available) {

  cat(
    "\n====================================\n"
  )

  cat(
    "IMMUNE SCORE\n"
  )

  cat(
    "====================================\n"
  )

  cat(
    "DMRS vs immune rho:",
    round(
      unname(
        test_dmrs_immune$estimate
      ),
      4
    ),
    "\n"
  )

  cat(
    "TPT1 vs immune rho:",
    round(
      unname(
        test_tpt1_immune$estimate
      ),
      4
    ),
    "\n"
  )
}


# ============================================================
# 17. PUBLICATION PLOTS
# ============================================================

pub_theme <- theme_classic(
  base_size = 13
) +
  theme(

    plot.title = element_text(
      face = "bold",
      size = 14,
      hjust = 0.5
    ),

    plot.subtitle = element_text(
      size = 11,
      colour = "grey30",
      hjust = 0.5,
      margin = margin(
        b = 10
      )
    ),

    axis.title = element_text(
      face = "bold",
      size = 12
    ),

    axis.text = element_text(
      size = 10,
      colour = "grey20"
    ),

    panel.grid.major.y = element_line(
      colour = "grey90",
      linewidth = 0.3
    ),

    panel.grid.minor = element_blank(),

    plot.margin = margin(
      15,
      20,
      15,
      20
    )
  )


# ============================================================
# 18. DMRS VS STROMA FIGURE
# ============================================================

dmrs_stroma_label <- paste0(

  "Spearman rho = ",

  sprintf(
    "%.3f",
    unname(
      test_dmrs_stroma$estimate
    )
  ),

  "\nP = ",

  format(
    test_dmrs_stroma$p.value,
    scientific = TRUE,
    digits = 2
  )
)

p1 <- ggplot(
  analysis_df,
  aes(
    x = stromal,
    y = DMRS
  )
) +

  geom_point(
    shape = 21,
    fill = "#74B3CE",
    colour = "#2C6E9B",
    alpha = 0.58,
    size = 2
  ) +

  geom_smooth(
    method = "lm",
    formula = y ~ x,
    se = TRUE,
    colour = "#C94C4C",
    fill = "#F4B6B6",
    linewidth = 0.9,
    alpha = 0.25
  ) +

  annotate(
    "label",
    x = min(
      analysis_df$stromal,
      na.rm = TRUE
    ),
    y = max(
      analysis_df$DMRS,
      na.rm = TRUE
    ),
    label = dmrs_stroma_label,
    hjust = 0,
    vjust = 1,
    size = 3.7,
    label.size = 0.25,
    fill = "white"
  ) +

  labs(
    title =
      "DMRS and Stromal Abundance",
    subtitle =
      "TCGA-PRAD primary tumors",
    x =
      "ESTIMATE stromal score",
    y =
      "DMRS"
  ) +

  pub_theme


# ============================================================
# 19. TPT1 VS STROMA FIGURE
# ============================================================

tpt1_stroma_label <- paste0(

  "Spearman rho = ",

  sprintf(
    "%.3f",
    unname(
      test_tpt1_stroma$estimate
    )
  ),

  "\nP = ",

  format(
    test_tpt1_stroma$p.value,
    scientific = TRUE,
    digits = 2
  )
)

p2 <- ggplot(
  analysis_df,
  aes(
    x = stromal,
    y = TPT1
  )
) +

  geom_point(
    shape = 21,
    fill = "#F4A261",
    colour = "#B65C24",
    alpha = 0.58,
    size = 2
  ) +

  geom_smooth(
    method = "lm",
    formula = y ~ x,
    se = TRUE,
    colour = "#3B6FB6",
    fill = "#A9C8E8",
    linewidth = 0.9,
    alpha = 0.25
  ) +

  annotate(
    "label",
    x = min(
      analysis_df$stromal,
      na.rm = TRUE
    ),
    y = max(
      analysis_df$TPT1,
      na.rm = TRUE
    ),
    label = tpt1_stroma_label,
    hjust = 0,
    vjust = 1,
    size = 3.7,
    label.size = 0.25,
    fill = "white"
  ) +

  labs(
    title =
      "TPT1 Expression and Stromal Abundance",
    subtitle =
      "TCGA-PRAD primary tumors",
    x =
      "ESTIMATE stromal score",
    y =
      "log2(TPT1 TPM + 1)"
  ) +

  pub_theme


# ============================================================
# 20. SAVE FIGURES
# ============================================================

ggsave(
  file.path(
    figdir,
    "DMRS_vs_stromal_score.pdf"
  ),
  p1,
  width = 7.2,
  height = 5.8
)

ggsave(
  file.path(
    figdir,
    "DMRS_vs_stromal_score.png"
  ),
  p1,
  width = 7.2,
  height = 5.8,
  dpi = 600,
  bg = "white"
)

ggsave(
  file.path(
    figdir,
    "TPT1_vs_stromal_score.pdf"
  ),
  p2,
  width = 7.2,
  height = 5.8
)

ggsave(
  file.path(
    figdir,
    "TPT1_vs_stromal_score.png"
  ),
  p2,
  width = 7.2,
  height = 5.8,
  dpi = 600,
  bg = "white"
)


# ============================================================
# 21. FINISH
# ============================================================

cat(
  "\n=== Stromal-adjusted analysis complete ===\n"
)

cat(
  "Results:",
  outdir,
  "\n"
)

cat(
  "Figures:",
  figdir,
  "\n"
)
