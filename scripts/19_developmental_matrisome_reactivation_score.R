suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})

cat("=== Developmental Matrisome Reactivation Score (DMRS) ===\n\n")

# ============================================================
# 1. FILES AND DIRECTORIES
# ============================================================

tpm_file <-
  "data/cancer/TCGA_PRAD/TCGA_PRAD_TPM.csv"

meta_file <-
  "data/cancer/TCGA_PRAD/TCGA_PRAD_sample_metadata.csv"

clinical_file <-
  "data/cancer/TCGA_PRAD/TCGA_PRAD_clinical.csv"

outdir <- "results/reactivation/DMRS"
figdir <- "figures/DMRS"

dir.create(
  outdir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  figdir,
  recursive = TRUE,
  showWarnings = FALSE
)


# ============================================================
# 2. DEVELOPMENTAL MATRISOME PROGRESSION SIGNATURE
# ============================================================

dmrs_genes <- c(
  "DTL",
  "CTHRC1",
  "THBS3",
  "COL1A1",
  "MST1",
  "THBS2",
  "COL2A1",
  "CRISPLD1"
)

cat(
  "DMRS signature:",
  paste(dmrs_genes, collapse = ", "),
  "\n\n"
)


# ============================================================
# 3. READ DATA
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

clinical <- read.csv(
  clinical_file,
  stringsAsFactors = FALSE
)


# ============================================================
# 4. PREPARE TPM MATRIX
# ============================================================

tpm <- tpm[
  !is.na(tpm$gene_name) &
    tpm$gene_name != "",
]

tpm <- tpm[
  !duplicated(tpm$gene_name),
]

rownames(tpm) <- tpm$gene_name

tpm <- tpm[
  ,
  !colnames(tpm) %in%
    c(
      "gene_id",
      "gene_name",
      "gene_type"
    ),
  drop = FALSE
]


# ============================================================
# 5. SELECT PRIMARY TUMORS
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

available_dmrs <- intersect(
  dmrs_genes,
  rownames(tpm)
)

cat(
  "DMRS genes available:",
  length(available_dmrs),
  "/",
  length(dmrs_genes),
  "\n"
)

if (!all(dmrs_genes %in% rownames(tpm))) {
  stop("One or more DMRS genes are missing.")
}

if (!"TPT1" %in% rownames(tpm)) {
  stop("TPT1 is missing from TPM matrix.")
}


# ============================================================
# 6. LOG2(TPM + 1)
# ============================================================

expr <- tpm[
  c(dmrs_genes, "TPT1"),
  samples,
  drop = FALSE
]

expr <- log2(expr + 1)


# ============================================================
# 7. CALCULATE DMRS
# ============================================================

dmrs_expr <- expr[
  dmrs_genes,
  ,
  drop = FALSE
]

# Standardize each gene across tumors
z <- t(
  scale(
    t(dmrs_expr),
    center = TRUE,
    scale = TRUE
  )
)

# Mean standardized expression of 8 genes
DMRS <- colMeans(
  z,
  na.rm = TRUE
)


# ============================================================
# 8. BUILD SAMPLE-LEVEL TABLE
# ============================================================

score_df <- data.frame(
  sample_id = names(DMRS),
  DMRS = as.numeric(DMRS),
  TPT1 = as.numeric(
    expr["TPT1", names(DMRS)]
  ),
  stringsAsFactors = FALSE
)

score_df <- score_df %>%
  left_join(
    tumor_meta %>%
      select(
        sample_id,
        case_id
      ),
    by = "sample_id"
  ) %>%
  left_join(
    clinical,
    by = "case_id"
  )


# ============================================================
# 9. DEFINE CLINICAL GROUPS
# ============================================================

score_df <- score_df %>%
  mutate(

    T_group = case_when(
      grepl("^T2", pathologic_T) ~ "T2",
      grepl("^T3|^T4", pathologic_T) ~ "T3/T4",
      TRUE ~ NA_character_
    ),

    N_group = case_when(
      pathologic_N == "N0" ~ "N0",
      pathologic_N == "N1" ~ "N1",
      TRUE ~ NA_character_
    )
  )

write.csv(
  score_df,
  file.path(
    outdir,
    "TCGA_PRAD_DMRS_per_sample.csv"
  ),
  row.names = FALSE
)


# ============================================================
# 10. DMRS VS GLEASON
# ============================================================

keep_gleason <- complete.cases(
  score_df$DMRS,
  score_df$gleason_score
)

gleason_test <- cor.test(
  score_df$DMRS[keep_gleason],
  score_df$gleason_score[keep_gleason],
  method = "spearman",
  exact = FALSE
)


# ============================================================
# 11. DMRS VS TPT1
# ============================================================

keep_tpt1 <- complete.cases(
  score_df$DMRS,
  score_df$TPT1
)

tpt1_test <- cor.test(
  score_df$DMRS[keep_tpt1],
  score_df$TPT1[keep_tpt1],
  method = "spearman",
  exact = FALSE
)


# ============================================================
# 12. PATHOLOGICAL T STAGE
# ============================================================

tempT <- score_df %>%
  filter(!is.na(T_group))

tempT$T_group <- factor(
  tempT$T_group,
  levels = c(
    "T2",
    "T3/T4"
  )
)

T_test <- wilcox.test(
  DMRS ~ T_group,
  data = tempT,
  exact = FALSE
)


# ============================================================
# 13. PATHOLOGICAL N STAGE
# ============================================================

tempN <- score_df %>%
  filter(!is.na(N_group))

tempN$N_group <- factor(
  tempN$N_group,
  levels = c(
    "N0",
    "N1"
  )
)

N_test <- wilcox.test(
  DMRS ~ N_group,
  data = tempN,
  exact = FALSE
)


# ============================================================
# 14. SAVE STATISTICAL SUMMARY
# ============================================================

summary_df <- data.frame(

  Analysis = c(
    "DMRS_vs_Gleason",
    "DMRS_vs_TPT1",
    "T2_vs_T3_T4",
    "N0_vs_N1"
  ),

  Statistic = c(
    unname(gleason_test$estimate),
    unname(tpt1_test$estimate),
    unname(T_test$statistic),
    unname(N_test$statistic)
  ),

  P_value = c(
    gleason_test$p.value,
    tpt1_test$p.value,
    T_test$p.value,
    N_test$p.value
  )
)

write.csv(
  summary_df,
  file.path(
    outdir,
    "DMRS_statistical_summary.csv"
  ),
  row.names = FALSE
)


# ============================================================
# 15. PRINT RESULTS
# ============================================================

cat("\n====================================\n")
cat("DMRS vs GLEASON\n")
cat("====================================\n")

cat(
  "Spearman rho:",
  round(
    unname(gleason_test$estimate),
    4
  ),
  "\n"
)

cat(
  "P-value:",
  format(
    gleason_test$p.value,
    scientific = TRUE
  ),
  "\n"
)


cat("\n====================================\n")
cat("DMRS vs TPT1\n")
cat("====================================\n")

cat(
  "Spearman rho:",
  round(
    unname(tpt1_test$estimate),
    4
  ),
  "\n"
)

cat(
  "P-value:",
  format(
    tpt1_test$p.value,
    scientific = TRUE
  ),
  "\n"
)


cat("\n====================================\n")
cat("PATHOLOGICAL T\n")
cat("====================================\n")

print(
  aggregate(
    DMRS ~ T_group,
    data = tempT,
    FUN = median
  )
)

cat(
  "Wilcoxon P-value:",
  format(
    T_test$p.value,
    scientific = TRUE
  ),
  "\n"
)


cat("\n====================================\n")
cat("PATHOLOGICAL N\n")
cat("====================================\n")

print(
  aggregate(
    DMRS ~ N_group,
    data = tempN,
    FUN = median
  )
)

cat(
  "Wilcoxon P-value:",
  format(
    N_test$p.value,
    scientific = TRUE
  ),
  "\n"
)


# ============================================================
# 16. PUBLICATION THEME
# ============================================================

publication_theme <- theme_classic(
  base_size = 13
) +

  theme(

    plot.title = element_text(
      face = "bold",
      size = 15,
      hjust = 0.5,
      margin = margin(
        b = 5
      )
    ),

    plot.subtitle = element_text(
      size = 11.5,
      hjust = 0.5,
      colour = "grey30",
      margin = margin(
        b = 12
      )
    ),

    axis.title.x = element_text(
      face = "bold",
      size = 13,
      margin = margin(
        t = 8
      )
    ),

    axis.title.y = element_text(
      face = "bold",
      size = 13,
      margin = margin(
        r = 10
      )
    ),

    axis.text = element_text(
      size = 11,
      colour = "grey20"
    ),

    axis.line = element_line(
      linewidth = 0.65,
      colour = "grey20"
    ),

    axis.ticks = element_line(
      linewidth = 0.55,
      colour = "grey20"
    ),

    panel.grid.major.y = element_line(
      colour = "grey90",
      linewidth = 0.35
    ),

    panel.grid.major.x = element_blank(),

    panel.grid.minor = element_blank(),

    legend.position = "none",

    plot.margin = margin(
      t = 15,
      r = 20,
      b = 15,
      l = 20
    )
  )


# ============================================================
# 17. FIGURE 1 — GLEASON SCORE
# ============================================================

gleason_plot <- score_df %>%
  filter(
    !is.na(gleason_score),
    !is.na(DMRS)
  )

gleason_plot$Gleason <- factor(
  gleason_plot$gleason_score,
  levels = c(
    6,
    7,
    8,
    9,
    10
  )
)

gleason_colors <- c(
  "6"  = "#3B6FB6",
  "7"  = "#6BAED6",
  "8"  = "#55B89D",
  "9"  = "#F47C48",
  "10" = "#D94A45"
)

gleason_label <- paste0(
  "Spearman \u03C1 = ",
  sprintf(
    "%.3f",
    unname(gleason_test$estimate)
  ),
  "\nP = ",
  format(
    gleason_test$p.value,
    scientific = TRUE,
    digits = 2
  )
)

p1 <- ggplot(
  gleason_plot,
  aes(
    x = Gleason,
    y = DMRS,
    fill = Gleason
  )
) +

  geom_boxplot(
    width = 0.58,
    alpha = 0.78,
    outlier.shape = NA,
    linewidth = 0.75,
    colour = "grey20"
  ) +

  geom_jitter(
    aes(
      colour = Gleason
    ),
    width = 0.12,
    alpha = 0.48,
    size = 1.55
  ) +

  scale_fill_manual(
    values = gleason_colors
  ) +

  scale_colour_manual(
    values = gleason_colors
  ) +

  annotate(
    "label",
    x = 1.15,
    y = max(
      gleason_plot$DMRS,
      na.rm = TRUE
    ) * 0.95,
    label = gleason_label,
    hjust = 0,
    vjust = 1,
    size = 3.8,
    fontface = "bold",
    linewidth = 0.3,
    fill = "white"
  ) +

  labs(
    title =
      "Developmental Matrisome Reactivation Across Gleason Scores",
    subtitle =
      "TCGA-PRAD primary tumors",
    x =
      "Gleason score",
    y =
      "DMRS"
  ) +

  publication_theme


ggsave(
  file.path(
    figdir,
    "DMRS_Gleason_publication.pdf"
  ),
  p1,
  width = 8.2,
  height = 6.2,
  units = "in"
)

ggsave(
  file.path(
    figdir,
    "DMRS_Gleason_publication.png"
  ),
  p1,
  width = 8.2,
  height = 6.2,
  units = "in",
  dpi = 600,
  bg = "white"
)


# ============================================================
# 18. FIGURE 2 — PATHOLOGICAL T STAGE
# ============================================================

T_colors <- c(
  "T2" = "#4C8CCB",
  "T3/T4" = "#E15759"
)

T_label <- paste0(
  "Wilcoxon P = ",
  format(
    T_test$p.value,
    scientific = TRUE,
    digits = 2
  )
)

p2 <- ggplot(
  tempT,
  aes(
    x = T_group,
    y = DMRS,
    fill = T_group
  )
) +

  geom_boxplot(
    width = 0.55,
    alpha = 0.80,
    outlier.shape = NA,
    linewidth = 0.8,
    colour = "grey20"
  ) +

  geom_jitter(
    aes(
      colour = T_group
    ),
    width = 0.12,
    alpha = 0.48,
    size = 1.55
  ) +

  scale_fill_manual(
    values = T_colors
  ) +

  scale_colour_manual(
    values = T_colors
  ) +

  annotate(
    "label",
    x = 1.5,
    y = max(
      tempT$DMRS,
      na.rm = TRUE
    ) * 0.95,
    label = T_label,
    size = 3.8,
    fontface = "bold",
    linewidth = 0.3,
    fill = "white"
  ) +

  labs(
    title =
      "DMRS by Pathological T Stage",
    subtitle =
      "TCGA-PRAD primary tumors",
    x =
      "Pathological T stage",
    y =
      "DMRS"
  ) +

  publication_theme


ggsave(
  file.path(
    figdir,
    "DMRS_pathologic_T_publication.pdf"
  ),
  p2,
  width = 7.2,
  height = 6.0,
  units = "in"
)

ggsave(
  file.path(
    figdir,
    "DMRS_pathologic_T_publication.png"
  ),
  p2,
  width = 7.2,
  height = 6.0,
  units = "in",
  dpi = 600,
  bg = "white"
)


# ============================================================
# 19. FIGURE 3 — LYMPH-NODE STATUS
# ============================================================

N_colors <- c(
  "N0" = "#4C8CCB",
  "N1" = "#F28E3B"
)

N_label <- paste0(
  "Wilcoxon P = ",
  format(
    N_test$p.value,
    scientific = TRUE,
    digits = 2
  )
)

p3 <- ggplot(
  tempN,
  aes(
    x = N_group,
    y = DMRS,
    fill = N_group
  )
) +

  geom_boxplot(
    width = 0.55,
    alpha = 0.80,
    outlier.shape = NA,
    linewidth = 0.8,
    colour = "grey20"
  ) +

  geom_jitter(
    aes(
      colour = N_group
    ),
    width = 0.12,
    alpha = 0.48,
    size = 1.55
  ) +

  scale_fill_manual(
    values = N_colors
  ) +

  scale_colour_manual(
    values = N_colors
  ) +

  annotate(
    "label",
    x = 1.5,
    y = max(
      tempN$DMRS,
      na.rm = TRUE
    ) * 0.95,
    label = N_label,
    size = 3.8,
    fontface = "bold",
    linewidth = 0.3,
    fill = "white"
  ) +

  labs(
    title =
      "DMRS by Pathological Lymph-Node Status",
    subtitle =
      "TCGA-PRAD primary tumors",
    x =
      "Pathological N stage",
    y =
      "DMRS"
  ) +

  publication_theme


ggsave(
  file.path(
    figdir,
    "DMRS_pathologic_N_publication.pdf"
  ),
  p3,
  width = 7.2,
  height = 6.0,
  units = "in"
)

ggsave(
  file.path(
    figdir,
    "DMRS_pathologic_N_publication.png"
  ),
  p3,
  width = 7.2,
  height = 6.0,
  units = "in",
  dpi = 600,
  bg = "white"
)


# ============================================================
# 20. FIGURE 4 — TPT1 VS DMRS
# ============================================================

tpt1_plot <- score_df %>%
  filter(
    !is.na(TPT1),
    !is.na(DMRS)
  )

tpt1_label <- paste0(
  "Spearman \u03C1 = ",
  sprintf(
    "%.3f",
    unname(tpt1_test$estimate)
  ),
  "\nP = ",
  format(
    tpt1_test$p.value,
    scientific = TRUE,
    digits = 2
  )
)

p4 <- ggplot(
  tpt1_plot,
  aes(
    x = TPT1,
    y = DMRS
  )
) +

  geom_point(
    shape = 21,
    colour = "#3B75AF",
    fill = "#9CC8E5",
    alpha = 0.58,
    size = 2.0,
    stroke = 0.35
  ) +

  geom_smooth(
    method = "lm",
    formula = y ~ x,
    se = TRUE,
    colour = "#C73E32",
    fill = "#F3B5AE",
    linewidth = 0.9,
    alpha = 0.30
  ) +

  annotate(
    "label",
    x = min(
      tpt1_plot$TPT1,
      na.rm = TRUE
    ) + 0.15,
    y = max(
      tpt1_plot$DMRS,
      na.rm = TRUE
    ) * 0.95,
    label = tpt1_label,
    hjust = 0,
    vjust = 1,
    size = 3.8,
    fontface = "bold",
    linewidth = 0.3,
    fill = "white"
  ) +

  labs(
    title =
      "TPT1 Expression and Developmental Matrisome Reactivation",
    subtitle =
      "TCGA-PRAD primary tumors",
    x =
      expression(log[2] * "(TPT1 TPM + 1)"),
    y =
      "DMRS"
  ) +

  publication_theme


ggsave(
  file.path(
    figdir,
    "DMRS_TPT1_publication.pdf"
  ),
  p4,
  width = 7.5,
  height = 6.0,
  units = "in"
)

ggsave(
  file.path(
    figdir,
    "DMRS_TPT1_publication.png"
  ),
  p4,
  width = 7.5,
  height = 6.0,
  units = "in",
  dpi = 600,
  bg = "white"
)


# ============================================================
# 21. FINISH
# ============================================================

cat("\n====================================\n")
cat("PUBLICATION FIGURES SAVED\n")
cat("====================================\n")

cat(
  "\n1. DMRS_Gleason_publication\n",
  "2. DMRS_pathologic_T_publication\n",
  "3. DMRS_pathologic_N_publication\n",
  "4. DMRS_TPT1_publication\n",
  sep = ""
)

cat(
  "\nResults directory:",
  outdir,
  "\n"
)

cat(
  "Figures directory:",
  figdir,
  "\n"
)

cat(
  "\n=== DMRS analysis complete ===\n"
)
