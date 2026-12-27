suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
})

cat("=== Creating final publication summary figure ===\n")

# ============================================================
# 1. PATHS
# ============================================================

input_file <-
  "results/final_summary/final_integrated_gene_table.csv"

figdir <-
  "figures/final_summary"

dir.create(
  figdir,
  recursive = TRUE,
  showWarnings = FALSE
)

df <- read.csv(
  input_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

cat("Genes loaded:", nrow(df), "\n")


# ============================================================
# 2. GENE ORDER
# ============================================================

df <- df %>%
  arrange(
    desc(Clinical_support_count),
    desc(TCGA_log2FC)
  )

gene_order <- rev(df$Gene)


# ============================================================
# 3. PANEL A — DISCOVERY FUNNEL
# ============================================================

funnel <- data.frame(
  Stage = factor(
    c(
      "Matrisome",
      "Developmental\nconsensus",
      "Fetal-high /\nadult-suppressed",
      "Primary cancer\nreactivated",
      "Complete\nprogression",
      "Clinically\nconsistent"
    ),
    levels = c(
      "Matrisome",
      "Developmental\nconsensus",
      "Fetal-high /\nadult-suppressed",
      "Primary cancer\nreactivated",
      "Complete\nprogression",
      "Clinically\nconsistent"
    )
  ),
  N = c(
    1118,
    465,
    52,
    11,
    8,
    7
  )
)

pA <- ggplot(
  funnel,
  aes(
    x = Stage,
    y = N
  )
) +
  geom_col(
    width = 0.68,
    fill = "#4472C4"
  ) +
  geom_text(
    aes(
      label = N
    ),
    vjust = -0.45,
    fontface = "bold",
    size = 4
  ) +
  scale_y_continuous(
    expand = expansion(
      mult = c(0, 0.12)
    )
  ) +
  labs(
    title = "A. Developmental matrisome discovery pipeline",
    x = NULL,
    y = "Number of genes"
  ) +
  theme_classic(
    base_size = 11
  ) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 12
    ),
    axis.text.x = element_text(
      size = 8.5
    ),
    axis.title.y = element_text(
      face = "bold"
    )
  )


# ============================================================
# 4. PANEL B — INTEGRATED EVIDENCE MATRIX
# ============================================================

evidence <- df %>%
  transmute(
    Gene,
    Development = ifelse(
      Developmental_high_confidence == "Yes",
      1,
      0
    ),
    `Primary cancer` = ifelse(
      Primary_cancer_reactivated == "Yes",
      1,
      0
    ),
    Metastasis = ifelse(
      Higher_in_metastasis == "Yes",
      1,
      0
    ),
    Gleason = ifelse(
      Higher_with_Gleason == "Yes",
      1,
      0
    ),
    `T stage` = ifelse(
      Higher_in_T3_T4 == "Yes",
      1,
      0
    ),
    `N stage` = ifelse(
      Higher_in_N1 == "Yes",
      1,
      0
    )
  ) %>%
  pivot_longer(
    -Gene,
    names_to = "Evidence",
    values_to = "Support"
  )

evidence$Gene <- factor(
  evidence$Gene,
  levels = gene_order
)

evidence$Evidence <- factor(
  evidence$Evidence,
  levels = c(
    "Development",
    "Primary cancer",
    "Metastasis",
    "Gleason",
    "T stage",
    "N stage"
  )
)

evidence$Label <- ifelse(
  evidence$Support == 1,
  "+",
  "-"
)

pB <- ggplot(
  evidence,
  aes(
    x = Evidence,
    y = Gene,
    fill = factor(Support)
  )
) +
  geom_tile(
    colour = "white",
    linewidth = 1
  ) +
  geom_text(
    aes(
      label = Label
    ),
    size = 4,
    fontface = "bold"
  ) +
  scale_fill_manual(
    values = c(
      "0" = "#E8E8E8",
      "1" = "#63B179"
    ),
    labels = c(
      "No significant support",
      "Supported"
    ),
    name = NULL
  ) +
  labs(
    title = "B. Evidence across development and cancer progression",
    x = NULL,
    y = NULL
  ) +
  theme_minimal(
    base_size = 11
  ) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 12
    ),
    panel.grid = element_blank(),
    axis.text.x = element_text(
      angle = 35,
      hjust = 1
    ),
    axis.text.y = element_text(
      face = "italic"
    ),
    legend.position = "bottom"
  )


# ============================================================
# 5. PANEL C — TPT1 CORRELATION
# ============================================================

tpt <- df %>%
  mutate(
    Gene = factor(
      Gene,
      levels = gene_order
    ),
    Significant = ifelse(
      TPT1_FDR < 0.05,
      "FDR < 0.05",
      "Not significant"
    )
  )

pC <- ggplot(
  tpt,
  aes(
    x = TPT1_rho,
    y = Gene,
    fill = Significant
  )
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    linewidth = 0.5,
    colour = "grey40"
  ) +
  geom_col(
    width = 0.65
  ) +
  scale_fill_manual(
    values = c(
      "FDR < 0.05" = "#D55E00",
      "Not significant" = "#BDBDBD"
    )
  ) +
  labs(
    title = "C. Gene-specific association with TPT1",
    subtitle = "Spearman correlation in TCGA-PRAD primary tumors",
    x = "Spearman rho",
    y = NULL,
    fill = NULL
  ) +
  theme_classic(
    base_size = 11
  ) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 12
    ),
    plot.subtitle = element_text(
      size = 9
    ),
    axis.text.y = element_text(
      face = "italic"
    ),
    legend.position = "bottom"
  )


# ============================================================
# 6. PANEL D — PROGRAM-LEVEL SUMMARY
# ============================================================

program <- data.frame(
  Comparison = factor(
    c(
      "DMRS vs\nGleason",
      "DMRS vs\nStroma",
      "TPT1 vs\nStroma",
      "TPT1 vs DMRS\nunadjusted",
      "TPT1 vs DMRS\nstroma-adjusted"
    ),
    levels = c(
      "DMRS vs\nGleason",
      "DMRS vs\nStroma",
      "TPT1 vs\nStroma",
      "TPT1 vs DMRS\nunadjusted",
      "TPT1 vs DMRS\nstroma-adjusted"
    )
  ),
  Rho = c(
    0.4774669,
    0.4244,
    -0.1951,
    -0.2642,
    -0.2043
  )
)

program$Direction <- ifelse(
  program$Rho > 0,
  "Positive",
  "Negative"
)

pD <- ggplot(
  program,
  aes(
    x = Comparison,
    y = Rho,
    fill = Direction
  )
) +
  geom_hline(
    yintercept = 0,
    linewidth = 0.5,
    colour = "grey40"
  ) +
  geom_col(
    width = 0.62
  ) +
  geom_text(
    aes(
      label = sprintf(
        "%.2f",
        Rho
      )
    ),
    vjust = ifelse(
      program$Rho > 0,
      -0.5,
      1.5
    ),
    size = 3.5,
    fontface = "bold"
  ) +
  scale_fill_manual(
    values = c(
      "Positive" = "#4C78A8",
      "Negative" = "#E45756"
    )
  ) +
  scale_y_continuous(
    limits = c(
      -0.38,
      0.60
    )
  ) +
  labs(
    title = "D. Program-level clinical and stromal relationships",
    x = NULL,
    y = "Correlation coefficient",
    fill = NULL
  ) +
  theme_classic(
    base_size = 11
  ) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 12
    ),
    axis.text.x = element_text(
      size = 8.5
    ),
    legend.position = "bottom"
  )


# ============================================================
# 7. COMBINE
# ============================================================

final_plot <-
  (pA | pB) /
  (pC | pD) +
  plot_annotation(
    title =
      "Developmental Matrisome Reactivation During Prostate Cancer Progression",
    subtitle =
      "Integrated evidence from developmental prostate, TCGA-PRAD and metastatic prostate cancer",
    theme = theme(
      plot.title = element_text(
        face = "bold",
        size = 17,
        hjust = 0.5
      ),
      plot.subtitle = element_text(
        size = 11,
        hjust = 0.5,
        colour = "grey30"
      )
    )
  )


# ============================================================
# 8. SAVE
# ============================================================

ggsave(
  file.path(
    figdir,
    "Final_integrated_study_summary.pdf"
  ),
  final_plot,
  width = 15,
  height = 11,
  units = "in"
)

ggsave(
  file.path(
    figdir,
    "Final_integrated_study_summary.png"
  ),
  final_plot,
  width = 15,
  height = 11,
  units = "in",
  dpi = 600,
  bg = "white"
)

cat("\n====================================\n")
cat("FINAL PUBLICATION FIGURE CREATED\n")
cat("====================================\n")

cat(
  "\nPDF:",
  file.path(
    figdir,
    "Final_integrated_study_summary.pdf"
  ),
  "\n"
)

cat(
  "PNG:",
  file.path(
    figdir,
    "Final_integrated_study_summary.png"
  ),
  "\n"
)

cat("\n=== Script 22 complete ===\n")
