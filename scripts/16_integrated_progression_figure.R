library(ggplot2)

# ------------------------------------------------------------
# Load integrated results
# ------------------------------------------------------------

file <- paste0(
  "results/reactivation/integrated_progression/",
  "developmental_cancer_metastasis_integrated.csv"
)

df <- read.csv(file, stringsAsFactors = FALSE)

# ------------------------------------------------------------
# Convert evidence into standardized directional scores
#
# +2 = strong increase/support
# +1 = increase/support
#  0 = not significant
# -1 = decrease
#
# These are evidence categories, NOT expression values.
# ------------------------------------------------------------

plot_data <- data.frame()

for (i in seq_len(nrow(df))) {

  gene <- df$Gene[i]

  # Developmental evidence:
  # all 11 are fetal-high / adult-suppressed
  fetal_score <- 1
  adult_score <- -1

  # TCGA primary cancer reactivation
  if (
    !is.na(df$TCGA_FDR[i]) &&
    df$TCGA_FDR[i] < 0.05 &&
    df$TCGA_log2FC[i] >= 1
  ) {
    cancer_score <- 2
  } else if (
    !is.na(df$TCGA_FDR[i]) &&
    df$TCGA_FDR[i] < 0.05 &&
    df$TCGA_log2FC[i] > 0
  ) {
    cancer_score <- 1
  } else {
    cancer_score <- 0
  }

  # Metastatic progression
  if (
    !is.na(df$Metastasis_FDR[i]) &&
    df$Metastasis_FDR[i] < 0.05 &&
    df$Metastasis_delta[i] > 0
  ) {
    meta_score <- 1
  } else if (
    !is.na(df$Metastasis_FDR[i]) &&
    df$Metastasis_FDR[i] < 0.05 &&
    df$Metastasis_delta[i] < 0
  ) {
    meta_score <- -1
  } else {
    meta_score <- 0
  }

  temp <- data.frame(
    Gene = gene,
    Stage = c(
      "Fetal",
      "Adult",
      "Primary cancer",
      "Metastasis"
    ),
    Score = c(
      fetal_score,
      adult_score,
      cancer_score,
      meta_score
    )
  )

  plot_data <- rbind(plot_data, temp)
}

# ------------------------------------------------------------
# Gene ordering
# ------------------------------------------------------------

gene_order <- df$Gene

plot_data$Gene <- factor(
  plot_data$Gene,
  levels = rev(gene_order)
)

plot_data$Stage <- factor(
  plot_data$Stage,
  levels = c(
    "Fetal",
    "Adult",
    "Primary cancer",
    "Metastasis"
  )
)

# ------------------------------------------------------------
# Labels
# ------------------------------------------------------------

plot_data$Label <- ifelse(
  plot_data$Score == 2, "Strong ↑",
  ifelse(
    plot_data$Score == 1, "↑",
    ifelse(
      plot_data$Score == -1, "↓",
      "NS"
    )
  )
)

# ------------------------------------------------------------
# Plot
# ------------------------------------------------------------

p <- ggplot(
  plot_data,
  aes(
    x = Stage,
    y = Gene,
    fill = Score
  )
) +

  geom_tile(
    color = "white",
    linewidth = 1
  ) +

  geom_text(
    aes(label = Label),
    size = 3.7,
    fontface = "bold"
  ) +

  scale_fill_gradient2(
    low = "#3B6FB6",
    mid = "#F2F2F2",
    high = "#C83E4D",
    midpoint = 0,
    limits = c(-2, 2),
    breaks = c(-1, 0, 1, 2),
    labels = c(
      "Reduced",
      "Not significant",
      "Increased",
      "Strong increase"
    ),
    name = "Evidence"
  ) +

  labs(
    title = "Developmental Matrisome Reactivation Across\nProstate Cancer Progression",
    subtitle = paste0(
      "Integrated directional evidence from developmental, ",
      "primary tumour and metastatic prostate datasets"
    ),
    x = NULL,
    y = NULL,
    caption = paste0(
      "Fetal/adult: GSE86904 + developmental consensus; ",
      "Primary cancer: TCGA-PRAD; Metastasis: GSE21034.\n",
      "Colors represent directional evidence categories, ",
      "not directly comparable expression values."
    )
  ) +

  theme_classic(base_size = 13) +

  theme(
    plot.title = element_text(
      face = "bold",
      size = 17,
      hjust = 0.5,
      margin = margin(b = 8)
    ),

    plot.subtitle = element_text(
      size = 11,
      hjust = 0.5,
      margin = margin(b = 15)
    ),

    axis.text.x = element_text(
      face = "bold",
      size = 11
    ),

    axis.text.y = element_text(
      face = "italic",
      size = 11
    ),

    legend.position = "right",

    plot.caption = element_text(
      size = 8.5,
      hjust = 0,
      margin = margin(t = 12)
    ),

    plot.margin = margin(
      15, 20, 15, 15
    )
  )

# ------------------------------------------------------------
# Save
# ------------------------------------------------------------

dir.create(
  "figures/integrated_progression",
  recursive = TRUE,
  showWarnings = FALSE
)

ggsave(
  "figures/integrated_progression/Integrated_progression_heatmap.pdf",
  p,
  width = 9,
  height = 7
)

ggsave(
  "figures/integrated_progression/Integrated_progression_heatmap.png",
  p,
  width = 9,
  height = 7,
  dpi = 600
)

cat("\nIntegrated progression figure generated.\n")
cat("PDF: figures/integrated_progression/Integrated_progression_heatmap.pdf\n")
cat("PNG: figures/integrated_progression/Integrated_progression_heatmap.png\n")
