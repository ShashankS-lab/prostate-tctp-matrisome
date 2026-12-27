library(ggplot2)

# ------------------------------------------------------------
# Significant GO result for the 8 full-progression genes
# ------------------------------------------------------------

go_df <- data.frame(
  Term = "Cartilage development involved in\nendochondral bone morphogenesis",
  FDR = 0.02996843,
  GeneRatio = "3/8",
  Genes = "THBS3, COL1A1, COL2A1"
)

go_df$logFDR <- -log10(go_df$FDR)

# ------------------------------------------------------------
# Publication figure
# ------------------------------------------------------------

p <- ggplot(go_df, aes(x = 1, y = logFDR)) +

  geom_col(
    width = 0.45,
    fill = "#4472C4"
  ) +

  geom_text(
    aes(
      label = paste0(
        "FDR = ", sprintf("%.3f", FDR),
        "\nGene ratio = ", GeneRatio,
        "\nGenes: ", Genes
      )
    ),
    vjust = -0.5,
    size = 5
  ) +

  scale_x_continuous(
    breaks = 1,
    labels = go_df$Term,
    limits = c(0.5, 1.5)
  ) +

  scale_y_continuous(
    limits = c(0, 2.25),
    expand = expansion(mult = c(0, 0.05))
  ) +

  labs(
    title = "GO Biological Process Enrichment",
    subtitle = "Eight full-progression developmental matrisome genes",
    x = NULL,
    y = expression(-log[10]("BH-FDR"))
  ) +

  theme_classic(base_size = 14) +

  theme(
    plot.title = element_text(
      face = "bold",
      size = 18,
      hjust = 0.5
    ),
    plot.subtitle = element_text(
      size = 13,
      hjust = 0.5
    ),
    axis.text.x = element_text(
      size = 12,
      face = "bold"
    ),
    axis.title.y = element_text(
      face = "bold"
    ),
    axis.ticks.x = element_blank(),
    plot.margin = margin(15, 30, 20, 30)
  )

# ------------------------------------------------------------
# Save
# ------------------------------------------------------------

ggsave(
  "figures/pathway_enrichment/Full_progression_8_GO_BP_publication.png",
  p,
  width = 9,
  height = 6,
  dpi = 600
)

ggsave(
  "figures/pathway_enrichment/Full_progression_8_GO_BP_publication.pdf",
  p,
  width = 9,
  height = 6
)

cat("\nGO publication figure created successfully.\n")
