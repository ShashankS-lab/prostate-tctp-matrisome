library(data.table)
library(ggplot2)
library(ggrepel)
library(patchwork)

# ============================================================
# Publication plots
# Developmental matrisome reactivation + TPT1 association
# ============================================================

outdir <- "figures/TCGA_PRAD_publication"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

theme_pub <- theme_classic(base_size = 12) +
  theme(
    axis.title = element_text(size = 12, face = "bold"),
    axis.text = element_text(size = 10, colour = "black"),
    plot.title = element_text(size = 14, face = "bold"),
    plot.subtitle = element_text(size = 10),
    legend.title = element_text(face = "bold"),
    legend.position = "right",
    plot.margin = margin(10, 12, 10, 10)
  )

save_pub <- function(plot, name, width = 7, height = 6) {

  ggsave(
    file.path(outdir, paste0(name, ".pdf")),
    plot = plot,
    width = width,
    height = height
  )

  ggsave(
    file.path(outdir, paste0(name, ".png")),
    plot = plot,
    width = width,
    height = height,
    dpi = 600
  )
}

# ============================================================
# Read results
# ============================================================

all_deg <- fread(
  "results/cancer/TCGA_PRAD/TCGA_PRAD_all_DESeq2.csv"
)

candidates <- fread(
  "results/cancer/TCGA_PRAD/developmental_candidates_TCGA_DESeq2.csv"
)

corr <- fread(
  "results/tpt1/TPT1_reactivated_genes_spearman.csv"
)

tpm <- fread(
  "data/cancer/TCGA_PRAD/TCGA_PRAD_TPM.csv"
)

metadata <- fread(
  "data/cancer/TCGA_PRAD/TCGA_PRAD_sample_metadata.csv"
)


# ============================================================
# FIGURE 1
# Genome-wide TCGA-PRAD volcano plot
# Label top upregulated and downregulated genes
# ============================================================

all_deg[, neglog10FDR := -log10(padj)]

finite_max <- max(
  all_deg$neglog10FDR[is.finite(all_deg$neglog10FDR)],
  na.rm = TRUE
)

all_deg[
  is.infinite(neglog10FDR),
  neglog10FDR := finite_max + 1
]

all_deg[, DEG_status := "Not significant"]

all_deg[
  !is.na(padj) &
  padj < 0.05 &
  log2FoldChange >= 1,
  DEG_status := "Upregulated"
]

all_deg[
  !is.na(padj) &
  padj < 0.05 &
  log2FoldChange <= -1,
  DEG_status := "Downregulated"
]

candidate_genes <- unique(candidates$GENE)

all_deg[, Developmental_candidate :=
          gene_name %in% candidate_genes]

# ------------------------------------------------------------
# Select top 10 UP and top 10 DOWN genes
# Ranking primarily by fold change among significant DEGs
# ------------------------------------------------------------

top_up <- all_deg[
  DEG_status == "Upregulated" &
  !is.na(gene_name)
][
  order(-log2FoldChange, padj)
][1:min(10, .N)]

top_down <- all_deg[
  DEG_status == "Downregulated" &
  !is.na(gene_name)
][
  order(log2FoldChange, padj)
][1:min(10, .N)]

top_labels <- rbind(
  top_up,
  top_down,
  fill = TRUE
)

# Strict developmental reactivation genes
strict_dev_genes <- c(
  "COL2A1",
  "CTHRC1",
  "CXCL14"
)

strict_labels <- all_deg[
  gene_name %in% strict_dev_genes
]

# Avoid duplicating these genes in general labels
top_labels <- top_labels[
  !gene_name %in% strict_dev_genes
]

p1 <- ggplot(
  all_deg,
  aes(
    x = log2FoldChange,
    y = neglog10FDR
  )
) +

  # Genome-wide genes
  geom_point(
    aes(colour = DEG_status),
    alpha = 0.45,
    size = 1.1
  ) +

  # Outline all 52 developmental candidates
  geom_point(
    data = all_deg[Developmental_candidate == TRUE],
    shape = 21,
    fill = NA,
    colour = "black",
    stroke = 0.45,
    size = 2
  ) +

  # Highlight strict developmental reactivation genes
  geom_point(
    data = strict_labels,
    shape = 21,
    fill = "#FFD92F",
    colour = "black",
    stroke = 0.8,
    size = 3.2
  ) +

  # DEG thresholds
  geom_vline(
    xintercept = c(-1, 1),
    linetype = "dashed",
    linewidth = 0.5
  ) +

  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed",
    linewidth = 0.5
  ) +

  # Top genome-wide DEG labels
  geom_text_repel(
    data = top_labels,
    aes(label = gene_name),
    size = 3.1,
    fontface = "bold",
    box.padding = 0.45,
    point.padding = 0.25,
    min.segment.length = 0,
    segment.size = 0.3,
    max.overlaps = Inf,
    seed = 123
  ) +

  # Label our 3 strict developmental genes separately
  geom_text_repel(
    data = strict_labels,
    aes(label = gene_name),
    size = 3.8,
    fontface = "bold",
    box.padding = 0.6,
    point.padding = 0.4,
    min.segment.length = 0,
    segment.size = 0.4,
    max.overlaps = Inf,
    seed = 321
  ) +

  scale_colour_manual(
    values = c(
      "Downregulated" = "#377EB8",
      "Not significant" = "grey78",
      "Upregulated" = "#D73027"
    )
  ) +

  labs(
    title = "TCGA-PRAD differential expression",
    subtitle =
      "Primary tumor (n = 501) vs solid tissue normal (n = 52)",
    x = expression(log[2]~fold~change~"(Tumor / Normal)"),
    y = expression(-log[10]~FDR),
    colour = "DEG status"
  ) +

  coord_cartesian(
    clip = "off"
  ) +

  theme_pub +

  theme(
    plot.title = element_text(
      size = 15,
      face = "bold",
      margin = margin(b = 5)
    ),
    plot.subtitle = element_text(
      size = 11,
      margin = margin(b = 8)
    ),
    legend.position = "right",
    plot.margin = margin(
      t = 15,
      r = 35,
      b = 15,
      l = 15
    )
  )

save_pub(
  p1,
  "Figure1_TCGA_PRAD_volcano",
  width = 10,
  height = 7.5
)



# ============================================================
# FIGURE 2
# All 52 developmental candidates
# ============================================================

candidates[, Plot_status := "Other developmental candidate"]

candidates[
  !is.na(padj) &
  padj < 0.05 &
  log2FoldChange > 0,
  Plot_status := "Significant reactivation"
]

candidates[
  !is.na(padj) &
  padj < 0.05 &
  log2FoldChange >= 1,
  Plot_status := "Strict reactivation"
]

candidates[
  !is.na(padj) &
  padj < 0.05 &
  log2FoldChange < 0,
  Plot_status := "Significantly reduced"
]

candidates[, GENE := factor(
  GENE,
  levels = GENE[order(log2FoldChange)]
)]

p2 <- ggplot(
  candidates,
  aes(
    x = GENE,
    y = log2FoldChange,
    fill = Plot_status
  )
) +

  geom_col(width = 0.75) +

  geom_hline(
    yintercept = 0,
    linewidth = 0.5
  ) +

  geom_hline(
    yintercept = c(-1, 1),
    linetype = "dashed",
    linewidth = 0.4
  ) +

  coord_flip() +

  scale_fill_manual(
    values = c(
      "Strict reactivation" = "#B2182B",
      "Significant reactivation" = "#EF8A62",
      "Significantly reduced" = "#2166AC",
      "Other developmental candidate" = "grey75"
    )
  ) +

  labs(
    title = "Cancer reactivation of developmental matrisome candidates",
    subtitle =
      "52 fetal-high, adult-suppressed developmental candidates",
    x = NULL,
    y = expression(log[2]~fold~change~"(Tumor / Normal)"),
    fill = "Classification"
  ) +

  theme_pub +
  theme(
    axis.text.y = element_text(size = 7)
  )

save_pub(
  p2,
  "Figure2_52_developmental_candidates",
  width = 8,
  height = 11
)

# ============================================================
# FIGURE 3
# TPT1 correlation summary
# ============================================================

corr[, FDR_status := ifelse(
  FDR < 0.05,
  "FDR < 0.05",
  "Not significant"
)]

corr[, GENE := factor(
  GENE,
  levels = GENE[order(Spearman_rho)]
)]

p3 <- ggplot(
  corr,
  aes(
    x = GENE,
    y = Spearman_rho,
    fill = FDR_status
  )
) +

  geom_col(width = 0.7) +

  geom_hline(
    yintercept = 0,
    linewidth = 0.5
  ) +

  coord_flip() +

  scale_fill_manual(
    values = c(
      "FDR < 0.05" = "#7B3294",
      "Not significant" = "grey75"
    )
  ) +

  labs(
    title = "Association of TPT1 with cancer-reactivated matrisome genes",
    subtitle =
      "Spearman correlation across 501 TCGA-PRAD primary tumors",
    x = NULL,
    y = expression(Spearman~rho),
    fill = NULL
  ) +

  theme_pub

save_pub(
  p3,
  "Figure3_TPT1_correlation_summary",
  width = 7,
  height = 6
)

# ============================================================
# FIGURE 4
# Individual TPT1 correlation plots
# ============================================================

tumor_samples <- metadata[
  sample_type == "Primary Tumor",
  sample_id
]

tpt1_row <- tpm[gene_name == "TPT1"]

if (nrow(tpt1_row) != 1) {
  stop("Expected exactly one TPT1 row")
}

tpt1_expr <- log2(
  as.numeric(tpt1_row[, ..tumor_samples]) + 1
)

significant_genes <- corr[
  FDR < 0.05,
  as.character(GENE)
]

# Order biologically/result-wise
preferred_order <- c(
  "COL2A1",
  "CTHRC1",
  "COL1A1",
  "THBS2",
  "DTL",
  "THBS3",
  "MST1"
)

significant_genes <- preferred_order[
  preferred_order %in% significant_genes
]

scatter_plots <- list()

for (gene in significant_genes) {

  gene_row <- tpm[gene_name == gene]

  if (nrow(gene_row) != 1) {
    next
  }

  gene_expr <- log2(
    as.numeric(gene_row[, ..tumor_samples]) + 1
  )

  df <- data.frame(
    TPT1 = tpt1_expr,
    Gene = gene_expr
  )

  stat <- corr[as.character(GENE) == gene]

  annotation <- paste0(
    "Spearman \u03c1 = ",
    sprintf("%.2f", stat$Spearman_rho),
    "\nFDR = ",
    format(
      stat$FDR,
      scientific = TRUE,
      digits = 2
    )
  )

  p <- ggplot(
    df,
    aes(
      x = TPT1,
      y = Gene
    )
  ) +

    geom_point(
      alpha = 0.45,
      size = 1.5
    ) +

    geom_smooth(
      method = "lm",
      se = TRUE,
      linewidth = 0.7
    ) +

    annotate(
      "text",
      x = -Inf,
      y = Inf,
      label = annotation,
      hjust = -0.1,
      vjust = 1.2,
      size = 3.5
    ) +

    labs(
      title = gene,
      x = expression(log[2]~"(TPT1 TPM + 1)"),
      y = paste0("log2(", gene, " TPM + 1)")
    ) +

    theme_pub +
    theme(
      legend.position = "none",
      plot.title = element_text(
        hjust = 0.5,
        size = 13
      )
    )

  scatter_plots[[gene]] <- p

  save_pub(
    p,
    paste0("TPT1_vs_", gene),
    width = 5.5,
    height = 5
  )
}

# ============================================================
# Combined correlation figure
# ============================================================

if (length(scatter_plots) > 0) {

  combined <- wrap_plots(
    scatter_plots,
    ncol = 2
  ) +
    plot_annotation(
      title =
        "TPT1-associated developmental matrisome reactivation in prostate cancer",
      subtitle =
        "TCGA-PRAD primary tumors (n = 501)"
    )

  save_pub(
    combined,
    "Figure4_TPT1_significant_correlations",
    width = 11,
    height = 14
  )
}

# ============================================================
# FIGURE 5
# Strict reactivated developmental matrisome DEGs
# ============================================================

strict <- fread(
  paste0(
    "results/cancer/TCGA_PRAD/strict_DEG/",
    "reactivated_log2FC1_FDR005.csv"
  )
)

strict[, GENE := factor(
  GENE,
  levels = GENE[order(log2FoldChange)]
)]

p5 <- ggplot(
  strict,
  aes(
    x = GENE,
    y = log2FoldChange
  )
) +

  geom_col(
    width = 0.62,
    fill = "#B2182B"
  ) +

  # log2FC threshold
  geom_hline(
    yintercept = 1,
    linetype = "dashed",
    linewidth = 0.5
  ) +

  # Values
  geom_text(
    aes(
      label = sprintf("%.2f", log2FoldChange)
    ),
    hjust = -0.25,
    size = 4,
    fontface = "bold"
  ) +

  coord_flip(
    clip = "off"
  ) +

  scale_y_continuous(
    limits = c(0, 5.8),
    breaks = 0:5,
    expand = expansion(
      mult = c(0, 0.02)
    )
  ) +

  labs(
    title =
      "Strictly reactivated developmental\nmatrisome genes",
    subtitle =
      expression(
        log[2]*"FC" >= 1~"and FDR < 0.05"
      ),
    x = NULL,
    y = expression(
      log[2]~fold~change~"(Tumor / Normal)"
    )
  ) +

  theme_pub +

  theme(
    plot.title = element_text(
      size = 15,
      face = "bold",
      lineheight = 1.05,
      margin = margin(b = 7)
    ),

    plot.subtitle = element_text(
      size = 11,
      margin = margin(b = 12)
    ),

    axis.text.y = element_text(
      size = 12,
      face = "bold"
    ),

    axis.text.x = element_text(
      size = 10
    ),

    legend.position = "none",

    plot.margin = margin(
      t = 20,
      r = 35,
      b = 15,
      l = 15
    )
  )

save_pub(
  p5,
  "Figure5_strict_reactivated_DEGs",
  width = 8,
  height = 5.5
)


cat("\n========================================\n")
cat("PUBLICATION FIGURES GENERATED\n")
cat("========================================\n")
cat("Output directory:", outdir, "\n\n")

cat("Figure 1: TCGA-PRAD volcano plot\n")
cat("Figure 2: 52 developmental candidate DEG plot\n")
cat("Figure 3: TPT1 correlation summary\n")
cat("Figure 4: 7 significant TPT1 correlation plots\n")
cat("Figure 5: 3 strict reactivated DEGs\n")

cat("\nBoth PDF and 600-dpi PNG versions generated.\n")
cat("Analysis results were NOT modified.\n")
