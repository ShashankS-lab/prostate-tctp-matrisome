suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
  library(dplyr)
  library(ggplot2)
})

cat("=== Developmental matrisome pathway enrichment ===\n\n")

# ------------------------------------------------------------
# Directories
# ------------------------------------------------------------

outdir <- "results/reactivation/pathway_enrichment"
figdir <- "figures/pathway_enrichment"

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(figdir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# 52 developmental candidates
# ------------------------------------------------------------

candidate_file <-
  "results/development/final_candidates/fetal_high_adult_suppressed_high_confidence.csv"

cand <- read.csv(
  candidate_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

cat("Candidate-file columns:\n")
print(colnames(cand))

# Detect gene-symbol column
possible_gene_cols <- c(
  "GENE", "Gene", "gene",
  "SYMBOL", "Symbol", "symbol",
  "Annotated Gene"
)

gene_col <- possible_gene_cols[
  possible_gene_cols %in% colnames(cand)
][1]

if (is.na(gene_col)) {
  stop("Could not identify gene-symbol column in candidate file.")
}

genes52 <- unique(
  cand[[gene_col]][
    !is.na(cand[[gene_col]]) &
    cand[[gene_col]] != ""
  ]
)

cat("\n52-set genes detected:", length(genes52), "\n")

# ------------------------------------------------------------
# 11 cancer-reactivated developmental genes
# ------------------------------------------------------------

genes11 <- c(
  "COL2A1",
  "CTHRC1",
  "CXCL14",
  "MST1",
  "THBS2",
  "IGFBP2",
  "CRISPLD1",
  "THBS3",
  "DTL",
  "COL1A1",
  "MDK"
)

# ------------------------------------------------------------
# 8 full-progression genes
# fetal -> adult suppression -> primary cancer -> metastasis
# ------------------------------------------------------------

genes8 <- c(
  "DTL",
  "CTHRC1",
  "THBS3",
  "COL1A1",
  "MST1",
  "THBS2",
  "COL2A1",
  "CRISPLD1"
)

# ------------------------------------------------------------
# Matrisome background
# Use developmental consensus universe
# ------------------------------------------------------------

consensus_file <-
  "results/development/consensus/developmental_matrisome_consensus.csv"

if (!file.exists(consensus_file)) {

  files <- list.files(
    "results/development/consensus",
    pattern = "\\.csv$",
    full.names = TRUE
  )

  cat("\nConsensus files found:\n")
  print(files)

  consensus_file <- files[1]
}

background_df <- read.csv(
  consensus_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

bg_gene_col <- possible_gene_cols[
  possible_gene_cols %in% colnames(background_df)
][1]

if (is.na(bg_gene_col)) {
  stop("Could not identify gene-symbol column in background file.")
}

background_genes <- unique(
  background_df[[bg_gene_col]][
    !is.na(background_df[[bg_gene_col]]) &
    background_df[[bg_gene_col]] != ""
  ]
)

cat("Matrisome background genes:", length(background_genes), "\n")

# ------------------------------------------------------------
# SYMBOL -> ENTREZID
# ------------------------------------------------------------

convert_genes <- function(symbols) {

  x <- AnnotationDbi::select(
    org.Hs.eg.db,
    keys = unique(symbols),
    keytype = "SYMBOL",
    columns = c("SYMBOL", "ENTREZID")
  )

  x <- x[
    !is.na(x$ENTREZID),
  ]

  x <- x[
    !duplicated(x$SYMBOL),
  ]

  return(x)
}

map52 <- convert_genes(genes52)
map11 <- convert_genes(genes11)
map8  <- convert_genes(genes8)
mapBG <- convert_genes(background_genes)

cat("\nMapped genes:\n")
cat("52 set:", nrow(map52), "\n")
cat("11 set:", nrow(map11), "\n")
cat("8 set :", nrow(map8), "\n")
cat("Background:", nrow(mapBG), "\n")

write.csv(
  map52,
  file.path(outdir, "gene_mapping_52.csv"),
  row.names = FALSE
)

write.csv(
  map11,
  file.path(outdir, "gene_mapping_11.csv"),
  row.names = FALSE
)

write.csv(
  map8,
  file.path(outdir, "gene_mapping_8.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------
# Enrichment function
# ------------------------------------------------------------

run_enrichment <- function(mapping, setname) {

  genes <- unique(mapping$ENTREZID)
  universe <- unique(mapBG$ENTREZID)

  # Restrict test genes to background
  genes <- intersect(genes, universe)

  cat(
    "\nRunning enrichment:",
    setname,
    "- genes:",
    length(genes),
    "\n"
  )

  # GO Biological Process
  ego <- enrichGO(
    gene = genes,
    universe = universe,
    OrgDb = org.Hs.eg.db,
    keyType = "ENTREZID",
    ont = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    qvalueCutoff = 0.20,
    readable = TRUE
  )

  go_df <- as.data.frame(ego)

  write.csv(
    go_df,
    file.path(
      outdir,
      paste0(setname, "_GO_BP.csv")
    ),
    row.names = FALSE
  )

  # KEGG
  ekegg <- tryCatch(

    enrichKEGG(
      gene = genes,
      universe = universe,
      organism = "hsa",
      pAdjustMethod = "BH",
      pvalueCutoff = 0.05,
      qvalueCutoff = 0.20
    ),

    error = function(e) {
      cat(
        "KEGG error for",
        setname,
        ":",
        conditionMessage(e),
        "\n"
      )
      return(NULL)
    }
  )

  if (!is.null(ekegg)) {

    kegg_df <- as.data.frame(ekegg)

    write.csv(
      kegg_df,
      file.path(
        outdir,
        paste0(setname, "_KEGG.csv")
      ),
      row.names = FALSE
    )

  } else {

    kegg_df <- data.frame()

  }

  # ----------------------------------------------------------
  # GO plot
  # ----------------------------------------------------------

  if (nrow(go_df) > 0) {

    plot_df <- go_df %>%
      arrange(p.adjust) %>%
      head(15)

    plot_df$Description <- factor(
      plot_df$Description,
      levels = rev(plot_df$Description)
    )

    p <- ggplot(
      plot_df,
      aes(
        x = -log10(p.adjust),
        y = Description
      )
    ) +
      geom_col() +
      labs(
        title = paste(
          setname,
          "GO Biological Process enrichment"
        ),
        x = expression(-log[10]("BH-FDR")),
        y = NULL
      ) +
      theme_bw(base_size = 12) +
      theme(
        plot.title = element_text(
          face = "bold",
          size = 14
        ),
        axis.text.y = element_text(size = 10),
        plot.margin = margin(10, 20, 10, 10)
      )

    ggsave(
      file.path(
        figdir,
        paste0(setname, "_GO_BP.pdf")
      ),
      p,
      width = 9,
      height = 6.5
    )

    ggsave(
      file.path(
        figdir,
        paste0(setname, "_GO_BP.png")
      ),
      p,
      width = 9,
      height = 6.5,
      dpi = 600
    )
  }

  cat(
    "GO significant terms:",
    nrow(go_df),
    "\n"
  )

  cat(
    "KEGG significant terms:",
    nrow(kegg_df),
    "\n"
  )

  return(
    list(
      GO = go_df,
      KEGG = kegg_df
    )
  )
}

# ------------------------------------------------------------
# Run all three levels
# ------------------------------------------------------------

res52 <- run_enrichment(
  map52,
  "Developmental_52"
)

res11 <- run_enrichment(
  map11,
  "Cancer_reactivated_11"
)

res8 <- run_enrichment(
  map8,
  "Full_progression_8"
)

# ------------------------------------------------------------
# Print top GO results
# ------------------------------------------------------------

print_top <- function(x, name) {

  cat("\n====================================\n")
  cat(name, "\n")
  cat("====================================\n")

  if (nrow(x) == 0) {
    cat("No significant GO BP terms.\n")
    return()
  }

  print(
    x %>%
      arrange(p.adjust) %>%
      select(
        ID,
        Description,
        GeneRatio,
        BgRatio,
        p.adjust,
        geneID
      ) %>%
      head(15),
    row.names = FALSE
  )
}

print_top(
  res52$GO,
  "TOP GO-BP: 52 DEVELOPMENTAL GENES"
)

print_top(
  res11$GO,
  "TOP GO-BP: 11 CANCER-REACTIVATED GENES"
)

print_top(
  res8$GO,
  "TOP GO-BP: 8 FULL-PROGRESSION GENES"
)

cat("\n=== Pathway enrichment complete ===\n")
cat("Results:", outdir, "\n")
cat("Figures:", figdir, "\n")



# ============================================================
# Publication-quality KEGG plot for 8 full-progression genes
# ============================================================

kegg_file <- file.path(
  outdir,
  "Full_progression_8_KEGG.csv"
)

kegg_plot_df <- read.csv(
  kegg_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

kegg_plot_df <- kegg_plot_df %>%
  filter(
    !is.na(p.adjust),
    p.adjust < 0.05
  ) %>%
  arrange(p.adjust)

# Convert GeneRatio such as 4/5 into numeric value
ratio_to_numeric <- function(x) {
  sapply(
    strsplit(as.character(x), "/"),
    function(z) as.numeric(z[1]) / as.numeric(z[2])
  )
}

kegg_plot_df$GeneRatioNumeric <- ratio_to_numeric(
  kegg_plot_df$GeneRatio
)

# Arrange pathways for plotting
kegg_plot_df$Description <- factor(
  kegg_plot_df$Description,
  levels = rev(kegg_plot_df$Description)
)

p_kegg <- ggplot(
  kegg_plot_df,
  aes(
    x = GeneRatioNumeric,
    y = Description,
    size = Count,
    color = -log10(p.adjust)
  )
) +
  geom_point(alpha = 0.9) +
  scale_size_continuous(
    name = "Gene count",
    range = c(4, 10)
  ) +
  scale_color_gradient(
    name = "-log10(FDR)",
    low = "#2C7BB6",
    high = "#D7191C"
  ) +
  labs(
    title = "KEGG Pathway Enrichment of Full-Progression Matrisome Genes",
    x = "Gene ratio",
    y = NULL
  ) +
  theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 15,
      hjust = 0.5
    ),
    axis.title.x = element_text(
      face = "bold"
    ),
    axis.text.y = element_text(
      size = 11
    ),
    legend.title = element_text(
      face = "bold"
    )
  )

ggsave(
  file.path(
    figdir,
    "Full_progression_8_KEGG_publication.png"
  ),
  p_kegg,
  width = 11,
  height = 6.5,
  dpi = 600
)

ggsave(
  file.path(
    figdir,
    "Full_progression_8_KEGG_publication.pdf"
  ),
  p_kegg,
  width = 11,
  height = 6.5
)

cat("\nNew KEGG publication figure created successfully.\n")
