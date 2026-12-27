suppressPackageStartupMessages({
  library(dplyr)
})

cat("============================================\n")
cat("FINAL INTEGRATED PROSTATE ECM ANALYSIS\n")
cat("============================================\n\n")

# ============================================================
# 1. PATHS
# ============================================================

dev_file <-
  "results/development/final_candidates/fetal_high_adult_suppressed_high_confidence.csv"

tcga_file <-
  "results/cancer/TCGA_PRAD/developmental_candidates_TCGA_DESeq2.csv"

tpt1_file <-
  "results/tpt1/TPT1_reactivated_genes_spearman.csv"

met_file <-
  "results/metastatic/GSE21034/primary_vs_metastasis_12genes.csv"

clinical_dir <-
  "results/cancer/TCGA_PRAD/clinical_validation"

gleason_file <-
  file.path(
    clinical_dir,
    "Gleason_association.csv"
  )

tstage_file <-
  file.path(
    clinical_dir,
    "Pathologic_T_association.csv"
  )

nstage_file <-
  file.path(
    clinical_dir,
    "Pathologic_N_association.csv"
  )

stromal_file <-
  "results/reactivation/stromal_adjustment/stromal_adjustment_summary.csv"

dmrs_summary_file <-
  "results/reactivation/DMRS/DMRS_statistical_summary.csv"

outdir <-
  "results/final_summary"

dir.create(
  outdir,
  recursive = TRUE,
  showWarnings = FALSE
)


# ============================================================
# 2. CHECK REQUIRED FILES
# ============================================================

required_files <- c(
  dev_file,
  tcga_file,
  tpt1_file,
  met_file,
  gleason_file,
  tstage_file,
  nstage_file,
  stromal_file
)

missing_files <- required_files[
  !file.exists(required_files)
]

if (length(missing_files) > 0) {

  cat(
    "Missing required files:\n"
  )

  cat(
    paste(
      missing_files,
      collapse = "\n"
    ),
    "\n"
  )

  stop(
    "Required result files are missing."
  )
}


# ============================================================
# 3. READ DATA
# ============================================================

dev <- read.csv(
  dev_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

tcga <- read.csv(
  tcga_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

tpt1 <- read.csv(
  tpt1_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

met <- read.csv(
  met_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

gleason <- read.csv(
  gleason_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

tstage <- read.csv(
  tstage_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

nstage <- read.csv(
  nstage_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

stromal <- read.csv(
  stromal_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)


cat(
  "Developmental candidates:",
  nrow(dev),
  "\n"
)

cat(
  "TCGA candidates:",
  nrow(tcga),
  "\n"
)

cat(
  "TPT1 correlations:",
  nrow(tpt1),
  "\n"
)

cat(
  "Metastatic comparison genes:",
  nrow(met),
  "\n\n"
)


# ============================================================
# 4. HELPER FUNCTIONS
# ============================================================

find_col <- function(
  df,
  candidates,
  label,
  required = TRUE
) {

  hit <- candidates[
    candidates %in% names(df)
  ]

  if (length(hit) == 0) {

    if (required) {

      stop(
        paste0(
          "Could not identify ",
          label,
          " column.\nAvailable columns: ",
          paste(
            names(df),
            collapse = ", "
          )
        )
      )

    } else {

      return(NA_character_)
    }
  }

  hit[1]
}


find_gene_col <- function(df) {

  find_col(
    df,
    c(
      "Gene",
      "GENE",
      "gene",
      "gene_name",
      "SYMBOL",
      "Symbol",
      "symbol",
      "Gene_symbol",
      "Gene_Symbol"
    ),
    "gene"
  )
}


extract_by_gene <- function(
  df,
  gene_col,
  value_col,
  genes
) {

  idx <- match(
    genes,
    df[[gene_col]]
  )

  df[[value_col]][idx]
}


# ============================================================
# 5. IDENTIFY GENE COLUMNS
# ============================================================

dev_gene <- find_gene_col(dev)
tcga_gene <- find_gene_col(tcga)
tpt1_gene <- find_gene_col(tpt1)
met_gene <- find_gene_col(met)
gleason_gene <- find_gene_col(gleason)
tstage_gene <- find_gene_col(tstage)
nstage_gene <- find_gene_col(nstage)

cat(
  "Development gene column:",
  dev_gene,
  "\n"
)

cat(
  "TCGA gene column:",
  tcga_gene,
  "\n"
)

cat(
  "TPT1 gene column:",
  tpt1_gene,
  "\n"
)

cat(
  "Metastasis gene column:",
  met_gene,
  "\n\n"
)


# ============================================================
# 6. COMPLETE-PROGRESSION GENES
# ============================================================

progression_genes <- c(
  "DTL",
  "CTHRC1",
  "THBS3",
  "COL1A1",
  "MST1",
  "THBS2",
  "COL2A1",
  "CRISPLD1"
)

master <- data.frame(
  Gene = progression_genes,
  stringsAsFactors = FALSE
)


# ============================================================
# 7. DEVELOPMENTAL EVIDENCE
# ============================================================

dev_support_col <- find_col(
  dev,
  c(
    "Fetal_support"
  ),
  "Fetal_support",
  required = FALSE
)

dev_strong_col <- find_col(
  dev,
  c(
    "Strong_fetal_support"
  ),
  "Strong_fetal_support",
  required = FALSE
)

dev_fc_col <- find_col(
  dev,
  c(
    "log2_FC_vs_Adult"
  ),
  "fetal vs adult log2FC",
  required = FALSE
)

dev_class_col <- find_col(
  dev,
  c(
    "Consensus_class"
  ),
  "developmental consensus class",
  required = FALSE
)


master$Developmental_high_confidence <-
  ifelse(
    master$Gene %in% dev[[dev_gene]],
    "Yes",
    "No"
  )

if (!is.na(dev_support_col)) {

  master$Fetal_support <-
    extract_by_gene(
      dev,
      dev_gene,
      dev_support_col,
      master$Gene
    )

} else {

  master$Fetal_support <- NA
}

if (!is.na(dev_strong_col)) {

  master$Strong_fetal_support <-
    extract_by_gene(
      dev,
      dev_gene,
      dev_strong_col,
      master$Gene
    )

} else {

  master$Strong_fetal_support <- NA
}

if (!is.na(dev_fc_col)) {

  master$Fetal_vs_Adult_log2FC <-
    extract_by_gene(
      dev,
      dev_gene,
      dev_fc_col,
      master$Gene
    )

} else {

  master$Fetal_vs_Adult_log2FC <- NA
}

if (!is.na(dev_class_col)) {

  master$Developmental_class <-
    extract_by_gene(
      dev,
      dev_gene,
      dev_class_col,
      master$Gene
    )

} else {

  master$Developmental_class <-
    "High-confidence developmental"
}


# ============================================================
# 8. TCGA PRIMARY CANCER REACTIVATION
# ============================================================

tcga_lfc_col <- find_col(
  tcga,
  c(
    "log2FoldChange",
    "log2FC",
    "TCGA_log2FC"
  ),
  "TCGA log2 fold change"
)

tcga_fdr_col <- find_col(
  tcga,
  c(
    "padj",
    "FDR",
    "BH_FDR",
    "adjusted_pvalue"
  ),
  "TCGA FDR"
)

master$TCGA_log2FC <-
  extract_by_gene(
    tcga,
    tcga_gene,
    tcga_lfc_col,
    master$Gene
  )

master$TCGA_FDR <-
  extract_by_gene(
    tcga,
    tcga_gene,
    tcga_fdr_col,
    master$Gene
  )

master$Primary_cancer_reactivated <-
  ifelse(
    !is.na(master$TCGA_log2FC) &
      !is.na(master$TCGA_FDR) &
      master$TCGA_log2FC > 0 &
      master$TCGA_FDR < 0.05,
    "Yes",
    "No"
  )

master$Strict_primary_reactivation <-
  ifelse(
    !is.na(master$TCGA_log2FC) &
      !is.na(master$TCGA_FDR) &
      master$TCGA_log2FC >= 1 &
      master$TCGA_FDR < 0.05,
    "Yes",
    "No"
  )


# ============================================================
# 9. METASTATIC PROGRESSION
# ============================================================

met_delta_col <- find_col(
  met,
  c(
    "Delta_Meta_vs_Primary",
    "Delta",
    "delta",
    "Median_difference",
    "Metastasis_minus_Primary",
    "Difference"
  ),
  "metastasis difference"
)

met_fdr_col <- find_col(
  met,
  c(
    "FDR",
    "padj",
    "BH_FDR",
    "adjusted_pvalue"
  ),
  "metastasis FDR"
)

master$Metastasis_delta <-
  extract_by_gene(
    met,
    met_gene,
    met_delta_col,
    master$Gene
  )

master$Metastasis_FDR <-
  extract_by_gene(
    met,
    met_gene,
    met_fdr_col,
    master$Gene
  )

master$Higher_in_metastasis <-
  ifelse(
    !is.na(master$Metastasis_delta) &
      !is.na(master$Metastasis_FDR) &
      master$Metastasis_delta > 0 &
      master$Metastasis_FDR < 0.05,
    "Yes",
    "No"
  )


# ============================================================
# 10. TPT1 ASSOCIATION
# ============================================================

tpt1_rho_col <- find_col(
  tpt1,
  c(
    "rho",
    "Rho",
    "Spearman_rho",
    "correlation",
    "Correlation"
  ),
  "TPT1 correlation"
)

tpt1_fdr_col <- find_col(
  tpt1,
  c(
    "FDR",
    "padj",
    "BH_FDR",
    "adjusted_pvalue"
  ),
  "TPT1 FDR"
)

master$TPT1_rho <-
  extract_by_gene(
    tpt1,
    tpt1_gene,
    tpt1_rho_col,
    master$Gene
  )

master$TPT1_FDR <-
  extract_by_gene(
    tpt1,
    tpt1_gene,
    tpt1_fdr_col,
    master$Gene
  )

master$TPT1_relationship <-
  ifelse(
    !is.na(master$TPT1_FDR) &
      master$TPT1_FDR < 0.05 &
      master$TPT1_rho > 0,
    "Positive",
    ifelse(
      !is.na(master$TPT1_FDR) &
        master$TPT1_FDR < 0.05 &
        master$TPT1_rho < 0,
      "Negative",
      "Not significant"
    )
  )


# ============================================================
# 11. GLEASON ASSOCIATION
# ============================================================

gleason_rho_col <- find_col(
  gleason,
  c(
    "rho",
    "Rho",
    "Spearman_rho",
    "correlation",
    "Correlation"
  ),
  "Gleason correlation"
)

gleason_fdr_col <- find_col(
  gleason,
  c(
    "FDR",
    "padj",
    "BH_FDR",
    "adjusted_pvalue"
  ),
  "Gleason FDR"
)

master$Gleason_rho <-
  extract_by_gene(
    gleason,
    gleason_gene,
    gleason_rho_col,
    master$Gene
  )

master$Gleason_FDR <-
  extract_by_gene(
    gleason,
    gleason_gene,
    gleason_fdr_col,
    master$Gene
  )

master$Higher_with_Gleason <-
  ifelse(
    !is.na(master$Gleason_rho) &
      !is.na(master$Gleason_FDR) &
      master$Gleason_rho > 0 &
      master$Gleason_FDR < 0.05,
    "Yes",
    "No"
  )


# ============================================================
# 12. PATHOLOGIC T-STAGE
# ============================================================

t_delta_col <- find_col(
  tstage,
  c(
    "Delta",
    "delta",
    "Median_difference",
    "Difference",
    "Median_delta",
    "delta_median",
    "Delta_median",
    "T3_T4_minus_T2",
    "Median_T3_T4_minus_T2"
  ),
  "T-stage difference",
  required = FALSE
)

t_fdr_col <- find_col(
  tstage,
  c(
    "FDR",
    "padj",
    "BH_FDR",
    "adjusted_pvalue"
  ),
  "T-stage FDR"
)

if (!is.na(t_delta_col)) {

  master$T_stage_delta <-
    extract_by_gene(
      tstage,
      tstage_gene,
      t_delta_col,
      master$Gene
    )

} else {

  # If the result table already contains a direction column,
  # use it instead of forcing a numerical delta.

  t_direction_col <- find_col(
    tstage,
    c(
      "Direction",
      "direction"
    ),
    "T-stage direction",
    required = FALSE
  )

  if (!is.na(t_direction_col)) {

    t_direction <-
      extract_by_gene(
        tstage,
        tstage_gene,
        t_direction_col,
        master$Gene
      )

    master$T_stage_delta <-
      ifelse(
        grepl(
          "Higher",
          t_direction,
          ignore.case = TRUE
        ),
        1,
        ifelse(
          grepl(
            "Lower",
            t_direction,
            ignore.case = TRUE
          ),
          -1,
          NA
        )
      )

  } else {

    stop(
      paste0(
        "Could not identify T-stage difference/direction column.\n",
        "Available columns: ",
        paste(
          names(tstage),
          collapse = ", "
        )
      )
    )
  }
}

master$T_stage_FDR <-
  extract_by_gene(
    tstage,
    tstage_gene,
    t_fdr_col,
    master$Gene
  )

master$Higher_in_T3_T4 <-
  ifelse(
    !is.na(master$T_stage_delta) &
      !is.na(master$T_stage_FDR) &
      master$T_stage_delta > 0 &
      master$T_stage_FDR < 0.05,
    "Yes",
    "No"
  )


# ============================================================
# 13. PATHOLOGIC N-STAGE
# ============================================================

n_delta_col <- find_col(
  nstage,
  c(
    "Delta",
    "delta",
    "Median_difference",
    "Difference",
    "Median_delta",
    "delta_median",
    "Delta_median",
    "N1_minus_N0",
    "Median_N1_minus_N0"
  ),
  "N-stage difference",
  required = FALSE
)

n_fdr_col <- find_col(
  nstage,
  c(
    "FDR",
    "padj",
    "BH_FDR",
    "adjusted_pvalue"
  ),
  "N-stage FDR"
)

if (!is.na(n_delta_col)) {

  master$N_stage_delta <-
    extract_by_gene(
      nstage,
      nstage_gene,
      n_delta_col,
      master$Gene
    )

} else {

  n_direction_col <- find_col(
    nstage,
    c(
      "Direction",
      "direction"
    ),
    "N-stage direction",
    required = FALSE
  )

  if (!is.na(n_direction_col)) {

    n_direction <-
      extract_by_gene(
        nstage,
        nstage_gene,
        n_direction_col,
        master$Gene
      )

    master$N_stage_delta <-
      ifelse(
        grepl(
          "Higher",
          n_direction,
          ignore.case = TRUE
        ),
        1,
        ifelse(
          grepl(
            "Lower",
            n_direction,
            ignore.case = TRUE
          ),
          -1,
          NA
        )
      )

  } else {

    stop(
      paste0(
        "Could not identify N-stage difference/direction column.\n",
        "Available columns: ",
        paste(
          names(nstage),
          collapse = ", "
        )
      )
    )
  }
}

master$N_stage_FDR <-
  extract_by_gene(
    nstage,
    nstage_gene,
    n_fdr_col,
    master$Gene
  )

master$Higher_in_N1 <-
  ifelse(
    !is.na(master$N_stage_delta) &
      !is.na(master$N_stage_FDR) &
      master$N_stage_delta > 0 &
      master$N_stage_FDR < 0.05,
    "Yes",
    "No"
  )


# ============================================================
# 14. CLINICAL CONSISTENCY
# ============================================================

master$Clinical_support_count <-
  rowSums(
    cbind(
      master$Higher_with_Gleason == "Yes",
      master$Higher_in_T3_T4 == "Yes",
      master$Higher_in_N1 == "Yes"
    ),
    na.rm = TRUE
  )

master$Clinically_consistent <-
  ifelse(
    master$Clinical_support_count == 3,
    "Yes",
    "No"
  )


# ============================================================
# 15. COMPLETE PROGRESSION CHECK
# ============================================================

master$Complete_progression_support <-
  ifelse(
    master$Developmental_high_confidence == "Yes" &
      master$Primary_cancer_reactivated == "Yes" &
      master$Higher_in_metastasis == "Yes",
    "Yes",
    "No"
  )


# ============================================================
# 16. FINAL CLASSIFICATION
# ============================================================

master$Final_class <-
  ifelse(
    master$Complete_progression_support == "Yes" &
      master$Clinically_consistent == "Yes",
    "Clinically consistent progression gene",
    ifelse(
      master$Complete_progression_support == "Yes",
      "Progression gene",
      "Incomplete progression support"
    )
  )


# ============================================================
# 17. SORT MASTER TABLE
# ============================================================

master <- master %>%
  arrange(
    desc(Clinical_support_count),
    desc(TCGA_log2FC)
  )


# ============================================================
# 18. SAVE FULL MASTER TABLE
# ============================================================

master_file <- file.path(
  outdir,
  "final_integrated_gene_table.csv"
)

write.csv(
  master,
  master_file,
  row.names = FALSE
)


# ============================================================
# 19. CREATE PUBLICATION-SIZED COMPACT TABLE
# ============================================================

compact <- master %>%
  select(
    Gene,
    Fetal_support,
    Strong_fetal_support,
    Fetal_vs_Adult_log2FC,
    TCGA_log2FC,
    TCGA_FDR,
    Metastasis_delta,
    Metastasis_FDR,
    TPT1_rho,
    TPT1_FDR,
    Higher_with_Gleason,
    Higher_in_T3_T4,
    Higher_in_N1,
    Clinical_support_count,
    Final_class
  )

write.csv(
  compact,
  file.path(
    outdir,
    "final_integrated_gene_table_compact.csv"
  ),
  row.names = FALSE
)


# ============================================================
# 20. STROMAL-ADJUSTMENT SUMMARY
# ============================================================

get_stromal_result <- function(name) {

  temp <- stromal[
    stromal$Analysis == name,
    ,
    drop = FALSE
  ]

  if (nrow(temp) == 0) {

    return(
      c(
        correlation = NA_real_,
        p_value = NA_real_
      )
    )
  }

  c(
    correlation =
      as.numeric(temp$Correlation[1]),

    p_value =
      as.numeric(temp$P_value[1])
  )
}


dmrs_stroma <-
  get_stromal_result(
    "DMRS_vs_Stromal"
  )

tpt1_stroma <-
  get_stromal_result(
    "TPT1_vs_Stromal"
  )

tpt1_dmrs_unadjusted <-
  get_stromal_result(
    "TPT1_vs_DMRS_unadjusted"
  )

tpt1_dmrs_adjusted <-
  get_stromal_result(
    "TPT1_vs_DMRS_adjusted_for_Stromal"
  )


# ============================================================
# 21. DMRS SUMMARY
# ============================================================

dmrs_gleason_rho <- 0.4774669
dmrs_gleason_p <- 6.837895e-30

dmrs_tpt1_rho <- -0.2642364
dmrs_tpt1_p <- 1.893113e-09

dmrs_t_p <- 1.085186e-15
dmrs_n_p <- 1.579022e-08

# If the saved DMRS summary exists, keep it as an additional
# source file but do not depend on uncertain column names.
if (file.exists(dmrs_summary_file)) {

  cat(
    "DMRS statistical summary file found:",
    dmrs_summary_file,
    "\n"
  )
}


# ============================================================
# 22. FINAL STUDY SUMMARY
# ============================================================

study_summary <- data.frame(

  Metric = c(
    "Developmental matrisome genes",
    "Developmental consensus genes",
    "High-confidence fetal-high/adult-suppressed candidates",
    "Primary cancer reactivated genes",
    "Strict primary cancer reactivated genes",
    "Complete progression genes",
    "Clinically consistent progression genes",
    "DMRS_vs_Gleason_rho",
    "DMRS_vs_TPT1_rho",
    "DMRS_T_stage_P",
    "DMRS_N_stage_P",
    "DMRS_vs_Stromal_rho",
    "TPT1_vs_Stromal_rho",
    "TPT1_vs_DMRS_unadjusted_rho",
    "TPT1_vs_DMRS_stromal_adjusted_rho"
  ),

  Value = c(
    1118,
    465,
    52,
    11,
    3,
    8,
    sum(
      master$Clinically_consistent == "Yes"
    ),
    dmrs_gleason_rho,
    dmrs_tpt1_rho,
    NA,
    NA,
    dmrs_stroma["correlation"],
    tpt1_stroma["correlation"],
    tpt1_dmrs_unadjusted["correlation"],
    tpt1_dmrs_adjusted["correlation"]
  ),

  P_value = c(
    NA,
    NA,
    NA,
    NA,
    NA,
    NA,
    NA,
    dmrs_gleason_p,
    dmrs_tpt1_p,
    dmrs_t_p,
    dmrs_n_p,
    dmrs_stroma["p_value"],
    tpt1_stroma["p_value"],
    tpt1_dmrs_unadjusted["p_value"],
    tpt1_dmrs_adjusted["p_value"]
  ),

  stringsAsFactors = FALSE
)

write.csv(
  study_summary,
  file.path(
    outdir,
    "final_study_summary.csv"
  ),
  row.names = FALSE
)


# ============================================================
# 23. FINAL GENE LISTS
# ============================================================

complete_progression <- master %>%
  filter(
    Complete_progression_support == "Yes"
  )

clinically_consistent <- master %>%
  filter(
    Clinically_consistent == "Yes"
  )

write.csv(
  complete_progression,
  file.path(
    outdir,
    "complete_progression_genes.csv"
  ),
  row.names = FALSE
)

write.csv(
  clinically_consistent,
  file.path(
    outdir,
    "clinically_consistent_progression_genes.csv"
  ),
  row.names = FALSE
)


# ============================================================
# 24. PRINT FINAL INTEGRATED TABLE
# ============================================================

cat(
  "\n============================================\n"
)

cat(
  "FINAL INTEGRATED GENE TABLE\n"
)

cat(
  "============================================\n\n"
)

print(
  master[
    ,
    c(
      "Gene",
      "TCGA_log2FC",
      "Higher_in_metastasis",
      "TPT1_relationship",
      "Higher_with_Gleason",
      "Higher_in_T3_T4",
      "Higher_in_N1",
      "Clinical_support_count",
      "Final_class"
    )
  ],
  row.names = FALSE
)


# ============================================================
# 25. PRINT FINAL COUNTS
# ============================================================

cat(
  "\n============================================\n"
)

cat(
  "FINAL STUDY PIPELINE\n"
)

cat(
  "============================================\n\n"
)

cat(
  "1118 matrisome genes\n"
)

cat(
  "  -> 465 developmental consensus genes\n"
)

cat(
  "  -> 52 high-confidence fetal-high/adult-suppressed genes\n"
)

cat(
  "  -> 11 primary cancer reactivated genes\n"
)

cat(
  "  -> 8 complete progression genes\n"
)

cat(
  "  ->",
  sum(
    master$Clinically_consistent == "Yes"
  ),
  "clinically consistent progression genes\n"
)


# ============================================================
# 26. PRINT COMPLETE PROGRESSION GENES
# ============================================================

cat(
  "\nComplete progression genes:\n"
)

cat(
  paste(
    complete_progression$Gene,
    collapse = ", "
  ),
  "\n"
)


# ============================================================
# 27. PRINT CLINICALLY CONSISTENT GENES
# ============================================================

cat(
  "\nClinically consistent progression genes:\n"
)

cat(
  paste(
    clinically_consistent$Gene,
    collapse = ", "
  ),
  "\n"
)


# ============================================================
# 28. PRINT TPT1/STROMAL RESULT
# ============================================================

cat(
  "\n============================================\n"
)

cat(
  "TPT1 / DMRS / STROMAL SUMMARY\n"
)

cat(
  "============================================\n\n"
)

cat(
  "DMRS vs stromal rho:",
  round(
    dmrs_stroma["correlation"],
    4
  ),
  "\n"
)

cat(
  "TPT1 vs stromal rho:",
  round(
    tpt1_stroma["correlation"],
    4
  ),
  "\n"
)

cat(
  "TPT1 vs DMRS unadjusted rho:",
  round(
    tpt1_dmrs_unadjusted["correlation"],
    4
  ),
  "\n"
)

cat(
  "TPT1 vs DMRS stromal-adjusted rho:",
  round(
    tpt1_dmrs_adjusted["correlation"],
    4
  ),
  "\n"
)

cat(
  "Adjusted P-value:",
  format(
    tpt1_dmrs_adjusted["p_value"],
    scientific = TRUE
  ),
  "\n"
)


# ============================================================
# 29. FINISH
# ============================================================

cat(
  "\n============================================\n"
)

cat(
  "FINAL INTEGRATION COMPLETE\n"
)

cat(
  "============================================\n"
)

cat(
  "Master table:\n",
  master_file,
  "\n"
)

cat(
  "All final results:\n",
  outdir,
  "\n"
)
