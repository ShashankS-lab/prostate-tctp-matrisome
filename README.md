# Developmental Prostate Matrisome and TPT1 Analysis

## Overview

This repository contains the computational workflow for investigating
developmental matrisome expression, prostate cancer-associated
extracellular matrix remodelling, metastatic progression, and the
relationship between TPT1 expression and the developmental matrisome
reactivation score (DMRS).

## Research objectives

1. Identify fetal-enriched and adult-suppressed prostate genes.
2. Define a high-confidence developmental matrisome candidate set.
3. Assess candidate gene expression in primary prostate cancer.
4. Investigate expression patterns in metastatic prostate cancer.
5. Construct and evaluate the Developmental Matrisome Reactivation
   Score (DMRS).
6. Examine associations with clinicopathological characteristics,
   stromal abundance, and TPT1 expression.
7. Perform sensitivity analyses and external assessment.

## Repository structure

- `scripts/` — primary analysis workflow.
- `revision_2026_12_26/scripts/` — sensitivity, validation and audit scripts.
- `data/` — local datasets; excluded from Git.
- `metadata/` — dataset and sample metadata.
- `results/` — analysis outputs and statistical tables.
- `figures/` — publication and exploratory figures.
- `reference/` — literature and supporting reference material.
- `docs/` — project documentation.
- `environment/` — computational environment specification.

## Datasets

The project uses public prostate transcriptomic datasets, including:

- GSE25018
- GSE86904
- GSE90772
- TCGA-PRAD
- GSE21034
- GSE54460

Raw datasets are not included in this repository. Obtain them from
their original repositories and place them in the corresponding
local project directories.

## Reproducibility

Run scripts from the project root unless a script explicitly documents
another requirement.

Project data paths are intended to be relative to the repository root.
Required R and Python packages should be documented in the environment
specification.

## Data availability

Raw input data are retained separately because of their size and
source-specific distribution terms. Processed results, figures and
analysis scripts are included where appropriate.

## Scientific scope

This is an exploratory integrative bioinformatics study. The DMRS
and associated findings should not be interpreted as clinically
validated prognostic biomarkers.

## License

To be specified after confirming the licensing status of the included
code and third-party materials.
