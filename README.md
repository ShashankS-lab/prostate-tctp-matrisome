# Correlating TCTP expression with matrisome gene dynamics across prostate organogenesis, adult homeostasis, and malignant progression: a bioinformatic approach

**Computational research repository | Developmental transcriptomics | Cancer-associated matrisome | Metastatic progression**

---

## 1. Project Description

The extracellular matrix (ECM) is a dynamic component of the prostate microenvironment that contributes to tissue development, structural organisation, cellular signalling and tumour progression. Alterations in ECM composition and organisation are increasingly recognised as important features of prostate cancer biology.

This project investigates the relationship between developmental prostate matrisome expression and cancer-associated extracellular matrix remodelling. Using an integrative transcriptomic approach, the study examines whether genes associated with developmental prostate expression exhibit altered expression patterns in prostate cancer and metastatic disease.

A particular focus is placed on **TPT1 (Tumour Protein, Translationally-Controlled 1)** and its relationship with developmental matrisome-associated expression patterns. The study also develops and explores a computational measure termed the **Developmental Matrisome Reactivation Score (DMRS)** to investigate the extent to which developmental matrisome-associated expression patterns are represented in prostate cancer.

The repository contains the computational workflows, supporting metadata, analysis outputs, figures and reproducibility resources associated with this investigation.

## 2. Research Objectives

The principal objectives are to:

1. Characterise developmental expression differences between fetal and adult prostate tissue.
2. Identify fetal-enriched and adult-suppressed genes associated with prostate development.
3. Define a high-confidence developmental matrisome candidate gene set.
4. Investigate the expression of developmental matrisome candidates in primary prostate cancer.
5. Examine the expression patterns of selected candidates in metastatic prostate cancer.
6. Develop and evaluate the Developmental Matrisome Reactivation Score (DMRS).
7. Investigate associations between DMRS, TPT1 expression, clinicopathological characteristics and stromal abundance.
8. Conduct sensitivity analyses and external assessment to examine the robustness of the computational findings.

## 3. Study Design and Analytical Framework

The study follows an integrative transcriptomic analysis framework comprising developmental characterisation, cancer-associated expression assessment and exploratory score evaluation.

### 3.1 Developmental expression characterisation

Fetal and adult prostate transcriptomic profiles are examined to identify genes showing developmental expression differences. Particular attention is given to genes exhibiting fetal-enriched and adult-suppressed expression patterns.

### 3.2 Developmental matrisome candidate identification

Developmentally associated genes are evaluated in the context of extracellular matrix biology to derive a candidate developmental matrisome gene set. This step aims to prioritise genes potentially associated with developmental ECM organisation and remodelling.

### 3.3 Primary prostate cancer assessment

The selected developmental matrisome candidates are investigated in primary prostate cancer transcriptomic data to examine whether developmental expression patterns are represented in the tumour context.

### 3.4 Metastatic progression assessment

Metastatic prostate cancer datasets are examined to investigate the expression patterns of selected developmental matrisome candidates across disease contexts.

### 3.5 DMRS development and evaluation

The Developmental Matrisome Reactivation Score (DMRS) is constructed as an exploratory expression-based measure representing developmental matrisome-associated expression patterns.

Its relationship with TPT1 expression, clinicopathological characteristics and stromal abundance is investigated using the available transcriptomic and clinical data.

### 3.6 Sensitivity analyses and external assessment

Additional analyses are performed to assess the robustness and consistency of candidate selection, expression patterns and score-related observations across datasets and analytical settings.

## 4. Public Transcriptomic Datasets

The project uses publicly available prostate transcriptomic datasets obtained from established repositories.

| Dataset | Repository / source | Study context |
|---|---|---|
| GSE25018 | NCBI GEO | Prostate stromal transcriptomic data |
| GSE86904 | NCBI GEO | Prostate developmental expression data |
| GSE90772 | NCBI GEO | Prostate transcriptomic data |
| TCGA-PRAD | NCI Genomic Data Commons | Primary prostate adenocarcinoma |
| GSE21034 | NCBI GEO | Prostate cancer progression and metastatic disease |
| GSE54460 | NCBI GEO | External prostate cancer expression dataset |

Dataset-specific sample information, preprocessing details and analytical roles should be interpreted using the corresponding project metadata and analysis scripts.

**Data access:** GEO datasets are available through the [NCBI Gene Expression Omnibus](https://www.ncbi.nlm.nih.gov/geo/). TCGA-PRAD data are available through the [NCI Genomic Data Commons](https://portal.gdc.cancer.gov/).

Raw input datasets are not redistributed in this repository. Users should obtain the original data from their respective repositories and follow the associated access conditions and terms of use.

## 5. Repository Organisation

The repository is organised to separate analytical workflows, supporting data, outputs and reproducibility resources.

```text
prostate-tctp-matrisome/
│
├── scripts/
│   └── Primary analysis workflows
│
├── revision_2026_12_26/
│   ├── scripts/
│   │   └── Sensitivity, validation and audit workflows
│   └── external_validation/
│
├── metadata/
│   └── Dataset and sample metadata
│
├── results/
│   └── Statistical tables and analytical outputs
│
├── figures/
│   └── Exploratory and publication-oriented figures
│
├── reference/
│   └── Supporting literature and reference material
│
├── docs/
│   └── Project documentation
│
├── environment/
│   └── Computational environment specifications
│
├── .gitignore
├── LICENSE
└── README.md
```

The `data/` directory is maintained locally and excluded from version control because of the size and distribution conditions of the original datasets.

## 6. Computational Environment

The analytical workflows were developed using a reproducible computational environment containing R and Python packages required for transcriptomic processing, statistical analysis and visualisation.

Environment specifications are provided in the `environment/` directory.

Available environment files include:

- `environment.yml` — Conda environment specification.
- `environment.lock.yml` — detailed Conda environment export.
- `conda-explicit-linux.txt` — explicit Linux package specification.
- `r-packages.R` — R package installation instructions.
- `README.md` — environment setup documentation.

The explicit Linux environment specification is intended for compatible Linux systems. Package availability and compatibility may vary across operating systems.

## 7. Reproducibility and Workflow Execution

To obtain the repository:

```bash
git clone https://github.com/ShashankS-lab/prostate-tctp-matrisome.git
cd prostate-tctp-matrisome
```

Set up the computational environment using the specifications in `environment/`.

Obtain the required raw datasets from their original repositories and arrange them according to the paths expected by the relevant analysis scripts.

Execute the analysis scripts from the repository root unless otherwise specified within individual scripts.

For reproducibility, users should retain the original dataset identifiers, sample metadata, preprocessing decisions and software environment specifications associated with each analysis.

**Important:** The repository provides the computational workflows and supporting resources. Reproduction of the complete analysis requires access to the corresponding input datasets and compliance with their original data-access conditions.

## 8. Data Availability

The primary transcriptomic datasets analysed in this study are publicly available through NCBI GEO and the NCI Genomic Data Commons.

Raw datasets are not included in this repository. Processed analytical outputs, statistical results, figures and supporting scripts are maintained in the repository where appropriate.

Dataset-specific accession numbers and original repository links are provided in Section 4.

## 9. Scientific Scope and Limitations

This repository documents an exploratory integrative bioinformatics investigation of developmental prostate matrisome expression and prostate cancer-associated ECM remodelling.

The availability and characteristics of human fetal prostate transcriptomic data impose limitations on developmental comparisons, particularly where biological replication is limited or pooled profiles are used.

Consequently, developmental expression observations should be interpreted in the context of the underlying dataset design and available replication.

The DMRS is an exploratory computational expression measure. It should not be interpreted as a clinically validated prognostic, diagnostic or predictive biomarker. Associations involving TPT1 and DMRS do not independently establish causality or clinical utility.

All findings should be interpreted within the limitations of the underlying datasets and analytical framework.

## 10. Citation

If this repository or its analytical workflows are used in academic work, please cite the associated research publication once available.

**Manuscript citation:** To be added following publication.

Repository citation and version-specific archival information should be added when a permanent release is created.

## 11. License

This repository includes an MIT License. See the [`LICENSE`](LICENSE) file for the applicable terms.

The MIT License applies to the repository code covered by that license. Original datasets, third-party software, databases and other externally sourced materials remain subject to their respective licensing and access conditions.

## 12. Contact

For questions regarding the computational workflows, repository organisation or research methodology, please contact the corresponding project author.

**Project:** Developmental Prostate Matrisome and TPT1 Analysis  
**GitHub:** [ShashankS-lab/prostate-tctp-matrisome](https://github.com/ShashankS-lab/prostate-tctp-matrisome)

---

*This repository accompanies an ongoing research investigation and may be updated as the analytical workflow, manuscript and associated supplementary materials evolve.*
