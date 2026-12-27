# Computational Environment

This environment was exported from the Conda environment used for the
original prostate ECM–TPT1 analysis.

## Environment files

- environment.yml: portable Conda specification.
- environment.lock.yml: complete package-version record.
- conda-explicit-linux.txt: Linux-specific package specification.
- r-packages.R: additional R package installation instructions.

## Recreating the environment

Run from the project root:

    conda env create -f environment/environment.yml
    conda activate prostate_ecm
    Rscript environment/r-packages.R

MatrisomeAnalyzeR is pinned to the original GitHub commit.
tidyestimate is installed from CRAN.

The original complete environment is documented in
environment.lock.yml.
