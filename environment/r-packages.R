# Additional R packages required by the prostate ECM–TPT1 project.
# Install after creating the Conda environment.

if (!requireNamespace("remotes", quietly = TRUE)) {
  install.packages("remotes")
}

# Exact GitHub commit used for MatrisomeAnalyzeR
remotes::install_github(
  "Matrisome/MatrisomeAnalyzeR",
  ref = "d8aec6dca3b3a1f0fee2f8c9455999822b92dea8"
)

# CRAN package
install.packages("tidyestimate")
