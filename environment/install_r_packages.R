#!/usr/bin/env Rscript

# Install the R packages used by the scripts in this repository.
# Usage:
#   conda activate 16s
#   Rscript environment/install_r_packages.R

options(repos = c(CRAN = "https://cloud.r-project.org"))

cran_packages <- c(
  "argparse", "dplyr", "forcats", "ggplot2", "ggpubr", "ggvenn",
  "patchwork", "purrr", "reshape2", "rlang", "stringr", "tidyr",
  "tidyverse", "vegan"
)

installed <- rownames(installed.packages())
to_install <- setdiff(cran_packages, installed)
if (length(to_install) > 0) {
  install.packages(to_install, dependencies = TRUE)
}

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}
if (!requireNamespace("phyloseq", quietly = TRUE)) {
  BiocManager::install("phyloseq", update = FALSE, ask = FALSE)
}

cat("\nR package installation finished.\n")
