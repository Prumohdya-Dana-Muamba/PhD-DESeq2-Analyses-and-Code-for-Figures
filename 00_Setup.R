#============================================================
#00_Setup.R
#shared setup for the PhD RNA-seq and validation analysis scripts
#============================================================

#open the repository as an RStudio Project before running scripts.
if (!requireNamespace("here", quietly = TRUE)) {
  stop("Package 'here' is required. Install it with install.packages('here').")
}

project_root <- here::here()
config_file <- file.path(project_root, "config.R")

if (!file.exists(config_file)) {
  stop(
    "Local config.R was not found. Copy config.example.R to config.R, then edit the paths.\n",
    "config.R is excluded from Git so your local paths are not published."
  )
}

#load local file and directory paths.
source(config_file, local = .GlobalEnv)

required_path_objects <- c(
  "data_root", "mol_salmon_dir", "study_salmon_mono_dir",
  "study_salmon_mdm_dir", "fastqc_mono_dir", "fastqc_mdm_dir", "annotation_gtf", "analysis_intermediate_dir",
  "qpcr_file", "western_blot_file", "output_dir"
)
missing_path_objects <- required_path_objects[
  !vapply(required_path_objects, exists, logical(1), envir = .GlobalEnv, inherits = FALSE)
]
if (length(missing_path_objects) > 0) {
  stop("The following objects are missing from config.R: ",
       paste(missing_path_objects, collapse = ", "))
}

#create output locations if needed. Data directories are not populated automatically.
dir.create(analysis_intermediate_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

#packages used in the supplied analysis script.
#install CRAN packages with install.packages() and Bioconductor packages with
#BiocManager::install(). This setup deliberately does not install packages automatically.
required_packages <- c(
  "GenomicFeatures", "rlang", "tximport", "apeglm", "ashr", "DESeq2",
  "ggplot2", "clusterProfiler", "msigdbr", "AnnotationDbi", "org.Hs.eg.db",
  "circlize", "dplyr", "readr", "tidyverse", "goseq", "enrichplot",
  "scales", "stringr", "ggrepel", "ComplexUpset", "ggtext", "RColorBrewer",
  "viper", "decoupleR", "dorothea", "tibble", "pheatmap", "limma",
  "reshape2", "ggfortify", "tidyr", "patchwork", "grid", "txdbmaker",
  "rtracklayer", "here"
)

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages) > 0) {
  stop(
    "Install the following packages before running the analysis: ",
    paste(missing_packages, collapse = ", "),
    "\nSee README.md for installation guidance."
  )
}

#attach packages to reproduce the original script's library() setup.
invisible(lapply(required_packages, function(pkg) {
  suppressPackageStartupMessages(
    library(pkg, character.only = TRUE)
  )
}))

message("Project setup loaded. Project root: ", project_root)
