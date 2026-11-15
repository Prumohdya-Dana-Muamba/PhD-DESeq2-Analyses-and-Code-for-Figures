#============================================================
#config.example.R
#copy this file to config.R and edit it for your computer.
#keep config.R local: it is excluded from Git by .gitignore.
#============================================================

#all data folders below are local working folders. They are not committed to Git.
data_root <- here::here("data")

#public Mol et al. (2024) re-analysis inputs (ENA project PRJEB76891).
#place the downloaded Salmon output folders under this directory.
mol_salmon_dir <- file.path(data_root, "public", "mol_et_al_2024", "salmon")

#IFN-α-stimulated dataset: PRIVATE LOCAL INPUTS.
#These files have NOT been made public and have NOT been uploaded to GitHub.
study_salmon_mono_dir <- file.path(data_root, "private", "salmon", "Monocytes")
study_salmon_mdm_dir  <- file.path(data_root, "private", "salmon", "MDMs")

#FastQC TSV exports for all 24 paired-end study samples.
fastqc_mono_dir <- file.path(data_root, "private", "fastqc", "Monocytes")
fastqc_mdm_dir <- file.path(data_root, "private", "fastqc", "MDMs")

#GENCODE v43 annotation file used by the supplied script.
annotation_gtf <- file.path(
  data_root, "reference",
  "gencode.v43.primary_assembly.annotation.gtf.gz"
)

#previously exported/derived analysis tables used by downstream scripts.
analysis_intermediate_dir <- file.path(
  data_root, "private", "analysis_intermediates"
)

#private validation inputs used by the supplied plotting scripts.
qpcr_file <- file.path(
  data_root, "private", "validation",
  "Full RNA-Seq Validation.csv"
)
western_blot_file <- file.path(
  data_root, "private", "validation",
  "Western Blot Data.csv"
)

#local outputs (optional figures export).
output_dir <- here::here("results")

#create the local folder structure for the user to populate.
local_directories <- c(
  mol_salmon_dir,
  study_salmon_mono_dir,
  study_salmon_mdm_dir,
  fastqc_mono_dir,
  fastqc_mdm_dir,
  file.path(data_root, "reference"),
  analysis_intermediate_dir,
  dirname(qpcr_file),
  output_dir
)
invisible(lapply(local_directories, dir.create,
                 recursive = TRUE, showWarnings = FALSE))
