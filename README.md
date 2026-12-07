# PhD RNA-seq and validation analysis code

This repository contains R scripts derived from the original working file
`PhD DESeq2 Analyses and Codes for Figures.R`. The code is organised into
separate analysis modules to make it easier to navigate and review.

## Data availability and privacy

**The RNA-seq dataset generated for this PhD study is not included in this
repository and must not be uploaded or made public at this stage.** The local
paths for the study Salmon outputs, RT-qPCR data, western blot data, and
intermediate result tables are configured in `config.R`, which is excluded
from Git. The `data/` folder is also excluded from Git except for this README.

The Mol et al. (2024) re-analysis is identified in the original code by ENA
project accession **PRJEB76891**. Its Salmon `quant.sf` outputs are expected
locally under `data/public/mol_et_al_2024/salmon/`; they are not bundled here.
This repository includes the analysis code only, not public or private data
files. The Mol et al. dataset is kept logically separate from the private PhD
study dataset.

## Repository contents

- `00_Setup.R` — loads required packages and the local configuration.
- `config.example.R` — template for local input/output paths. Copy it to
  `config.R` and edit it; do not commit `config.R`.
- `PACKAGE_CITATIONS.R` — citation commands from the original file, retained
  separately from analysis execution.
- `scripts/01_Mol_et_al_2024_Reanalysis.R` — public Mol et al. re-analysis.
- `scripts/02_RNAseq_DESeq2_Analysis.R` — FastQC quality-control plots,
  mapping-rate plots, and the main monocyte/MDM DESeq2 comparisons.
- `scripts/03_RNAseq_RTqPCR_Validation.R` — RT-qPCR validation and
  reference-gene analyses.
- `scripts/04_ISG_Heatmaps_and_GSEA.R` — ISG circular heatmaps and GSEA.
- `scripts/05_DEG_Correlation_and_Interaction_Analysis.R` — core/non-core DEG
  and ISG correlations, plus interaction-related uncertainty estimates.
- `scripts/06_VIPER_TF_Activity_Analysis.R` — DoRothEA/VIPER analysis.
- `scripts/07_STAT1_STAT3_Western_Blot.R` — western blot data visualisation.
- `scripts/08_IL6_ELISA_Analysis.R` — IL-6 ELISA data visualisation.

## Local folder layout expected by `config.example.R`

```text
data/
├── public/
│   └── mol_et_al_2024/
│       └── salmon/                 # public PRJEB76891 Salmon output folders
├── private/                        # NOT yet published
│   ├── salmon/
│   │   ├── Monocytes/              # study quant.sf subfolders
│   │   └── MDMs/                   # study quant.sf subfolders
│   ├── fastqc/                     
│   │   ├── Monocytes/              # private FastQC TSV exports
│   │   └── MDMs/                   # private FastQC TSV exports
│   ├── validation/                 # RT-qPCR and western blot CSV inputs
│   └── analysis_intermediates/     # previously exported result CSV files
└── reference/                      # local GENCODE v43 GTF annotation

results/                            # local outputs; excluded from Git
```

The script expects the original sample subfolder names to remain intact. The
GENCODE v43 annotation file should be named
`gencode.v43.primary_assembly.annotation.gtf.gz`. The validation files expected
by the code are `Full RNA-Seq Validation.csv` and
`Western Blot Data.csv`. The FastQC folder should
contain the four TSV exports listed in `data/README.md`; the per-sequence
quality score plot additionally requires a manually edited tab-delimited file.

## Setup

1. Open the repository as an RStudio Project (`PhD-RNAseq-Analysis.Rproj`).
2. Copy `config.example.R` to `config.R`.
3. Edit the paths in `config.R` if your local folder arrangement differs.
4. Populate the local `data/` folders with the required inputs. Keep your PhD
   study data private and out of Git.
5. Install the required R packages. CRAN packages can be installed with
   `install.packages()`. Bioconductor packages can be installed using
   `BiocManager::install()`. `00_Setup.R` checks for packages but does not
   install them automatically.
6. Run the relevant script in `scripts/`. Each script sources `00_Setup.R`.

The code uses Bioconductor packages including DESeq2, GenomicFeatures,
AnnotationDbi, clusterProfiler, enrichplot, org.Hs.eg.db, goseq, limma,
BiocParallel-related dependencies as required by installed packages, plus
CRAN packages including ggplot2, tidyverse, circlize, ComplexUpset, viper,
decoupleR, dorothea, pheatmap, patchwork, ggtext, and `here`. The setup file
contains the full package check list.

## Important reproducibility notes

- The Mol et al. script expects precomputed Salmon `quant.sf` files. It does
  not download FASTQ files or run Salmon quantification.
- Most scripts for the PhD study require private Salmon outputs and/or private
  validation inputs. They cannot be run from a public clone without locally
  supplying those inputs.
- Some downstream scripts read CSV tables previously exported during the
  original analysis. The original file has a mixture of active and commented
  `write.csv()` calls. Before running the entire workflow from a clean state,
  check that the required intermediate CSVs exist in
  `analysis_intermediate_dir`, or manually review which exports should be
  enabled in the preceding script. This bundle does not fabricate these files.
- A `renv.lock` file has not been generated because the R environment and
  installed package versions used for the original analyses were not supplied.
  After confirming the environment in R, use `renv::init()` followed by
  `renv::snapshot()` to create a genuine lockfile. Do not use an invented or
  placeholder lockfile.
