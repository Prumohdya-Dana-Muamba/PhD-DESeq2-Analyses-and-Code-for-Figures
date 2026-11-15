# Local data files (not committed)

Populate this folder on your own computer according to `config.R`.

The public Mol et al. (2024) re-analysis uses ENA project PRJEB76891. Place its
locally downloaded Salmon `quant.sf` result folders under
`public/mol_et_al_2024/salmon/`. These data files are not part of this code
bundle.


For the FastQC/MultiQC plots in `scripts/02_RNAseq_DESeq2_Analysis.R`, place
the four exported TSV files in `private/fastqc/`:

- `fastqc_per_base_sequence_quality_plot.tsv`
- `fastqc_per_sequence_gc_content_plot.tsv`
- `fastqc_per_sequence_quality_scores_plot.tsv`
- `fastqc_sequence_counts_plot.tsv`

The code expects these exports to contain all 24 study samples (sample IDs
`22160XR-04-01` to `22160XR-04-24`, forward and reverse reads). The
per-sequence quality plot also uses a manually edited, tab-delimited file named
`edited_transposed_per_sequence_quality.txt`. The script exports
`results/transposed_per_sequence_quality.csv` as the starting point for that
manual step. All of these study-specific inputs are local and private; they
are excluded from Git along with the rest of `data/`.
