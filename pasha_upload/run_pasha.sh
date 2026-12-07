#!/usr/bin/env bash
# Run the pash-1 vs wt analysis on the inputs in this folder.
#   mrna         Markdown_Pipeline/DESeq2_Report.Rmd + deseq2_params_mrna_pasha.yml
#                -> <dd_mm_yy>_DESeq2_Report_mrna_pasha.html  (with genome plot)
#   srna         Markdown_Pipeline/DESeq2_Report.Rmd + deseq2_params_srna_pasha.yml
#                -> <dd_mm_yy>_DESeq2_Report_srna_pasha.html
#   integrative  Integrative_Pipeline/RNA_Integrate.Rmd + params_integrative_pasha_tier1.yml
#                -> integrative_run/<dd_mm_yy>_Integrative_Report_pasha_tier1.html
# Each run also writes <timestamp>_<experiment_id>_output/ folders. Runs go one after the other.
# The Rmds are rendered where they are in the repo; all reports and output folders are written here
# (integrative_run/ for the integrative run).
# Run from this folder:  bash run_pasha.sh [mrna] [srna] [integrative]   (default: all three)
set -euo pipefail

run_deseq2() {
  Rscript -e "p <- yaml::read_yaml('deseq2_params_$1_pasha.yml')
              rmarkdown::render('../Markdown_Pipeline/DESeq2_Report.Rmd', params = p,
                                knit_root_dir = getwd(), intermediates_dir = getwd(), output_dir = getwd(),
                                output_file = paste0(format(Sys.Date(), '%d_%m_%y_'), 'DESeq2_Report_$1_pasha.html'))"
}

run_integrative() {
  mkdir -p integrative_run
  # File paths in the params are relative to this folder; make them full paths since the run works in integrative_run/
  Rscript -e "p <- yaml::read_yaml('params_integrative_pasha_tier1.yml')
              for (k in c('mrna_counts_matrix', 'small_rna_counts_matrix', 'mrna_metadata', 'small_rna_metadata',
                          'gene_table', 'mrna_class_parameters', 'small_rna_class_parameters', 'gtf')) {
                if (!is.null(p[[k]]) && nzchar(p[[k]])) p[[k]] <- normalizePath(p[[k]], mustWork = TRUE)
              }
              run_dir <- normalizePath('integrative_run')
              # knitr notes a working-directory change (and undoes it) when the report's knit_child sections
              # are knitted outside the Rmd's folder; outputs are not affected, so that note is not shown
              withCallingHandlers(
                rmarkdown::render('../Integrative_Pipeline/RNA_Integrate.Rmd', params = p,
                                  knit_root_dir = run_dir, output_dir = run_dir,
                                  output_file = paste0(format(Sys.Date(), '%d_%m_%y_'), 'Integrative_Report_pasha_tier1.html')),
                warning = function(w) {
                  if (grepl('You changed the working directory', conditionMessage(w), fixed = TRUE)) invokeRestart('muffleWarning')
                })"
}

for run in ${@:-mrna srna integrative}; do
  case "$run" in
    mrna|srna)   run_deseq2 "$run" ;;
    integrative) run_integrative ;;
    *) echo "Unknown run: $run (use mrna, srna or integrative)" >&2; exit 1 ;;
  esac
done
