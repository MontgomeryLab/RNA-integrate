# pash-1 vs wt example

An example run of the RNA-integrate pipelines on *C. elegans* *pash-1* mutant vs wild-type data. It uses mRNA-seq raw gene counts (RSEM) and small RNA-seq raw feature counts (tinyRNA).

`markdown/` and `integrate/` each hold a copy of the pipeline code with the params for this example, so each report is rendered from inside its own folder. Running them produces:

- a DESeq2 report for each dataset
- an integrative report that pairs miRNAs with their predicted mRNA targets, with cosmic plots, slope plots, a sign test and a genome plot of the mRNA fold changes

## Running

The commands need R with the packages listed in `Markdown_Pipeline/README.md` and `Integrative_Pipeline/README.md`, and pandoc. Run them one at a time.

```bash
# Integrative report (runs both DESeq2 analyses itself)
cd pasha_upload/integrate
Rscript -e 'rmarkdown::render("RNA_Integrate.Rmd", params = yaml::read_yaml("params_integrative_pasha_tier1.yml"))'

# Standalone mRNA DESeq2 report (with genome plot)
cd pasha_upload/markdown
Rscript -e 'rmarkdown::render("DESeq2_Report.Rmd", params = yaml::read_yaml("deseq2_params_mrna_pasha.yml"), output_file = "DESeq2_Report_mrna_pasha.html")'

# Standalone small RNA DESeq2 report
cd pasha_upload/markdown
Rscript -e 'rmarkdown::render("DESeq2_Report.Rmd", params = yaml::read_yaml("deseq2_params_srna_pasha.yml"), output_file = "DESeq2_Report_srna_pasha.html")'
```

The same commands can be run in RStudio after `setwd()` to the folder, without `Rscript -e`. `output_file` gives the two DESeq2 reports different names; without it both would be `DESeq2_Report.html` and the second would overwrite the first.

Notes:

- **Outputs:** each report is written into the folder it was rendered from, with a `<timestamp>_<experiment_id>_output/` folder holding results tables, plots and a copy of the params. The integrative run also writes the reports of its two DESeq2 steps into `integrate/`.
- **Code copies:** the `.Rmd` and `Genome_Plot.R` files in `markdown/` and `integrate/` are copies of `Markdown_Pipeline/` and `Integrative_Pipeline/` from this branch. If those change, copy them again.
- **Raw counts only:** both pipelines start from raw counts. DESeq2 normalizes them, so do not supply normalized or TPM values.
- **Integrative vs standalone:** the integrative report does not need the standalone reports to be run first. Those make separate reports. The standalone mRNA report shows gene names, while the integrative run's mRNA report shows WBGene IDs.

## Folder layout

```
pasha_upload/
├── README.md
├── markdown/                                 standalone DESeq2 reports (run from here)
│   ├── DESeq2_Report.Rmd                     copy of Markdown_Pipeline/DESeq2_Report.Rmd
│   ├── Genome_Plot.R                         copy of Markdown_Pipeline/Genome_Plot.R
│   ├── deseq2_params_mrna_pasha.yml          params: mRNA report (with genome plot)
│   └── deseq2_params_srna_pasha.yml          params: small RNA report
├── integrate/                                integrative report (run from here)
│   ├── RNA_Integrate.Rmd                     copy of Integrative_Pipeline/RNA_Integrate.Rmd
│   ├── DESeq2_Report.Rmd                     used by RNA_Integrate.Rmd for its two DESeq2 steps
│   ├── Genome_Plot.R                         genome plot functions
│   └── params_integrative_pasha_tier1.yml    params: integrative report
├── raw_counts/
│   ├── gene_counts_raw_WBGene.csv
│   ├── tinyrna_2026-10-22_20-08-03_feature_counts.csv
│   ├── tinyrna_2026-10-22_20-08-03_feature_counts_dedup.csv
│   └── dedup_tinyrna_counts.py
├── metadata/
│   ├── metadata_mrna_pasha.csv
│   └── metadata_srna_pasha.csv
└── annotation/
    ├── gene_table_mirna_pasha_tier1_WBGene.csv
    ├── gene_names_WS279.csv
    └── WS279_gene_coordinates.gtf
```

The inputs are shared by both folders, so file paths in the params start with `../` (for example `../raw_counts/gene_counts_raw_WBGene.csv`).

## Inputs

### Raw counts (`raw_counts/`)

| File | Contents |
|---|---|
| `gene_counts_raw_WBGene.csv` | mRNA: RSEM raw gene counts (rounded expected counts) for 29,970 genes, keyed by WBGene ID. Samples `mRNA295`–`mRNA302` are 4 wt and 4 *pash-1*. |
| `tinyrna_..._feature_counts.csv` | small RNA: tiny-count raw feature counts as written by tinyRNA, with 3 *pash-1* and 3 wt samples |
| `tinyrna_..._feature_counts_dedup.csv` | the same counts with one row per Feature ID (22,935 features). This is the file the pipelines read. |
| `dedup_tinyrna_counts.py` | makes the `_dedup` file: `python3 dedup_tinyrna_counts.py <feature_counts.csv> <output.csv>` |

tiny-count writes one row per Feature ID and class, so the same ID can appear 2–3 times, for example as both `5_miRNA` and `2_iso-miR`. The DESeq2 pipeline renames repeated IDs to `ID_2`, which clashes with tinyRNA's own multi-copy miRNA IDs (such as `MIMAT0032840_2`) and stops the run. The script keeps one row per ID in this order of priority: `5_miRNA` > `2_iso-miR` > `8_pre-miRNA` > CSR 22G > WAGO 22G > ALG 26G > ERGO 26G > piRNA.

### Metadata (`metadata/`)

| Column | Meaning |
|---|---|
| `counts_file` | **Empty on purpose.** It is only used when each sample has its own counts file (`htseq`, `salmon`, `rsem`). Here each dataset is one table set by `counts_matrix` in the params. |
| `sample_name` | sample label |
| `condition` | `wt` or `pash-1` |
| `control` | `TRUE` for the reference condition (`wt`) |

How `sample_name` is matched to the counts:

- **mRNA (`counts_matrix`):** count columns are matched to metadata rows by position, so the row order must follow `mRNA295`–`mRNA302`.
- **small RNA (`tiny_rna`):** count columns are matched by name. `sample_name` must equal the tiny-count column headers as R reads them, and R turns `-` into `.`, so `pash-1_rep_1` becomes `pash.1_rep_1`.

### Annotation (`annotation/`)

| File | Used by | Contents |
|---|---|---|
| `gene_table_mirna_pasha_tier1_WBGene.csv` | integrative report | 15,872 Tier 1 predicted miRNA → target pairs for 158 miRNAs. `sRNA_ID` is the miRBase MIMAT ID, which matches the tiny-count Feature ID. `Target_ID` is the WBGene ID, which matches the mRNA count rows. Also has `sRNA_Name`, `sRNA_Class` and `Target_Name`, plus extra columns that the pipeline ignores (`Best_Tier`, `N_Sites`, `Best_Seed`, `Max_PCT`). |
| `gene_names_WS279.csv` | standalone mRNA report | WBGene ID → public gene name (WormBase WS279) |
| `WS279_gene_coordinates.gtf` | genome plots | the `gene` rows of the WormBase WS279 canonical gene set GTF (`c_elegans.PRJNA13758.WS279.canonical_geneset_no-rRNA.gtf`), keeping only `gene_id`. It is 1.9 MB instead of 150 MB and gives the same plot. How it was made is in the file's header. |

## Genome plot

`generate_genome_plot: TRUE` in the params adds a **Genome Plots** section. It shows the log2 fold change of each gene at its position along chromosomes I–V and X:

- genes with padj < 0.05 are red (up) or blue (down); the rest are grey
- hovering shows the gene, fold change, padj, condition means and coordinates

In the integrative report the section comes between Cosmic Plots and Slope Plots and shows the mRNA results. The plot code is in `Markdown_Pipeline/Genome_Plot.R`. The settings are:

```yaml
generate_genome_plot: TRUE
gtf: "../annotation/WS279_gene_coordinates.gtf"
genome_chromosomes: "I,II,III,IV,V,X"   # "" = all chromosomes in the GTF
```

## Expected result

The integrative run with these inputs gives 697 miRNA–target pairs in which both the miRNA and the target change significantly (padj < 0.05 and fold change > 1.3). Of these, 526 change in opposite directions (75.5%; binomial test p = 3.54e-43), as reported in `integrative_pasha_t1_pash-1_vs_wt_sign_test.csv`.
