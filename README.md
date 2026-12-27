# ERBB2 copy number and breast tumour expression

This repository contains the analysis and [report source](report/main.tex) for ANAT40040 Assignment 2 at University College Dublin. It compares primary breast tumours in the TCGA PanCancer Atlas and tests expression findings in METABRIC.

**Study definition.** A positive ERBB2 copy-number alteration (CNA) call comprises low gain (+1) and high amplification (+2). The comparison group comprises observed calls ≤0. Missing calls are excluded. The HER2 annotation and the HER2-enriched expression subtype are separate variables. Neither determines the groups.

## Report

The [report folder](report/) contains the [full text and captions](report/main.tex), [six tables](report/tables/), [four main figures and two appendix figures](report/figures/), and the [Python build script](report/build.py). All figures are drawn in LaTeX using TikZ and coloured rules, including the 30 by 1,067 heatmap. The sample selection diagram explains how extra vials were handled.

Compile `main.tex` with pdfLaTeX twice from the report folder, or run the commands below from the repository root. The saved TeX sources are self-contained. No external images, raw data or R installation are needed for compilation.

```bash
python report/build.py                   # PDF using the saved TeX files
python report/build.py --word            # PDF and editable Word document
python report/build.py --check           # Compare all diagrams and tables with the derived TSVs
python report/build.py --refresh         # Regenerate diagrams and tables, then build the PDF
```

Use Python 3.10 or later and a TeX Live installation with TikZ, the standard PostScript fonts, microtype, booktabs, geometry, fancyhdr and hyperref. The optional Word export needs `python-docx==1.2.0` and Poppler's `pdftocairo`. Text and tables are editable in Word. The figures are rendered from the same TeX at 480 dpi. Compiled documents stay in the local `report/build/` directory.

Checking or regenerating the exhibits uses the packages in [requirements.txt](requirements.txt) and the [derived tables](results/tables/). Edit the narrative in `main.tex`, keeping one paragraph per source line for Word export. The refresh command replaces generated figure and table files. Review any numerical statements in the narrative separately if the analysis changes.

## Inspect the results

| Question | Data and code |
| --- | --- |
| Who was included? | [Participant flow](results/tables/cohort_flow.tsv), [age, sex, stage and grade](results/tables/clinical_profile.tsv), [TCGA calls](results/tables/tcga_cna_counts.tsv), [METABRIC calls](results/tables/metabric_cna_counts.tsv) |
| Which genes differed? | [DESeq2 results](results/tables/tcga_differential_expression.tsv), [ten largest increases](results/tables/top10_signed_log2fc.tsv), [ten largest absolute changes](results/tables/top10_absolute_log2fc.tsv), [locations](results/tables/gene_locations.tsv), [RSEM comparison](results/tables/portal_sensitivity_summary.tsv) |
| What patterns appear across patients? | [PCA by CNA and subtype](results/figures/01_pca.png), [variance by group](results/tables/pca_case_mix.tsv), [clustered heatmap](results/figures/02_heatmap.png) |
| Which pathways were enriched? | [All FDR-significant genes](results/tables/hallmark_all_significant.tsv), [twofold subset](results/tables/hallmark_overrepresentation.tsv) |
| What replicated in METABRIC? | [Welch tests](results/tables/validation_tests.tsv), [E2F genes](results/tables/validated_e2f_genes.tsv), [ERBB2 distributions](results/figures/03_validation_dose.png), [mean expression by CNA](results/figures/05_copy_number_means.png) |
| What does the binary threshold combine? | [Within-group contrasts](results/tables/within_group_contrasts.tsv), [subtype and grade counts](results/tables/case_mix_by_cna.tsv), [adjusted differences](results/tables/case_mix_sensitivity.tsv), [recorded HER2 status](results/tables/metabric_her2_by_cna.tsv) |
| How well did the survival model perform? | [Penalty curve](results/figures/04_cox_tuning.png), [coefficients](results/tables/cox_coefficients_lambda.min.tsv), [test results](results/tables/survival_summary.tsv), [stage comparison](results/tables/stage_comparison.tsv) |

## Run the offline checks

The numerical outputs and five figures are included. From the repository root, use Python 3.12 and the packages in [requirements.txt](requirements.txt).

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python scripts/test_identifiers.py
python scripts/08_check_results.py
python scripts/07_figures.py
```

On Windows use `.venv\Scripts\Activate.ps1` in PowerShell. Once the dependencies are installed these checks and plots require no network access or R installation. The plot script regenerates the PNG files, heatmap column order and PCA comparison. The checks verify identifiers, rankings, multiple-testing corrections, cross-cohort statistics and test-set concordance against the archived outputs. They do not refit the R models.

## Reproduce from source data

The original analysis used R 4.5.0, DESeq2 1.46.0, limma 3.62.2, glmnet 4.1-8, survival 3.8-3, data.table 1.17.0 and matrixStats 1.5.0. See the [recorded R session](results/R-session.txt). Allow roughly 5 GB of free disk space and 8 GB of RAM. The six downloads total approximately 1.16 GB.

On Debian 13, install the R dependencies with the following commands.

```bash
sudo apt-get update
sudo apt-get install r-base-core r-bioc-deseq2 r-bioc-limma r-cran-glmnet r-cran-survival r-cran-matrixstats r-cran-data.table r-cran-r.utils
```

For other R installations, use CRAN and the appropriate Bioconductor release. Compare the installed versions with the recorded session before interpreting small numerical differences.

```r
install.packages(c("BiocManager", "glmnet", "survival", "matrixStats", "data.table", "R.utils"))
BiocManager::install(c("DESeq2", "limma"), ask = FALSE)
```

Activate the Python environment above and run the entire workflow from the repository root.

```bash
bash run_analysis.sh
```

The [runner](run_analysis.sh) stops on a failed stage. On Windows, use WSL or run the individual Python and R commands in the same order. Outputs replace the local files in `results/`. Use a fresh clone if you want to compare runs.

The [input manifest](config/inputs.tsv) pins the archives, STAR matrix and descriptor, GENCODE v36 map and MSigDB Hallmark 2024.1.Hs. A checksum mismatch stops the download. For exact reproduction supply files matching the recorded digests. A different release needs its own manifest and results. The derived clinical summaries can be recalculated independently after supplying the four portal clinical files under `data/raw/{tcga,metabric}/` and running `python scripts/06_context.py`. The [clinical file checksums](config/clinical_checksums.tsv) identify the exact inputs used for these summaries.

## Workflow and analytical choices

| Stage | Responsibility |
| --- | --- |
| [00_download.py](scripts/00_download.py) | Verify source hashes and extract the portal tables under `data/raw/`. Set `BRCA_DATA_DIR` to change this directory. |
| [01_prepare.py](scripts/01_prepare.py) | Link clinical records, apply CNA groups, filter gene identities, check count reconstruction and write the matched matrices to `data/derived/`. |
| [common.R](scripts/common.R) and [02_discovery.R](scripts/02_discovery.R) | Filter counts, estimate the DESeq2 contrast, rank genes and derive VST values, genomic positions and principal components. |
| [03_portal_sensitivity.R](scripts/03_portal_sensitivity.R) | Fit limma-trend to the batch-normalised RNASeqV2 RSEM data in the same TCGA tumours. |
| [04_pathways.R](scripts/04_pathways.R) | Test higher and lower expression separately for the 50 Hallmark sets at two thresholds. |
| [05_survival.R](scripts/05_survival.R) | Split patients, repeat screening and transformations in training, tune Cox LASSO and evaluate the fixed scores on held-out patients. |
| [06_validation.R](scripts/06_validation.R) | Test ERBB2, GRB7 and E2F in both cohorts, repeat the comparison for +2 versus ≤0 and examine TCGA subtype. |
| [06_context.py](scripts/06_context.py) | Summarise matched clinical records, compare CNA levels, examine case mix and compare survival ranks against stage. |
| [07_figures.py](scripts/07_figures.py) | Draw the figures directly from tables, using identical PCA coordinates in the two panels. |
| [08_check_results.py](scripts/08_check_results.py) and [test_identifiers.py](scripts/test_identifiers.py) | Check the archived analysis and exercise the handling of ambiguous identifiers with small examples. |

### Duplicate rows and patient selection

- The expression inputs are indexed by gene symbol. Every occurrence of a repeated symbol in the portal expression file or GENCODE mapping is excluded from that mapping. Empty, `NA` and `?` symbols are excluded. The METABRIC panel also requires unique matches. Ambiguous ERBB2 or GRB7 targets stop the run. The same exclusion applies to the limma sensitivity analysis.
- Preparation writes `results/tables/symbol_audit.tsv` with input totals, missing symbols, repeated symbols, the number of rows they occupy and remaining unique names. These source-level counts require the raw files. The original run recorded 17,801 unambiguously matched TCGA genes before the count filter.
- Repeated clinical patient keys, sample keys and assay column IDs are rejected. Patient IDs may legitimately occur on several sample rows. The clinical sample table bridges sample to patient.
- TCGA sample barcodes match the first 15 characters of STAR vial IDs. After reversing log₂(count + 1), all counts in a vial must be finite, non-negative within numerical tolerance and within 0.00001 of an integer. The first valid vial in barcode order represents a sample. The first eligible primary sample in sample-ID order represents a patient.
- Of 1,078 candidate TCGA vials, five failed the checks and six were additional passing vials. All 1,067 represented samples had a usable vial. One other portal-eligible patient lacked a STAR match. Neither matched cohort needed a further patient-level exclusion.

### Expression and enrichment

The TCGA portal file `data_mrna_seq_v2_rsem.txt` contains batch-normalised values. It defines eligible samples and genes and is analysed on the log₂(1 + RSEM) scale. DESeq2 uses matched, unnormalised integer STAR counts. It estimates the positive versus non-positive contrast using the design `~ group`. Retain genes with at least 10 reads in at least 10% of samples. The Wald test evaluates a zero log₂ fold change. The twofold threshold is a separate observed-size filter.

The primary top ten use descending signed log₂ fold change among genes at Benjamini–Hochberg FDR below 0.05. Absolute and most-decreased rankings are also saved. For each threshold the hypergeometric background is all 13,325 genes with adjusted P values. A single Benjamini–Hochberg correction covers 100 direction-by-set tests. Terms need at least ten eligible genes.

PCA uses centred, unscaled VST values for the 500 genes of highest variance. Separate one-factor R² values use the same 981 subtype-annotated tumours. The heatmap uses the 30 smallest adjusted P values. Average linkage and Euclidean distance use row z-scores before clipping colours at ±2.5. PCA signs and the orientation of cluster trees may vary across libraries.

### Validation and clinical context

METABRIC Illumina measurements remain on their supplied log₂ scale. The E2F score averages within-cohort gene z-scores for shared, complete, variable targets. Welch intervals are nominal. Holm correction covers three two-sided comparisons per cohort. The +2 versus +1 and −1 versus 0 intervals are exploratory. Models with and without categorical TCGA subtype or METABRIC grade use identical complete cases. Neither adjustment identifies a causal effect. TCGA stage X and missing records remain unknown. The METABRIC HER2 field is tabulated as supplied.

### Survival

Overall survival is measured in months. Death from any cause is an event and living patients are censored at last follow-up. Thirteen zero-time records are excluded. The 70/30 split and ten training folds are stratified by event and CNA group (seed 41040). Training determines the differential expression screen, reference size factors, dispersion trend and tuning penalty. The test data never enter those fits.

The minimum-deviance model has ten non-zero coefficients. The one-standard-error rule selects none and ties all patients. The main Harrell C interval uses the influence-function standard error. The hazard ratio scales the score by its training standard deviation. For the exploratory stage benchmark, the fixed score and ordinal stage I–IV use the same 313 test patients with known stage. The difference is gene C minus stage C. Percentile intervals use 5,000 paired patient bootstrap samples (seed 41040), without refitting. METABRIC validates expression findings only.

## Data and methods

- [TCGA Breast Invasive Carcinoma, PanCancer Atlas 2018](https://www.cbioportal.org/study/summary?id=brca_tcga_pan_can_atlas_2018) and [METABRIC](https://www.cbioportal.org/study/summary?id=brca_metabric) via [cBioPortal](https://doi.org/10.1126/scisignal.2004088)
- [GDC STAR counts](https://docs.gdc.cancer.gov/Encyclopedia/pages/STAR_Counts/) via [UCSC Xena](https://doi.org/10.1038/s41587-020-0546-8)
- [DESeq2](https://doi.org/10.1186/s13059-014-0550-8), [limma](https://doi.org/10.1093/nar/gkv007), [MSigDB Hallmark](https://doi.org/10.1016/j.cels.2015.12.004) and [glmnet Cox regression](https://doi.org/10.18637/jss.v039.i05)

Source matrices are downloaded locally and excluded from version control. The repository includes derived tables indexed by public study identifiers.
