# ERBB2 copy number and breast tumour expression

This project compares TCGA PanCancer Atlas primary breast tumours with ERBB2 copy-number calls above zero (+1 gain and +2 high amplification) against tumours with observed calls of zero or below. It validates expression findings in the independent METABRIC cohort and evaluates a gene-only overall-survival model in held-out TCGA patients.

## Reproduce the analysis

Use Python 3.12 and R. The recorded run used R 4.5.0, DESeq2 1.46.0, glmnet 4.1-8, survival 3.8-3, limma 3.62.2, data.table 1.17.0 and matrixStats 1.5.0. Full R session details are in `results/R-session.txt`. Allow about 5 GB of disk space and 8 GB RAM. The six downloads total about 1.16 GB. Run all commands from the repository root.

1. Create a Python environment and install the pinned packages.

   ```bash
   python3 -m venv .venv
   source .venv/bin/activate
   python -m pip install -r requirements.txt
   ```

2. Install the R packages. On Debian 13, the binary packages below provide the analysis dependencies.

   ```bash
   sudo apt-get update
   sudo apt-get install r-base-core r-bioc-deseq2 r-bioc-limma r-cran-glmnet r-cran-survival r-cran-matrixstats r-cran-data.table r-cran-r.utils
   ```

   On another R installation, install the CRAN dependencies and a Bioconductor release compatible with your R version. This installs the compatible versions available at the time. Compare them with the recorded session for exact reproduction.

   ```r
   install.packages(c("BiocManager", "glmnet", "survival", "matrixStats", "data.table", "R.utils"))
   BiocManager::install(c("DESeq2", "limma"), ask = FALSE)
   ```

3. Run the workflow.

   ```bash
   bash run_analysis.sh
   ```

   In Windows PowerShell, activate the Python environment with `.venv\Scripts\Activate.ps1` and execute the individual Python and Rscript commands in `run_analysis.sh` in order, or run the workflow in WSL. Run a later stage directly to redraw a figure or repeat a test after its input stage has finished. The pipeline uses a fixed random seed (41040) for the survival split and tuning folds. PCA signs and the orientation of heatmap clusters can differ across numerical libraries.

4. To rebuild the written report, use the results included in this repository or the outputs of step 3.

   ```bash
   python scripts/08_report.py
   ```

   The command writes `report/ERBB2_Gene_Expression_Report.docx`. Use `--output PATH` for another destination. The generator reads the analysis tables and figures. The narrative, captions and interpretations describe this particular data release. To export the PDF, open the Word file and choose **Save as PDF**, or run LibreOffice from the repository root.

   ```bash
   soffice --headless --convert-to pdf --outdir report report/ERBB2_Gene_Expression_Report.docx
   ```

## Files and workflow

| File or directory | Purpose |
| --- | --- |
| [run_analysis.sh](run_analysis.sh) | Runs the complete data-to-figures workflow in order. |
| `config/inputs.tsv` | Download URLs and exact SHA-256 digests for both cBioPortal archives, the STAR matrix and its descriptor, the GENCODE v36 map and MSigDB Hallmark 2024.1.Hs. |
| [00_download.py](scripts/00_download.py) | Downloads or verifies the six inputs and extracts the expression, clinical patient, clinical sample, CNA and expression metadata tables. |
| [01_prepare.py](scripts/01_prepare.py) | Joins sample and patient identifiers, assigns copy-number groups, checks integer counts, selects one primary tumour per person and prepares the validation panel. |
| [common.R](scripts/common.R) | Shared count filtering, DESeq2 fitting, group contrast, matrix import and output functions. |
| [02_discovery.R](scripts/02_discovery.R) | Discovery DESeq2, fold-change rankings, VST, PCA inputs, heatmap genes and genomic locations. |
| [03_portal_sensitivity.R](scripts/03_portal_sensitivity.R) | Fits a limma-trend model to the specified batch-normalised RSEM file and compares gene effects with DESeq2. |
| [04_pathways.R](scripts/04_pathways.R) | Tests up and down Hallmark enrichment using the full FDR-significant lists and repeats the tests with a twofold cutoff. |
| [05_survival.R](scripts/05_survival.R) | Splits by patient, re-selects DE genes in training, applies training-based VST to the test set, tunes Cox LASSO and reports held-out discrimination. |
| [06_validation.R](scripts/06_validation.R) | Tests ERBB2, GRB7 and E2F in both cohorts, compares +2 versus ≤0, examines subtype adjustment and checks the portal measurements for the two named genes. |
| [07_figures.py](scripts/07_figures.py) | Renders the PCA, clustered heatmap, ERBB2 dose plot and Cox tuning curve. |
| [08_report.py](scripts/08_report.py) | Builds the editable Word report with the result tables, plots, references and repository link. |
| [report_text.py](scripts/report_text.py) | Editable narrative used by the report generator. |
| `data/raw/` and `data/derived/` | Input downloads and regenerable sample-level matrices. Created locally at run time. Set `BRCA_DATA_DIR` to use another raw-data directory. |
| `results/tables/` and `results/figures/` | Numerical results, model coefficients, patient split, tables underlying each figure and four publication-resolution PNGs. |

## Analytical decisions

**Identity and measurements.** Clinical sample IDs bridge to patient IDs. TCGA sample barcodes (15 characters) match the vial-specific STAR columns. Xena stores log₂(count + 1) and documents that replicate libraries may be averaged. The pipeline undoes the log transform and requires every reconstructed count in a vial to be finite, non-negative and within 0.00001 of an integer. It selects the first valid vial in barcode order, then one primary tumour per patient. Five mixed/fractional or otherwise invalid vials were discarded. Every represented sample retained a valid vial. One of the 1,068 portal-eligible patients lacked a matched STAR sample. Missing CNA is excluded before classification. Normalised RSEM is analysed directly on the log₂(1 + RSEM) scale in the sensitivity analysis.

**Genes and denominators.** Use unique named genes mapped in both TCGA expression sources. Retain at least 10 reads in at least 10% of samples. There were 15,231 prefiltered genes and 13,325 FDR-eligible genes. The main top-ten list ranks BH-significant genes by descending signed log₂ fold change. The absolute-magnitude and most-decreased lists are also provided. The Wald P values test a zero log₂ fold change. The twofold threshold is a separate observed-size filter. The pathway universe is the 13,325 FDR-eligible genes, and each set must contain at least ten such genes. Each threshold uses a single BH correction over the 50 up and 50 down tests.

**Figures and interpretation.** PCA uses centred, unscaled VST values for the 500 genes of highest variance. Heatmap selection uses the 30 smallest adjusted P values. Genes and samples are clustered by average linkage with Euclidean distance on row-standardised VST values before the colour scale is clipped. The heatmap uses all 1,067 discovery samples.

**Survival.** Overall survival is in months. `1:DECEASED` is an event and `0:LIVING` is right-censored. Training and testing are stratified by event and CNA group after excluding 13 zero-time records. The training-only DE and VST prevent use of the held-out patients in feature selection, size-factor references, dispersion fitting or penalty selection. Test size factors use the training reference. The ten CV folds for penalty tuning are balanced on the same strata. Both minimum-deviance and one-standard-error results are saved. The held-out C-index uses higher risk to predict shorter survival and an influence-function standard error for its 95% interval. The test-set hazard ratio is per training standard deviation of risk. A constant score yields all ties and a C-index of 0.5. The survival model was evaluated in TCGA only.

**Independent validation.** METABRIC log₂ Illumina microarray intensities remain on their supplied scale. The three planned endpoints are ERBB2, GRB7 and the mean of within-cohort standardised expression across shared, complete, variable Hallmark E2F targets. Two-sided Welch tests compare group means, with unadjusted 95% intervals and Holm correction across the three tests per cohort. The +2 and intrinsic-subtype analyses are sensitivity checks. Raw assay units differ between TCGA and METABRIC.

## Result checks

| Output | Reference result for this snapshot |
| --- | --- |
| `cohort_flow.tsv` and CNA frequency tables | TCGA 328 positive / 739 non-positive. METABRIC 470 / 1,510. |
| `tcga_differential_expression.tsv`, `de_summary.tsv`, `top10_signed_log2fc.tsv` | 7,003 BH-significant genes. ERBB2 log₂FC +2.838 and GRB7 +2.610. |
| `portal_sensitivity_summary.tsv` | Genome-wide effect-rank correlation 0.857. Of 107 twofold genes, 106 agree in direction. |
| `hallmark_all_significant.tsv`, `hallmark_overrepresentation.tsv` | 25 significant direction-by-set tests using all significant genes; none at the twofold threshold. |
| `pca_summary.tsv` | PC1 20.62% and PC2 7.73% of variance. |
| `survival_summary.tsv`, `cox_coefficients_lambda.min.tsv`, `survival_split.tsv` | 10 coefficients at the minimum. Held-out C = 0.610 in 318 patients with 45 deaths. The one-SE model retained zero genes. |
| `validation_tests.tsv`, `validated_e2f_genes.tsv` | ERBB2, GRB7 and the 182-gene E2F score each increased in METABRIC (Holm P < 0.05). |

The study archives and Xena tables are upstream resources that can change. A checksum mismatch stops the workflow before analysis. To reproduce this report, use a copy that matches the recorded digest. To analyse a newer release, preserve the old manifest, document the new hashes and treat the outputs as a new analysis.

## Data sources

- [TCGA breast invasive carcinoma, PanCancer Atlas](https://www.cbioportal.org/study/summary?id=brca_tcga_pan_can_atlas_2018)
- [METABRIC breast cancer](https://www.cbioportal.org/study/summary?id=brca_metabric)
- [NCI GDC STAR counts](https://docs.gdc.cancer.gov/Encyclopedia/pages/STAR_Counts/) and [UCSC Xena GDC hub](https://gdc.xenahubs.net/)
- [Human MSigDB Hallmark gene sets](https://www.gsea-msigdb.org/gsea/msigdb/human/collections.jsp)

The repository contains analysis code and derived results. Public cohort matrices are downloaded by the workflow.
