# DSS-induced colitis: replicability analysis

This directory contains the R code for the DSS-induced colitis case study in Section 6 of *A covariate-adaptive test for replicability across multiple studies with false discovery rate control* (Ninh Tran and Dennis Leung). The objective is to identify genes that are differentially expressed between untreated mice and mice with dextran sodium sulfate (DSS)-induced colitis in at least two or all three studies, at a nominal replicability false discovery rate of 0.05. Five auxiliary covariates are constructed from additional experimental conditions.

## 1. Data sources and sample selection

The analysis uses processed microarray expression data and sample metadata from the NCBI Gene Expression Omnibus (GEO).

| Study | GEO accession | Platform | Primary comparison (untreated versus DSS-treated) | Sample sizes |
| --- | --- | --- | --- | --- |
| 1 | [GSE35651](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE35651) | GPL7202 | Untreated wild-type (WT) mice versus DSS-treated WT mice | 2 per group |
| 2 | [GSE89851](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE89851) | GPL16570 | Healthy saline-treated mice versus colitis saline-treated mice | 4 per group |
| 3 | [GSE186597](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE186597) | GPL16570 | Untreated WT mice versus DSS-treated WT mice | 4 per group |

The script uses the original GEO2R group assignment for GSE35651 (the code `110022334455` applied to sorted GSM accessions) and explicit GSM accession mappings for GSE89851 and GSE186597. The sample group assignments are aligned with the expression matrix by accession. Where informative sample titles are available, the script checks genotype and treatment assignments against the metadata. The sample accessions, titles and assigned groups are exported to `audit/` within the results directory when the data are reconstructed from GEO.

## 2. Expression preprocessing and gene matching

1. Retrieve the GEO Series Matrix files and platform annotations using `GEOquery`, or read locally cached Series Matrix files. The script uses `ExpressionSet` objects and selects the specified platform for each study.
2. Use the processed expression values supplied in the Series Matrix files. Following the GEO2R-style log-transformation rule implemented in the script, apply a log2 transformation if the 99th percentile exceeds 100, or if the maximum minus the minimum exceeds 50 and the first quartile is positive. When a log2 transformation is required, nonpositive intensities are set to missing values before transformation. Otherwise, leave the processed expression values unchanged. No additional between-array normalization or raw CEL-file preprocessing is performed by this script.
3. Map probes to gene symbols using the GEO feature annotations (`AnnotGPL = TRUE`). Remove missing or invalid gene symbols. For GPL16570, if fewer than 1,000 usable symbols are obtained, use `AnnotationDbi::mapIds()` with the `mogene20sttranscriptcluster.db` annotation package, taking the first mapped symbol when multiple mappings are returned.
4. Remove probes with missing gene symbols or non-finite expression values in any sample. For each gene represented by multiple probes, retain the probe with the highest average expression across all samples in the study, rather than selecting the probe with the smallest p-value.
5. After fitting the study-specific models, retain the intersection of gene symbols across all three studies with finite primary p-values, auxiliary coefficients and auxiliary moderated t-statistics. The manuscript uses 14,620 common genes. The script checks this number and stops if it differs, rather than silently proceeding with a different set of genes.

## 3. Construction of base p-values

Differential expression is assessed separately within each study using the `limma` R package. A no-intercept linear model (`model.matrix(~ 0 + group)`) is fitted for each gene, with one coefficient for each experimental group. The primary and auxiliary contrasts are specified within the same study-specific model.

Specifically, the script uses:

- `lmFit()` to fit the gene-wise linear models;
- `makeContrasts()` and `contrasts.fit()` to obtain the primary and auxiliary contrasts;
- `eBayes(..., proportion = 0.01)` to obtain moderated t-statistics and their corresponding two-sided, unadjusted p-values. The default settings for `trend` and `robust` are retained (both `FALSE`).

For each study, the unadjusted p-values corresponding to the primary contrast are extracted from `fit$p.value[, 1L]`. These form the matrix `p_mat`, with 14,620 genes in rows and three studies in columns, in the order listed above. The tests concern zero mean differences in expression. Multiple-testing correction is performed subsequently by the replicability procedures, not by `limma`.

Neither `voom` nor `limma-trend` is used. These are processed microarray expression data rather than RNA-seq counts.

## 4. Construction of auxiliary covariates

The auxiliary covariates are estimated mean differences in gene expression, obtained from the coefficients of five additional limma contrasts. They are constructed from experimental groups distinct from those in the primary contrasts.

| Dataset | Auxiliary comparison (contrast direction) | Number of covariates |
| --- | --- | --- |
| GSE35651 | Untreated versus DSS-treated Atf6b-knockout mice; untreated versus DSS-treated Atf6a-knockout mice | 2 |
| GSE89851 | Healthy probiotic-treated versus colitis probiotic-treated mice; colitis cyclosporine A (CsA)-treated versus colitis probiotic-treated mice | 2 |
| GSE186597 | Untreated versus DSS-treated Dok3-knockout mice | 1 |

The two auxiliary comparisons in GSE89851 share the colitis probiotic-treated group; neither uses the primary comparison groups.

The raw covariates (`raw_covars`) are extracted from `fit$coefficients`, **not** from the moderated t-statistics in `fit$t`. Each of the five columns is centered and scaled to have mean zero and sample standard deviation one across the 14,620 common genes using `scale(raw_covars)`.

The following covariate representations are used:

- `X_list`: a list containing the three study-specific covariate matrices (with 2, 2 and 1 columns, respectively), supplied to ParFilter;
- `X_mat`: the combined five-column standardized covariate matrix, supplied to AdaPT and CAMT;
- `IHW_covars`: the row-wise mean of the five standardized covariates, supplied to IHW.

No-Covar-ParFilter receives all-zero study-specific covariates. The corresponding auxiliary moderated t-statistics (`raw_t_covars`) are retained for auditing only and are not used as covariate inputs. The use of disjoint sample groups for the primary and auxiliary contrasts does not by itself establish statistical independence, since the contrasts share the fitted study-specific model and the preprocessing uses the study's expression matrix.

## 5. Replicability analysis

The analysis assesses 2-out-of-3 and 3-out-of-3 replicability using the following methods:

- ParFilter
- BH
- Inflated-AdaFilter-BH
- AdaFilter-BH
- CAMT
- AdaPT
- IHW
- CoFilter-BH
- No-Covar-ParFilter

The nominal FDR target is `q = 0.05`. Inflated-AdaFilter-BH is run at `q / sum(1 / (1:m))`, where `m` is the number of common genes. Both ParFilter implementations use `K = u` groups, `lambda_vec = rep(0.5, K)`, and `eta_vec = rep(0.5, n)` for partial replicability or `eta_vec = rep(1, n)` for full replicability. The random seed is `1234567`.

The supplied comparison code records an empty rejection set if CAMT or AdaPT raises an error. An empty set produced by this fallback should be distinguished from a successful run returning no discoveries.

## 6. Running the analysis

Use an R installation with Bioconductor. Reconstructing the inputs from GEO requires `GEOquery`, `limma` and `Biobase`. The GPL16570 annotation fallback additionally requires `AnnotationDbi` and `mogene20sttranscriptcluster.db`. The script installs missing packages where specified. Plotting requires `ggplot2`.

Before running the script:

- Set the working directory to this analysis directory (replace or remove the machine-specific `setwd()` call at the beginning of the script).
- Load the accompanying ParFilter and competing-method functions, including `ParFilter`, `AdaFilter_procedure`, `CoFilter_procedure`, `BH_procedure`, `CAMT_procedure`, `AdaPT_procedure`, `IHW_procedure` and `stouffer_fun`, along with their dependencies.
- Load `ggplot2`.

Run the data preparation and comparison sections in order. The script obtains its primary p-values and raw auxiliary coefficients from the following sources, in decreasing order of preference:

1. Previously saved coefficient-based inputs in `DSS_3study_GSE35651_GSE89851_GSE186597_coefficients/`;
2. Previously saved inputs in `DSS_3study_GSE35651_GSE89851_GSE186597_moderated_t/`;
3. The original exported primary p-value and raw auxiliary CSV files in the latter directory;
4. Reconstruction from GEO, using `DSS_3study_ParFilter/geo_cache/` for cached GEO files.

In all cases, the standardized covariate matrices are reconstructed from the raw coefficients rather than reusing previously saved standardized matrices. If the GEO download fails, use the existing saved inputs or place the official Series Matrix and matching platform annotation files in the GEO cache directory.

For standalone execution using saved inputs, the study-order validation in the supplied script must not depend on `study_results`, which is created only in the GEO reconstruction branch. Use `identical(colnames(p_mat), c("GSE35651", "GSE89851", "GSE186597"))` in place of `identical(colnames(p_mat), names(study_results))` in the input checks.

## 7. Output files

The directory `DSS_3study_GSE35651_GSE89851_GSE186597_coefficients/` contains:

| File | Contents |
| --- | --- |
| `p_mat.csv` | Primary gene-by-study p-value matrix |
| `raw_auxiliary_coefficients.csv` | Five unstandardized contrast coefficients |
| `raw_moderated_t_covariates_AUDIT_ONLY.csv` | Auxiliary moderated t-statistics, not used as covariates |
| `X_mat.csv`, `PF_covars.csv` | Five standardized coefficient-based covariates |
| `GSE35651_X.csv`, `GSE89851_X.csv`, `GSE186597_X.csv` | Study-specific standardized covariate matrices |
| `IHW_covariate.csv` | Gene symbols and the covariate supplied to IHW |
| `DSS_3study_GSE35651_GSE89851_GSE186597_inputs_coefficients.RData` | Actual analysis inputs, raw auxiliary summaries and input provenance |
| `rejection_sets_u2.rds`, `rejection_sets_u3.rds` | Rejected feature indices for all methods at each replicability level |
| `rejection_counts_u2.csv`, `rejection_counts_u3.csv` | Numbers of rejections for all methods |
| `audit/` | Sample group assignments and applicable annotation audit files generated during GEO reconstruction |

The comparison code also produces `DSS_Colitis2.pdf` and `DSS_Colitis3.pdf` in the working directory, showing the numbers of rejections for the two replicability levels. The final lines identify genes rejected exclusively by ParFilter at 3-out-of-3 replicability and rank them by their Stouffer-GBHPC p-values.
