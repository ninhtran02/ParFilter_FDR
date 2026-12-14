# Crohn's disease: replicability analysis

This directory contains the R code for the Crohn's disease case study in Appendix G.2 of *A covariate-adaptive test for replicability across multiple studies with false discovery rate control* (Ninh Tran and Dennis Leung). The objective is to identify genes that are differentially expressed between patients with Crohn's disease (CD) and healthy controls in at least two or all three independent studies, at a nominal replicability false discovery rate of 0.05. No auxiliary covariates are used in the reported analysis.

## 1. Data sources and sample selection

The analysis uses processed microarray expression data and sample metadata from the NCBI Gene Expression Omnibus (GEO).

| Study | GEO accession | Platform | Primary comparison (CD versus healthy controls) |
| --- | --- | --- | --- |
| 1 | [GSE75214](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE75214) | GPL6244 | CD colon samples versus healthy colon samples |
| 2 | [GSE16879](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE16879) | GPL570 | Pretreatment CD colitis samples versus healthy colon samples |
| 3 | [GSE6731](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE6731) | GPL8300 | Affected CD biopsies versus healthy controls; retain the first affected biopsy per CD patient |

Sample groups are identified using the sample titles in the GEO metadata. The script exports the annotated sample metadata for each dataset so that these selections can be inspected.

## 2. Expression preprocessing and gene matching

1. Download the GEO Series Matrix files and cache them locally in `GEO_cache/`. Read the expression matrices and sample metadata using `GEOquery`, and align the metadata with the expression matrix columns.
2. Use the processed expression values supplied in the Series Matrix files. For GSE16879, transform the GCOS-normalized intensities using `log2(pmax(y, 1))`. For GSE75214 and GSE6731, treat the supplied expression values as already on the log2 scale and leave them unchanged. No additional between-array normalization or raw CEL-file preprocessing is performed in this script.
3. Map array probe identifiers to gene symbols using `AnnotationDbi::mapIds()` and the following platform-specific Bioconductor annotation packages:

   | Platform | Annotation package |
   | --- | --- |
   | GPL6244 | `hugene10sttranscriptcluster.db` |
   | GPL570 | `hgu133plus2.db` |
   | GPL8300 | `hgu95av2.db` |

   Discard probes without an unambiguous gene symbol and probes with non-finite expression values in any sample. Average expression values across probes mapped to the same gene using `limma::avereps()`.
4. After fitting the study-specific models, retain the intersection of gene symbols across the three studies and sort them to obtain a common row ordering. The manuscript reports 8,161 common genes. The precise number may depend on the annotation package versions installed.

## 3. Construction of base p-values

Differential expression is assessed independently within each study using the `limma` R package. For each gene, fit an unpaired two-group linear model with a no-intercept design (`model.matrix(~ 0 + grp)`) and the contrast CD minus healthy controls. Specifically, the script uses:

- `lmFit()` to fit the gene-wise linear models;
- `makeContrasts()` and `contrasts.fit()` to form the CD-versus-healthy contrast;
- `eBayes()` with default arguments to obtain moderated t-statistics and corresponding two-sided, unadjusted p-values for testing zero mean difference in expression.

Neither `voom` nor `limma-trend` is used. These are microarray expression data, not RNA-seq counts.

The primary p-values form the matrix `p_mat` (originally `P_mat`), with common genes in rows and GEO studies in columns, in the order given above. The script verifies that all p-values are finite and lie in [0, 1], and that the study and gene identifiers are aligned across matrices. Multiple-testing correction is performed subsequently by the replicability procedures, not by `limma`.

## 4. Auxiliary contrasts (not used in the reported analysis)

For completeness, the data preparation code also constructs auxiliary differential expression summaries from separate ulcerative colitis (UC) samples:

| Dataset | Auxiliary comparison | Model |
| --- | --- | --- |
| GSE75214 | Active UC versus inactive UC in the colon | Unpaired |
| GSE16879 | After versus before infliximab treatment in UC | Paired |
| GSE6731 | Affected versus unaffected biopsies in UC | Paired |

For the paired comparisons, within-patient expression differences are computed for complete pairs and analyzed using a one-sample linear model followed by `eBayes()`. The script checks that the primary and auxiliary sample sets do not overlap. The auxiliary signed and absolute moderated t-statistics, log-fold changes and unadjusted p-values are saved separately.

These auxiliary summaries are **not used** for the Crohn's disease analysis in Appendix G.2. Instead, all-zero covariate inputs are supplied to the methods that accept covariates: one zero column for CAMT, AdaPT and IHW, and a list of study-specific zero covariates for No-Covar-ParFilter.

## 5. Replicability analysis

The analysis assesses 2-out-of-3 and 3-out-of-3 replicability using the following methods:

- BH
- AdaFilter-BH
- Inflated-AdaFilter-BH
- CoFilter-BH
- CAMT
- AdaPT
- IHW
- No-Covar-ParFilter

The nominal FDR target is `q = 0.05`. Inflated-AdaFilter-BH is run at `q / sum(1 / (1:m))`, where `m` is the number of common genes. No-Covar-ParFilter uses `K = u` groups, `lambda_vec = rep(0.5, K)`, and screening cutoffs of 1 for full replicability. For partial replicability, the script sets `eta <- 0.5`, following the default implementation described in Section 5.1 of the manuscript. The random seed is `1234568`.

## 6. Running the analysis

Use an R installation with Bioconductor. The data preparation script checks for and installs missing packages through `BiocManager`. The required packages are `GEOquery`, `Biobase`, `limma`, `AnnotationDbi` and the three annotation packages listed above. The optional `curl` package provides an alternative download mechanism. Plotting requires `ggplot2`.

Install the dependencies described in [the environment guide](../../environment/README.md), then run from the repository root:

```bash
Rscript --vanilla real_data/Crohns_disease/Crohns_disease_case_study.R
```

The script sources the required methodology and comparison functions, loads `ggplot2`, and uses `generated/Crohns_disease/` as its working directory. Existing GEO caches or saved inputs should be placed in the corresponding subdirectories of that working directory. The archived manuscript figures under `results/` are not overwritten.

Run the data preparation and comparison sections in order. The script requires internet access to retrieve the GEO files unless they have already been cached. If a download fails, follow the script's instructions to download the Series Matrix file manually and save it in `GEO_cache/`.

## 7. Output files

All paths below are relative to the analysis working directory under `generated/`.

The directory `GEO_results_3studies/` contains the study-specific sample metadata and fitted results, as well as:

| File | Contents |
| --- | --- |
| `P_mat.csv` | Primary gene-by-study p-value matrix |
| `CD_meta_analysis_3studies.RData` | Aligned primary and auxiliary matrices, common gene symbols and study identifiers |
| `CD_auxiliary_inputs.RData` | Primary p-values and optional auxiliary summaries |
| `ParFilter_inputs_with_X_lists.RData` | Actual comparison inputs: primary p-values and all-zero covariates |

The comparison code also saves `rejection_sets_u2.rds`, `rejection_sets_u3.rds`, `rejection_counts_u2.csv` and `rejection_counts_u3.csv` in `GEO_results_3studies/`. A failed competitor fit stops the analysis rather than being counted as zero discoveries.

The comparison code produces `CD_2.pdf` and `CD_3.pdf` in the working directory, showing the numbers of rejections for the two replicability levels. The final lines identify the genes rejected exclusively by No-Covar-ParFilter at 3-out-of-3 replicability and rank them by their Stouffer-GBHPC p-values.
