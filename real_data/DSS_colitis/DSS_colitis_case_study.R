setwd("/Users/ninht/Library/CloudStorage/GoogleDrive-ninhtran021998@gmail.com/My Drive/PhD/Replicability/Paper Simulations/Covariate-Assisted/Second Round Codes/RealData2/DSS_Colitis")

# ============================================================================
# DSS-induced colitis
# GSE35651, GSE89851, GSE186597
# Main tests: WT/healthy untreated vs DSS-treated (3 p-value columns).
# Auxiliary covariates: five standardized limma contrast COEFFICIENTS.
# X_list: m x 2, m x 2, m x 1. X_mat: m x 5. p_mat: m x 3.
# ============================================================================

options(timeout = max(900, getOption("timeout")))
# On installations that use download.file for GEO requests, prefer libcurl.
if (is.null(getOption("download.file.method.GEOquery"))) {
  options(download.file.method.GEOquery = "libcurl")
}

# Separate output folder so the coefficient-based analysis is not overwritten.
# Reuse the GEO cache and/or saved primary inputs from the original script.
out_dir <- "DSS_3study_GSE35651_GSE89851_GSE186597_coefficients"
cache_dir <- file.path("DSS_3study_ParFilter", "geo_cache")
audit_dir <- file.path(out_dir, "audit")
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(audit_dir, recursive = TRUE, showWarnings = FALSE)

# Prefer the input .RData previously written by the ORIGINAL DSS script.
# It already contains p_mat AND the unstandardized auxiliary coefficients
# (raw_covars); only X_mat and X_list were saved incorrectly in that version.
# This path avoids any need to contact GEO and preserves the original genes.
legacy_dir <- "DSS_3study_GSE35651_GSE89851_GSE186597_moderated_t"
legacy_inputs_file <- file.path(
  legacy_dir,
  "DSS_3study_GSE35651_GSE89851_GSE186597_inputs_moderated_t.RData"
)
corrected_inputs_file <- file.path(
  out_dir,
  "DSS_3study_GSE35651_GSE89851_GSE186597_inputs_coefficients.RData"
)
legacy_csv_files <- file.path(legacy_dir, c(
  "p_mat.csv", "raw_auxiliary_covariates.csv", "raw_moderated_t_covariates.csv"
))

saved_input_file <- if (file.exists(corrected_inputs_file)) {
  corrected_inputs_file
} else if (file.exists(legacy_inputs_file)) {
  legacy_inputs_file
} else NULL

if (!is.null(saved_input_file)) {
  message("Using previously saved primary p-values and raw coefficients: ",
          saved_input_file)
  saved <- new.env(parent = emptyenv())
  loaded_names <- load(saved_input_file, envir = saved)
  required <- c("p_mat", "gene_names", "raw_covars", "raw_t_covars")
  if (!all(required %in% loaded_names)) {
    stop("Saved input file exists but lacks required objects: ",
         paste(setdiff(required, loaded_names), collapse = ", "))
  }
  p_mat <- saved$p_mat
  gene_names <- saved$gene_names
  raw_covars <- saved$raw_covars
  raw_t_covars <- saved$raw_t_covars
  rm(saved)
  # Never reuse saved X_mat/X_list: reconstruct from raw coefficients.
  source_of_inputs <- paste("saved input RData:", saved_input_file)
} else if (all(file.exists(legacy_csv_files))) {
  message("Reusing original exported CSVs; no GEO download necessary")
  p_mat <- as.matrix(read.csv(legacy_csv_files[1], row.names = 1,
                              check.names = FALSE))
  raw_covars <- as.matrix(read.csv(legacy_csv_files[2], row.names = 1,
                                   check.names = FALSE))
  raw_t_covars <- as.matrix(read.csv(legacy_csv_files[3], row.names = 1,
                                     check.names = FALSE))
  gene_names <- rownames(p_mat)
  source_of_inputs <- "original p_mat and raw-covariate CSV files"
} else {
  # No saved legacy inputs available. Reconstruct using official GEO records.
  # GEOquery uses HTTP; if NCBI responds 403, this branch may need a local
  # Series Matrix and matching GPL annotation files.
  source_of_inputs <- "recomputed from GEO"
  # These packages are needed only if we reconstruct from GEO. If cached
  # coefficient inputs exist, loading them does not require network access.
  # Install missing Bioconductor packages on the current R/Bioconductor release.
  for (pkg in c("GEOquery", "limma", "Biobase")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      if (!requireNamespace("BiocManager", quietly = TRUE))
        install.packages("BiocManager", repos = "https://cloud.r-project.org")
      BiocManager::install(pkg, ask = FALSE, update = FALSE)
    }
  }
  
  message("No saved input files available; reconstructing the GEO analyses ...")
  
  read_geo <- function(gse, gpl) {
    # Prefer an already downloaded GEO Series Matrix file. This avoids the
    # remote directory-listing request made by getGEO(gse), which can return 403.
    # Keep AnnotGPL=TRUE: switching annotation sources could change the genes.
    local_files <- list.files(
      cache_dir,
      pattern = paste0("^", gse, ".*_series_matrix\\.txt(\\.gz)?$"),
      full.names = TRUE
    )
    
    call_geo <- function(arguments) {
      # GEOquery 2.81.21+ otherwise returns SummarizedExperiment by default.
      # The analysis below uses Biobase ExpressionSet accessors.
      if ("returnType" %in% names(formals(GEOquery::getGEO))) {
        arguments$returnType <- "ExpressionSet"
      }
      do.call(GEOquery::getGEO, arguments)
    }
    
    if (length(local_files)) {
      message(gse, ": reading local Series Matrix file(s) from ", cache_dir)
      sets <- lapply(local_files, function(f) {
        call_geo(list(filename = f, destdir = cache_dir,
                      AnnotGPL = TRUE, getGPL = TRUE))
      })
    } else {
      message(gse, ": downloading GEO Series Matrix and annotation ...")
      sets <- tryCatch(
        call_geo(list(GEO = gse, GSEMatrix = TRUE, AnnotGPL = TRUE,
                      getGPL = TRUE, destdir = cache_dir)),
        error = function(e) {
          stop(gse, ": GEOquery download failed: ", conditionMessage(e),
               "\nThis is a download/NCBI access failure, not a statistical error.",
               "\nIf you previously ran the original DSS script, retain its",
               " _inputs_moderated_t.RData file in the original output directory",
               " so this revised script can reuse its raw coefficients.",
               "\nOtherwise inspect traceback() to identify the blocked URL",
               " or place the official GEO Series Matrix and matching GPL",
               " annotation files in ", cache_dir, ".",
               call. = FALSE)
        }
      )
    }
    if (!is.list(sets)) sets <- list(sets)
    ann <- vapply(sets, function(z) as.character(Biobase::annotation(z)), "")
    pos <- which(ann == gpl)
    if (length(pos) != 1L) {
      stop(gse, ": expected exactly one ", gpl,
           " series matrix; obtained: ", paste(ann, collapse = ", "))
    }
    x <- sets[[pos]]
    if (anyDuplicated(Biobase::sampleNames(x)))
      stop(gse, ": duplicate GEO sample accessions.")
    x
  }
  
  # Auditable, accession-based group mappings (never rely on sample position).
  assign_groups <- function(gset, gsm_to_group, gse) {
    samples <- Biobase::sampleNames(gset)
    missing <- setdiff(samples, names(gsm_to_group))
    extra <- setdiff(names(gsm_to_group), samples)
    if (length(missing) || length(extra))
      stop(gse, ": GSM mapping mismatch; missing: ",
           paste(missing, collapse = ", "), "; extra: ",
           paste(extra, collapse = ", "))
    group <- unname(gsm_to_group[samples])
    pd <- Biobase::pData(gset)
    audit <- data.frame(GSM = samples,
                        title = as.character(pd[samples, "title"]),
                        group = group, stringsAsFactors = FALSE)
    write.csv(audit, file.path(audit_dir, paste0(gse, "_sample_groups.csv")),
              row.names = FALSE)
    message(gse, " sample groups: ",
            paste(names(table(group)), table(group), sep = "=", collapse = ", "))
    group
  }
  
  # Feature-wise normalization follows the user's original GEO2R scripts.
  normalize_if_needed <- function(ex, gse) {
    qx <- as.numeric(stats::quantile(ex,
                                     probs = c(0, 0.25, 0.5, 0.75, 0.99, 1), na.rm = TRUE))
    need_log <- (qx[5] > 100) || (qx[6] - qx[1] > 50 && qx[2] > 0)
    if (need_log) {
      message(gse, ": applying log2 to positive intensities")
      ex[ex <= 0] <- NA_real_
      ex <- log2(ex)
    } else {
      message(gse, ": processed expression already appears log-scaled")
    }
    ex
  }
  
  # Use a unique, unambiguous gene symbol for each probe.
  # On GPL16570, fall back to its established Bioconductor chip annotation
  # if the GEO-provided symbol field is absent or unusable.
  get_symbols <- function(gset, gse) {
    fd <- Biobase::fData(gset)
    cn <- colnames(fd)
    hits <- grep("^gene[._ -]*symbols?$|^symbols?$", cn,
                 ignore.case = TRUE)
    ans <- rep(NA_character_, nrow(fd))
    if (length(hits)) ans <- as.character(fd[[hits[1L]]])
    ans <- trimws(ans)
    ans[ans %in% c("", "---", "--", "NA", "null", "NULL")] <- NA_character_
    ans[!grepl("^[[:alpha:]][[:alnum:]_.-]*$", ans)] <- NA_character_
    
    # Both GSE89851 and GSE186597 use GPL16570 (Mouse Gene 2.0 ST).
    # GEO's feature table can lack gene symbols; map platform transcript-cluster
    # IDs to gene symbols via the chip's official Bioconductor annotation.
    if (sum(!is.na(ans)) < 1000L &&
        identical(as.character(Biobase::annotation(gset)), "GPL16570")) {
      message(gse, ": using mogene20sttranscriptcluster.db annotation (GPL16570)")
      if (!requireNamespace("mogene20sttranscriptcluster.db", quietly = TRUE)) {
        if (!requireNamespace("BiocManager", quietly = TRUE))
          install.packages("BiocManager", repos = "https://cloud.r-project.org")
        BiocManager::install("mogene20sttranscriptcluster.db",
                             ask = FALSE, update = FALSE)
      }
      if (!requireNamespace("AnnotationDbi", quietly = TRUE))
        stop("AnnotationDbi is required for GPL16570 gene annotation.")
      db <- get("mogene20sttranscriptcluster.db",
                envir = asNamespace("mogene20sttranscriptcluster.db"))
      ids <- as.character(Biobase::featureNames(gset))
      valid_ids <- intersect(unique(ids), AnnotationDbi::keys(db, keytype = "PROBEID"))
      if (length(valid_ids) < 1000L) {
        write.csv(data.frame(feature_id = ids),
                  file.path(audit_dir, paste0(gse, "_feature_ids_audit.csv")),
                  row.names = FALSE)
        stop(gse, ": only ", length(valid_ids),
             " feature IDs matched GPL16570 annotation PROBEIDs; ",
             "inspect ", gse, "_feature_ids_audit.csv. No gene IDs were guessed.")
      }
      mapped <- AnnotationDbi::mapIds(db, keys = valid_ids,
                                      column = "SYMBOL", keytype = "PROBEID",
                                      multiVals = "first")
      ans <- unname(mapped[ids])
      ans <- trimws(as.character(ans))
      ans[!grepl("^[[:alpha:]][[:alnum:]_.-]*$", ans)] <- NA_character_
      write.csv(data.frame(feature_id = ids, gene_symbol = ans),
                file.path(audit_dir, paste0(gse, "_gene_symbol_mapping.csv")),
                row.names = FALSE)
      message(gse, ": ", length(valid_ids), " platform IDs matched; ",
              sum(!is.na(ans)), " with gene symbols")
    }
    if (sum(!is.na(ans)) < 1000L) {
      write.csv(data.frame(feature = Biobase::featureNames(gset), fd),
                file.path(audit_dir, paste0(gse, "_annotation_audit.csv")),
                row.names = FALSE)
      stop(gse, ": fewer than 1000 probes map to unambiguous gene symbols. ",
           "Inspect annotation audit; gene IDs were not guessed.")
    }
    message(gse, ": ", sum(!is.na(ans)), " probes with symbols")
    ans
  }
  
  # No p-value-dependent gene/probe selection: among probes mapping to the same
  # gene, keep the probe with the highest average expression across samples.
  fit_geo <- function(gset, group, contrasts, gse) {
    ex <- normalize_if_needed(Biobase::exprs(gset), gse)
    sym <- get_symbols(gset, gse)
    good <- rowSums(is.finite(ex)) == ncol(ex) & !is.na(sym)
    ex <- ex[good, , drop = FALSE]
    sym <- sym[good]
    if (nrow(ex) < 1000L) stop(gse, ": too few complete annotated probes.")
    
    means <- rowMeans(ex)
    parts <- split(seq_along(sym), sym)
    keep <- vapply(parts, function(ii) ii[which.max(means[ii])], integer(1))
    ex <- ex[unname(keep), , drop = FALSE]
    gene <- names(keep)
    rownames(ex) <- gene
    
    group <- factor(group, levels = unique(group))
    design <- stats::model.matrix(~ 0 + group)
    colnames(design) <- levels(group)
    if (any(table(group) < 2L))
      stop(gse, ": fewer than 2 samples in at least one group.")
    
    cm <- limma::makeContrasts(contrasts = contrasts, levels = design)
    colnames(cm) <- names(contrasts)
    fit <- limma::lmFit(ex, design)
    fit <- limma::eBayes(limma::contrasts.fit(fit, cm), proportion = 0.01)
    
    main_p <- fit$p.value[, 1L]
    names(main_p) <- gene
    auxiliary <- fit$coefficients[, -1L, drop = FALSE]
    auxiliary_t <- fit$t[, -1L, drop = FALSE]  # limma moderated t-statistics
    rownames(auxiliary) <- rownames(auxiliary_t) <- gene
    colnames(auxiliary) <- colnames(auxiliary_t) <- names(contrasts)[-1L]
    message(gse, ": ", length(gene), " distinct genes fitted; ",
            sum(main_p < 0.05, na.rm = TRUE), " nominal p-values < 0.05")
    list(p = main_p, cov = auxiliary, cov_t = auxiliary_t,
         contrast_names = names(contrasts))
  }
  
  # ------------------------ Study 1: GSE35651 -------------------------------
  # Existing definitions, unchanged:
  #   main = WT_UT - WT_DSS
  #   cov  = ATF6bKO_UT - ATF6bKO_DSS, ATF6aKO_UT - ATF6aKO_DSS
  # The uploaded GEO2R assignment is "110022334455" in ascending GSM order.
  g35651 <- read_geo("GSE35651", "GPL7202")
  gsm35651 <- sort(Biobase::sampleNames(g35651))
  if (length(gsm35651) != 12L)
    stop("GSE35651: expected exactly 12 GEO samples; found ", length(gsm35651))
  code35651 <- as.integer(strsplit("110022334455", "")[[1L]])
  levels35651 <- c("WT_UT", "WT_DSS", "ATF6bKO_UT", "ATF6bKO_DSS",
                   "ATF6aKO_UT", "ATF6aKO_DSS")
  map35651 <- setNames(levels35651[code35651 + 1L], gsm35651)
  group35651 <- assign_groups(g35651, map35651, "GSE35651")
  # Check metadata against the encoded GEO2R groups when titles are informative.
  titles35651 <- tolower(as.character(Biobase::pData(g35651)[
    Biobase::sampleNames(g35651), "title"]))
  expected_genotype <- ifelse(grepl("atf6b", titles35651), "ATF6bKO",
                              ifelse(grepl("atf6a", titles35651), "ATF6aKO",
                                     ifelse(grepl("wt|wild", titles35651), "WT", NA_character_)))
  observed_genotype <- sub("_(UT|DSS)$", "", group35651)
  if (any(!is.na(expected_genotype) & expected_genotype != observed_genotype))
    stop("GSE35651: original GEO2R group coding conflicts with sample genotypes. ",
         "See audit/GSE35651_sample_groups.csv")
  r35651 <- fit_geo(g35651, group35651, c(
    DSS_main = "WT_UT - WT_DSS",
    ATF6bKO_DSS_response = "ATF6bKO_UT - ATF6bKO_DSS",
    ATF6aKO_DSS_response = "ATF6aKO_UT - ATF6aKO_DSS"
  ), "GSE35651")
  rm(g35651)
  
  # --------------------- Study 2: GSE89851 ----------------------------
  # GSE89851 is a whole-colon microarray study with five groups (4 samples each).
  # Main WT contrast: healthy saline - DSS/colitis saline.
  # Auxiliary contrasts use DISJOINT animals from the main comparison:
  #  1. Healthy probiotic - colitis probiotic (DSS response under probiotic)
  #  2. Colitis CsA - colitis probiotic (treatment-effect comparison under DSS)
  # This is gene-level limma contrast information, like GSE35651's covariates.
  map89851 <- c(
    setNames(rep("Healthy_None",       4L), paste0("GSM", 2391508:2391511)),
    setNames(rep("Colitis_None",       4L), paste0("GSM", 2391512:2391515)),
    setNames(rep("Healthy_Probiotic",  4L), paste0("GSM", 2391516:2391519)),
    setNames(rep("Colitis_Probiotic",  4L), paste0("GSM", 2391520:2391523)),
    setNames(rep("Colitis_CsA",        4L), paste0("GSM", 2391524:2391527))
  )
  g89851 <- read_geo("GSE89851", "GPL16570")
  group89851 <- assign_groups(g89851, map89851, "GSE89851")
  r89851 <- fit_geo(g89851, group89851, c(
    DSS_main = "Healthy_None - Colitis_None",
    Probiotic_DSS_response = "Healthy_Probiotic - Colitis_Probiotic",
    CsA_vs_Probiotic_under_DSS = "Colitis_CsA - Colitis_Probiotic"
  ), "GSE89851")
  rm(g89851)
  
  # --------------- Study 3: GSE186597 -------------------------
  # Source: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE186597
  # GPL16570; WT and Dok3 knockout, untreated and six days after DSS; n=4 each.
  # Verified GEO GSM accessions (2026-11-13), never assign by sample order:
  #   WT untreated  : GSM5657297 - GSM5657300
  #   Dok3KO untreated: GSM5657301 - GSM5657304
  #   WT DSS        : GSM5657305 - GSM5657308
  #   Dok3KO DSS    : GSM5657309 - GSM5657312
  # Main: WT_UT - WT_DSS
  # Aux : Dok3KO_UT - Dok3KO_DSS (disjoint animals from main contrast).
  # Important: the moderated t-statistics still use pooled empirical-Bayes
  # variance estimation in the same study; sample disjointness is NOT a proof
  # of auxiliary-null-p-value independence.
  map186597 <- c(
    setNames(rep("WT_UT",       4L), paste0("GSM", 5657297:5657300)),
    setNames(rep("Dok3KO_UT",   4L), paste0("GSM", 5657301:5657304)),
    setNames(rep("WT_DSS",      4L), paste0("GSM", 5657305:5657308)),
    setNames(rep("Dok3KO_DSS",  4L), paste0("GSM", 5657309:5657312))
  )
  g186597 <- read_geo("GSE186597", "GPL16570")
  group186597 <- assign_groups(g186597, map186597, "GSE186597")
  # Audit titles against GEO-defined genotype and treatment grouping.
  meta186597 <- Biobase::pData(g186597)
  titles186597 <- tolower(as.character(meta186597[
    Biobase::sampleNames(g186597), "title"]))
  expect_KO <- grepl("dok3|knockout|ko genotype|ko\\b", titles186597, perl = TRUE)
  expect_WT <- grepl("wildtype|wt genotype", titles186597)
  if (any(expect_KO & !grepl("^Dok3KO", group186597)) ||
      any(expect_WT & !grepl("^WT", group186597))) {
    stop("GSE186597 genotype/title mismatch. Inspect sample audit.")
  }
  expect_DSS <- grepl("after dss", titles186597)
  expect_UT <- grepl("before dss", titles186597)
  if (any(expect_DSS & !grepl("_DSS$", group186597)) ||
      any(expect_UT & !grepl("_UT$", group186597))) {
    stop("GSE186597 DSS/title mismatch. Inspect sample audit.")
  }
  r186597 <- fit_geo(g186597, group186597, c(
    DSS_main = "WT_UT - WT_DSS",
    Dok3KO_DSS_response = "Dok3KO_UT - Dok3KO_DSS"
  ), "GSE186597")
  rm(g186597)
  
  # -------------------------- Gene alignment --------------------------------
  # Keep only unique named genes with complete information in all 3 studies.
  study_results <- list(GSE35651 = r35651, GSE89851 = r89851,
                        GSE186597 = r186597)
  gene_names <- Reduce(intersect, lapply(study_results, function(z) names(z$p)))
  valid <- vapply(gene_names, function(g) {
    all(vapply(study_results, function(z) {
      is.finite(z$p[[g]]) &&
        all(is.finite(z$cov[g, , drop = TRUE])) &&
        all(is.finite(z$cov_t[g, , drop = TRUE]))
    }, logical(1)))
  }, logical(1))
  gene_names <- gene_names[valid]
  if (length(gene_names) < 1000L)
    stop("Only ", length(gene_names), " genes shared across 3 studies; ",
         "inspect annotation audits rather than guessing cross-platform mappings.")
  
  p_mat <- sapply(study_results, function(z) z$p[gene_names])
  p_mat <- as.matrix(p_mat)
  rownames(p_mat) <- gene_names
  colnames(p_mat) <- names(study_results)
  
  # ------------ Covariates: estimated mean differences, as in manuscript --------
  # The five auxiliary covariates are limma contrast COEFFICIENTS (fit$coefficients),
  # NOT moderated t-statistics. Each is separately centered and standardized over
  # the SAME set of shared genes appearing as rows of p_mat.
  #
  # Study 1: untreated - DSS, in Atf6b-KO mice and Atf6a-KO mice, respectively.
  # Study 2: healthy probiotic - colitis probiotic; colitis CsA - colitis probiotic.
  # Study 3: untreated - DSS, in Dok3-KO mice.
  # The order of the two Study 1 columns is not substantively important.
  
  raw_covars <- cbind(
    r35651$cov[gene_names, c("ATF6bKO_DSS_response",
                             "ATF6aKO_DSS_response"), drop = FALSE],
    r89851$cov[gene_names, c("Probiotic_DSS_response",
                             "CsA_vs_Probiotic_under_DSS"), drop = FALSE],
    r186597$cov[gene_names, "Dok3KO_DSS_response", drop = FALSE]
  )
  
  # Audit-only: retain corresponding moderated t-statistics, but NEVER use them
  # as the covariates passed to the methods or exported in X_mat / X_list.
  raw_t_covars <- cbind(
    r35651$cov_t[gene_names, c("ATF6bKO_DSS_response",
                               "ATF6aKO_DSS_response"), drop = FALSE],
    r89851$cov_t[gene_names, c("Probiotic_DSS_response",
                               "CsA_vs_Probiotic_under_DSS"), drop = FALSE],
    r186597$cov_t[gene_names, "Dok3KO_DSS_response", drop = FALSE]
  )
  
}

expected_covariates <- c(
  "ATF6bKO_DSS_response", "ATF6aKO_DSS_response",
  "Probiotic_DSS_response", "CsA_vs_Probiotic_under_DSS",
  "Dok3KO_DSS_response"
)
stopifnot(
  identical(colnames(raw_covars), expected_covariates),
  identical(colnames(raw_t_covars), expected_covariates),
  identical(rownames(raw_covars), gene_names),
  identical(rownames(raw_t_covars), gene_names),
  all(is.finite(raw_covars)),
  all(is.finite(raw_t_covars)),
  all(is.finite(p_mat)),
  all(p_mat >= 0 & p_mat <= 1),
  identical(rownames(p_mat), gene_names),
  identical(colnames(p_mat), names(study_results))
)

# Fail explicitly rather than silently report a different number of genes
# from the m = 14,620 stated in the manuscript.
if (nrow(p_mat) != 14620L) {
  stop("Manuscript uses m = 14,620, but preprocessing returned m = ",
       nrow(p_mat), ". Check the GEO annotation and filtering choices.")
}

cov_sds <- apply(raw_covars, 2L, stats::sd)
if (any(!is.finite(cov_sds)) || any(cov_sds < 1e-10)) {
  stop("At least one coefficient covariate is constant or nearly constant: ",
       paste(names(cov_sds)[!is.finite(cov_sds) | cov_sds < 1e-10],
             collapse = ", "))
}

# Single source of truth for ALL methods.
X_mat <- scale(raw_covars)  # m x 5; mean 0 and SAMPLE standard deviation 1
X_list <- list(
  GSE35651  = X_mat[, 1:2, drop = FALSE],
  GSE89851  = X_mat[, 3:4, drop = FALSE],
  GSE186597 = X_mat[, 5, drop = FALSE]
)
IHW_covars <- rowMeans(X_mat)

# Backwards-compatible aliases: these now reflect the COEFFICIENT covariates.
PF_covars <- X_mat
x_mat <- X_mat
X_list_parfilter <- X_list  # exactly the study-specific input used by ParFilter

# Guard against accidentally reintroducing the previous t-statistic version.
stopifnot(
  identical(vapply(X_list, ncol, integer(1)),
            c(GSE35651 = 2L, GSE89851 = 2L, GSE186597 = 1L)),
  identical(names(X_list), colnames(p_mat)),
  identical(dim(X_mat), c(length(gene_names), 5L)),
  identical(rownames(X_mat), gene_names),
  identical(colnames(X_mat), expected_covariates),
  isTRUE(all.equal(unname(X_mat), unname(do.call(cbind, X_list)),
                   tolerance = 0, check.attributes = FALSE)),
  isTRUE(all.equal(colMeans(X_mat), setNames(rep(0, 5L),
                                             colnames(X_mat)),
                   tolerance = 1e-10, check.attributes = FALSE)),
  isTRUE(all.equal(apply(X_mat, 2L, stats::sd), rep(1, 5L),
                   tolerance = 1e-10, check.attributes = FALSE)),
  all(is.finite(X_mat)),
  isTRUE(all.equal(IHW_covars, rowMeans(do.call(cbind, X_list)),
                   tolerance = 0)),
  identical(X_list_parfilter, X_list),
  identical(PF_covars, X_mat),
  identical(x_mat, X_mat)
)

# Save precisely the objects used in the methods below, AFTER construction.
inputs_file <- file.path(
  out_dir, "DSS_3study_GSE35651_GSE89851_GSE186597_inputs_coefficients.RData"
)
save(p_mat, X_list, X_mat, x_mat, X_list_parfilter, PF_covars,
     IHW_covars, gene_names, raw_covars, raw_t_covars, source_of_inputs,
     file = inputs_file)

write.csv(p_mat, file.path(out_dir, "p_mat.csv"))
write.csv(raw_covars, file.path(out_dir, "raw_auxiliary_coefficients.csv"))
write.csv(raw_t_covars, file.path(out_dir, "raw_moderated_t_covariates_AUDIT_ONLY.csv"))
write.csv(PF_covars, file.path(out_dir, "PF_covars.csv"))
write.csv(X_mat, file.path(out_dir, "X_mat.csv"))
write.csv(data.frame(Gene = gene_names, IHW_covariate = IHW_covars),
          file.path(out_dir, "IHW_covariate.csv"), row.names = FALSE)
for (j in seq_along(X_list)) {
  write.csv(X_list[[j]],
            file.path(out_dir, paste0(names(X_list)[j], "_X.csv")))
}

# Verify the saved .RData round-trips to the same analysis inputs.
reloaded <- new.env(parent = emptyenv())
load(inputs_file, envir = reloaded)
stopifnot(
  identical(reloaded$p_mat, p_mat),
  identical(reloaded$X_mat, X_mat),
  identical(reloaded$X_list, X_list),
  identical(reloaded$IHW_covars, IHW_covars),
  identical(reloaded$PF_covars, X_mat),
  identical(reloaded$X_list_parfilter, X_list)
)
rm(reloaded)

cat("\n", strrep("=", 68), "\n", sep = "")
cat("CREATED: p_mat, X_list, X_mat, IHW_covars, and compatible aliases\n")
cat("Auxiliary covariates: standardized limma contrast COEFFICIENTS\n")
cat("p_mat dimensions: ", nrow(p_mat), " genes x ", ncol(p_mat),
    " studies\n", sep = "")
cat("X_list columns: ", paste(vapply(X_list, ncol, integer(1)),
                              collapse = ", "), "\n", sep = "")
cat("X_mat dimensions: ", nrow(X_mat), " x ", ncol(X_mat), "\n", sep = "")
cat("Saved inputs verified against in-memory method inputs.\n")
cat("Input source: ", source_of_inputs, "\n", sep = "")
cat("Inputs saved to: ", inputs_file, "\n", sep = "")
cat(strrep("=", 68), "\n", sep = "")

methods <- c("ParFilter", "BH", "Inflated-AdaFilter-BH",
             "AdaFilter-BH", "CAMT", "AdaPT", "IHW",
             "CoFilter-BH", "No-Covar-ParFilter")

set.seed(1234567)

for(u in 2:(dim(p_mat)[2])){
  print(u)
  q <- 0.05
  K <- u
  m <- nrow(p_mat)
  n <- ncol(p_mat)
  lambda <- 0.5
  eta <- 0.5
  R_05_list <- rep(list(0), length(methods))
  names(R_05_list) <- methods
  
  
  for(method in methods){
    
    if(method == "ParFilter"){
      if(u == n){
        K <- n
        lambda_vec <- rep(0.5,K)
        eta_vec <- rep(1,n)
      }
      if(u < n){
        K <- u
        #lambda_vec <- rep(eta/2,K)
        lambda_vec <- rep(0.5,K)
        eta_vec <- rep(eta,n)
      }
      obj <- ParFilter(P = p_mat, u = u, X_list = X_list,
                       q = q, lambda_vec = lambda_vec,
                       eta_vec = eta_vec)
      R_set <- obj$R_set
      R_05_list[[method]] <- R_set
    }
    
    if(method == "No-Covar-ParFilter"){
      if(u == n){
        K <- n
        lambda_vec <- rep(0.5,K)
        eta_vec <- rep(1,n)
      }
      if(u < n){
        K <- u
        #lambda_vec <- rep(eta/2,K)
        lambda_vec <- rep(0.5,K)
        eta_vec <- rep(eta,n)
      }
      X_list_no_covar <- rep(list(rep(0,m)),n)
      obj <- ParFilter(P = p_mat, u = u, X_list = X_list_no_covar,
                       q = q, lambda_vec = lambda_vec,
                       eta_vec = eta_vec)
      R_set <- obj$R_set
      R_05_list[[method]] <- R_set
    }
    
    if(method == "Inflated-AdaFilter-BH"){
      R_set <- AdaFilter_procedure(p_mat = p_mat, u = u, q = q/sum(1/(1:m)))
      R_05_list[[method]] <- R_set
    }
    
    if(method == "AdaFilter-BH"){
      R_set <- AdaFilter_procedure(p_mat = p_mat, u = u, q = q)
      R_05_list[[method]] <- R_set
    }
    
    if(method == "CoFilter-BH"){ 
      R_set <- CoFilter_procedure(p_mat = p_mat, u = u, q = q)
      R_05_list[[method]] <- R_set
    }
    
    if(method == "Adaptive-CoFilter-BH"){ 
      R_set <- Adaptive_CoFilter_procedure(p_mat = p_mat, u = u, q = q)
      R_05_list[[method]] <- R_set
    }
    
    if(method == "BH"){
      R_set <- BH_procedure(p_mat = p_mat, u = u, q = q)
      R_05_list[[method]] <- R_set
    }
    
    if(method == "CAMT"){
      print(method)
      R_set <-  tryCatch(expr = CAMT_procedure(p_mat = p_mat, u = u, q = q, X_mat = X_mat), error = function(e) numeric(0))
      R_05_list[[method]] <- R_set
    }
    
    if(method == "AdaPT"){
      R_set <- tryCatch(expr = AdaPT_procedure(p_mat = p_mat, X_mat = X_mat, u = u, q = q), error = function(e) numeric(0))
      R_05_list[[method]] <- R_set
    }
    
    if(method == "IHW"){
      R_set <- IHW_procedure(p_mat = p_mat, X_mat = IHW_covars, u = u, q = q)
      R_05_list[[method]] <- R_set
    }
  }
  
  methods_index <- c(1,2,5,7,8,9,10,12,15)
  color_ref <- c("#3b444b", 11, # "AdaFilter-BH", "AdaPT"
                 "#FF5722", # "Adaptive-BH"
                 "#e6d7ff", #Adaptive-CoFilter-BH
                 15, # "BH"
                 "#795548", # "BY"
                 14, #"CAMT",
                 "#DE7E5D", # "CoFilter-BH"
                 13, 12, # "IHW", #"Inflated-AdaFilter-BH"
                 "#673AB7", #"Inflated-ParFilter"
                 "#ae0000", # "No-Covar-ParFilter"
                 "#808000", # "Non-adaptive-ParFilter"
                 16, # "Oracle"
                 "#0006b1") # "ParFilter"
  
  alpha_ref <- c(0.70, 0.70, # "AdaFilter-BH", "AdaPT"
                 0.70, # "Adaptive-BH"
                 0.70, # #Adaptive-CoFilter-BH
                 0.70, # "BH"
                 0.70, # "BY"
                 0.70, #"CAMT"
                 0.70, # CoFilter-BH
                 0.70, 0.70, # "IHW", "Inflated-AdaFilter-BH"
                 0.70, #"Inflated-ParFilter"
                 1, # "No-Covar-ParFilter"
                 0.70, # "Non-adaptive-ParFilter"
                 0.70, # "Oracle"
                 1) # "ParFilter"
  
  color_ref <- color_ref[methods_index]
  alpha_ref <- alpha_ref[methods_index]
  
  R_05_dat <- data.frame(Method = names(R_05_list), Rejections = unlist(lapply(R_05_list, length)))
  R_05_dat$Method <- as.factor(R_05_dat$Method)
  saveRDS(R_05_list, file.path(out_dir, paste0("rejection_sets_u", u, ".rds")))
  write.csv(R_05_dat,
            file.path(out_dir, paste0("rejection_counts_u", u, ".csv")),
            row.names = FALSE)
  # Make the plots
  R_05_plot <- ggplot(R_05_dat, aes(x=Method, y= Rejections, fill=Method )) +  
    geom_bar(stat = "identity" ) +
    theme_bw() +
    scale_fill_manual(values = color_ref ) +
    scale_alpha_manual(values = alpha_ref) +
    theme(legend.position = "none", axis.text.x = element_text(color = "Black",
                                                               size = 8, angle = 45, vjust = 0.5)) +
    #geom_text(aes(label=Rejections), vjust=1.6, color="white",
    #          position = position_dodge(0.9), size=3.5)
    geom_text(aes(label=Rejections), vjust=-0.5, color="black",
              position = position_dodge(0.9), size=3.5)
  
  pdf(file = paste("DSS_Colitis",u,".pdf",sep = ""),
      width = 6, height = 5)
  print(R_05_plot)
  dev.off()
}





reference_PC_p_values <- apply(X = p_mat, MARGIN = 1, FUN = stouffer_fun, u = 3)
names(reference_PC_p_values) <- gene_names

not_PF_R_set <- unique(c(R_05_list$BH,
                         R_05_list$`Inflated-AdaFilter-BH`,
                         R_05_list$`AdaFilter-BH`,
                         R_05_list$CAMT,
                         R_05_list$AdaPT,
                         R_05_list$IHW,
                         R_05_list$`CoFilter-BH`,
                         R_05_list$`No-Covar-ParFilter`))
PF_R_set <- unique(c(R_05_list$ParFilter))

length(sort(reference_PC_p_values[setdiff(PF_R_set,not_PF_R_set)]))
# TOP 20 genes uniquely identified by ParFilter
cbind(sort(reference_PC_p_values[setdiff(PF_R_set,not_PF_R_set)])[1:20])

