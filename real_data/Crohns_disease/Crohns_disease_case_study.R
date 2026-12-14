source("R/setup.R")
library(ggplot2)
dir.create("generated/Crohns_disease", recursive = TRUE, showWarnings = FALSE)
setwd("generated/Crohns_disease")

# ============================================================
# GEO META-ANALYSIS: CROHN'S DISEASE VS HEALTHY
#
# Datasets:
#   GSE75214
#   GSE16879
#   GSE6731
#
# P_mat       : primary raw p-values (CD vs Healthy)
# X_mat       : signed auxiliary moderated t-statistics
# X_abs_mat   : absolute auxiliary moderated t-statistics
# X_logFC_mat : auxiliary log-fold changes
# P_aux_mat   : auxiliary raw p-values
#
# Rows    = common genes
# Columns = GEO datasets
#
# Primary and auxiliary models fitted separately.
# No overlap between primary and auxiliary samples.
# ============================================================


# ============================================================
# 0. PACKAGES AND DIRECTORIES
# ============================================================

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

packages <- c(
  "GEOquery", "Biobase", "limma", "AnnotationDbi",
  "hugene10sttranscriptcluster.db", "hgu133plus2.db", "hgu95av2.db"
)
missing_packages <- packages[!vapply(packages, requireNamespace,
                                     quietly = TRUE, FUN.VALUE = logical(1))]
if (length(missing_packages)) {
  message("Installing missing Bioconductor packages: ",
          paste(missing_packages, collapse = ", "))
  BiocManager::install(missing_packages, ask = FALSE, update = FALSE)
}
still_missing <- packages[!vapply(packages, requireNamespace,
                                  quietly = TRUE, FUN.VALUE = logical(1))]
if (length(still_missing)) {
  stop("Missing required R packages: ", paste(still_missing, collapse = ", "),
       "\nInstall with BiocManager::install(c(",
       paste(sprintf("'%s'", still_missing), collapse = ", "), "))")
}

library(GEOquery)
library(limma)

cache_dir <- "GEO_cache"
results_dir <- "GEO_results_3studies"

dir.create(cache_dir, showWarnings = FALSE)
dir.create(results_dir, showWarnings = FALSE)

datasets <- c(
  "GSE75214",
  "GSE16879",
  "GSE6731"
)


# ============================================================
# 1. HELPER FUNCTIONS
# ============================================================

# ------------------------------------------------------------
# Clean gene symbols
# ------------------------------------------------------------

clean_symbol <- function(x) {
  
  vapply(as.character(x), function(z) {
    
    if (is.na(z) || !nzchar(trimws(z))) {
      return(NA_character_)
    }
    
    a <- unique(trimws(
      strsplit(z, "///", fixed = TRUE)[[1]]
    ))
    
    a <- a[
      nzchar(a) &
        !is.na(a) &
        !a %in% c("---", "NA", "null")
    ]
    
    if (length(a) != 1L) {
      return(NA_character_)
    }
    
    a
    
  }, character(1))
}


# ------------------------------------------------------------
# Download GEO expression matrix and metadata (with local cache)
# ------------------------------------------------------------

geo_folder <- function(acc) sub("[0-9]{3}$", "nnn", acc)

valid_geo_gzip <- function(path) {
  if (!file.exists(path)) return(FALSE)
  size <- file.info(path)$size
  if (is.na(size) || size < 1000) return(FALSE)
  bytes <- tryCatch(readBin(path, "raw", n = 2L),
                    error = function(e) raw(0))
  identical(as.integer(bytes), c(31L, 139L))
}

# Download atomically, avoiding caching HTML error pages or partial files.
get_cached_gzip <- function(filename, urls) {
  dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)
  path <- file.path(cache_dir, filename)
  if (valid_geo_gzip(path)) {
    message("Using cached file: ", path)
    return(path)
  }
  if (file.exists(path)) unlink(path)
  
  errors <- character(0)
  old_timeout <- getOption("timeout")
  options(timeout = max(300, old_timeout))
  on.exit(options(timeout = old_timeout), add = TRUE)
  
  for (url in unique(urls)) {
    for (method in c("libcurl", "curl_package")) {
      if (method == "curl_package" &&
          !requireNamespace("curl", quietly = TRUE)) next
      tmp <- paste0(path, ".part")
      if (file.exists(tmp)) unlink(tmp)
      message("Downloading ", filename, " via ", method, "\n  ", url)
      err <- tryCatch({
        if (method == "libcurl") {
          status <- suppressWarnings(utils::download.file(
            url, destfile = tmp, method = "libcurl",
            mode = "wb", quiet = TRUE))
          if (!identical(status, 0L) && status != 0) {
            stop("download.file status = ", status)
          }
        } else {
          curl::curl_download(url, destfile = tmp,
                              handle = curl::new_handle(
                                useragent = "Mozilla/5.0"), quiet = TRUE)
        }
        NULL
      }, error = function(e) conditionMessage(e))
      
      if (is.null(err) && valid_geo_gzip(tmp)) {
        if (!file.rename(tmp, path)) {
          if (!file.copy(tmp, path, overwrite = TRUE)) {
            stop("Cannot write GEO cache file: ", path)
          }
          unlink(tmp)
        }
        return(path)
      }
      if (is.null(err)) err <- "Downloaded file was not valid gzip data"
      errors <- c(errors, paste(method, url, err, sep = " | "))
      if (file.exists(tmp)) unlink(tmp)
    }
  }
  stop("GEO download failed for ", filename,
       "\nLast error: ", tail(errors, 1L),
       "\nIf NCBI blocks R, download manually from: ", urls[1],
       "\nSave the file to: ", normalizePath(path, mustWork = FALSE))
}

get_series <- function(gse) {
  fname <- paste0(gse, "_series_matrix.txt.gz")
  rel <- paste0("geo/series/", geo_folder(gse), "/", gse,
                "/matrix/", fname)
  urls <- c(paste0("https://ftp.ncbi.nlm.nih.gov/", rel),
            paste0("https://www.ncbi.nlm.nih.gov/geo/download/?acc=",
                   gse, "&format=file&file=", fname))
  file <- get_cached_gzip(fname, urls)
  
  # filename=... prevents GEOquery from trying to download the GSE.
  args <- list(filename = file, GSEMatrix = TRUE,
               AnnotGPL = FALSE, getGPL = FALSE)
  if ("returnType" %in% names(formals(GEOquery::getGEO))) {
    args$returnType <- "ExpressionSet"
  }
  z <- tryCatch(do.call(GEOquery::getGEO, args),
                error = function(e) stop(
                  "Cannot parse cached Series Matrix: ", file,
                  "\nOriginal error: ", conditionMessage(e),
                  "\nIf incomplete, delete the cached file and rerun."))
  
  es <- if (inherits(z, "ExpressionSet")) z else {
    if (!is.list(z) || length(z) != 1L) {
      stop(gse, ": expected one GEO Series Matrix platform")
    }
    z[[1L]]
  }
  if (!inherits(es, "ExpressionSet")) {
    stop(gse, ": expected ExpressionSet (check GEOquery version)")
  }
  y <- Biobase::exprs(es)
  pd <- Biobase::pData(es)
  if (!all(colnames(y) %in% rownames(pd))) {
    stop(gse, ": expression sample IDs do not match metadata")
  }
  pd <- pd[colnames(y), , drop = FALSE]
  list(expr = y, pd = pd, gpl = Biobase::annotation(es))
}

# Platform annotation uses ChipDb packages below; no GPL SOFT downloads.


# ------------------------------------------------------------
# Lightweight annotation. Never download *_family.soft.gz.
# Refuse to proceed if a platform is not one of the verified three.
# ------------------------------------------------------------
platform_annotation_package <- c(
  GPL6244 = "hugene10sttranscriptcluster.db",
  GPL570  = "hgu133plus2.db",
  GPL8300 = "hgu95av2.db"
)

probe_to_symbol <- function(probes, gpl) {
  pkg <- unname(platform_annotation_package[gpl])
  if (length(pkg) != 1L || is.na(pkg)) {
    stop("Unrecognised platform ", gpl, ". No GEO platform SOFT downloaded.")
  }
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("Bioconductor annotation package is missing: ", pkg,
         ". Install it with BiocManager::install('", pkg, "').")
  }
  db <- getExportedValue(pkg, pkg)
  if (!"PROBEID" %in% AnnotationDbi::keytypes(db)) {
    stop(gpl, ": ", pkg, " has no PROBEID annotation keytype")
  }
  
  probes <- as.character(probes)
  valid <- intersect(unique(probes), AnnotationDbi::keys(db, keytype = "PROBEID"))
  if (length(valid) < 1000L) {
    stop(gpl, ": only ", length(valid), " probe IDs match ", pkg,
         "; platform annotation may be incompatible")
  }
  
  # For genuinely ambiguous symbols, omit that probe rather than picking
  # an arbitrary symbol. This might yield slightly different gene counts
  # compared with GEO's original platform annotations.
  mapped <- AnnotationDbi::mapIds(
    db, keys = valid, column = "SYMBOL", keytype = "PROBEID",
    multiVals = function(z) {
      z <- unique(as.character(z[!is.na(z) & nzchar(z)]))
      if (length(z) == 1L) z else NA_character_
    }
  )
  ans <- unname(mapped[probes])
  message(gpl, ": mapped ", sum(!is.na(ans)), "/", length(ans),
          " array rows using ", pkg)
  if (sum(!is.na(ans)) < 1000L) {
    stop(gpl, ": fewer than 1000 array rows mapped to unique genes")
  }
  ans
}


# ------------------------------------------------------------
# Convert probes to gene-level expression
# ------------------------------------------------------------

to_gene_matrix <- function(y, gpl) {
  
  symbols <- probe_to_symbol(
    rownames(y),
    gpl
  )
  
  keep <- !is.na(symbols) &
    nzchar(symbols) &
    rowSums(is.finite(y)) == ncol(y)
  
  if (!any(keep)) {
    stop("No probes mapped for ", gpl)
  }
  
  y <- y[keep, , drop = FALSE]
  symbols <- symbols[keep]
  
  limma::avereps(
    y,
    ID = symbols
  )
}


# ------------------------------------------------------------
# Ensure expression is on log2 scale
# ------------------------------------------------------------

normalise_scale <- function(y, gse) {
  
  # GSE16879: GCOS normalized intensities
  if (gse == "GSE16879") {
    return(log2(pmax(y, 1)))
  }
  
  # GSE75214 and GSE6731:
  # Expression assumed already log2 transformed.
  y
}


# ============================================================
# 2. LIMMA MODELS
# ============================================================

# ------------------------------------------------------------
# Unpaired two-group comparison
#
# No-intercept model: ~ 0 + group
# Contrast: D - E
# ------------------------------------------------------------

fit_two_groups <- function(y, D, E, label) {
  
  if (any(D & E)) {
    stop(label, ": overlapping groups.")
  }
  
  selected <- which(D | E)
  
  grp <- factor(
    ifelse(D[selected], "D", "E"),
    levels = c("D", "E")
  )
  
  if (any(table(grp) < 2L)) {
    stop(label, ": fewer than 2 samples per group.")
  }
  
  design <- model.matrix(~ 0 + grp)
  
  colnames(design) <- c("D", "E")
  
  fit <- lmFit(
    y[, selected, drop = FALSE],
    design
  )
  
  contrast <- makeContrasts(
    D - E,
    levels = design
  )
  
  fit <- contrasts.fit(fit, contrast)
  
  fit <- eBayes(fit)
  
  message(
    label,
    ": D = ", sum(D),
    ", E = ", sum(E)
  )
  
  list(
    p = setNames(
      fit$p.value[, 1],
      rownames(y)
    ),
    
    beta = setNames(
      fit$coefficients[, 1],
      rownames(y)
    ),
    
    t = setNames(
      fit$t[, 1],
      rownames(y)
    ),
    
    D_n = sum(D),
    E_n = sum(E)
  )
}


# ------------------------------------------------------------
# Paired two-group comparison
#
# Calculate within-patient D-E differences
# and fit a one-sample moderated t-test.
# ------------------------------------------------------------

fit_paired <- function(y, id, D, E, label) {
  
  if (any(D & E)) {
    stop(label, ": overlapping groups.")
  }
  
  d_idx <- which(D & !is.na(id))
  e_idx <- which(E & !is.na(id))
  
  d_idx <- d_idx[
    !duplicated(id[d_idx])
  ]
  
  e_idx <- e_idx[
    !duplicated(id[e_idx])
  ]
  
  common <- intersect(
    id[d_idx],
    id[e_idx]
  )
  
  if (length(common) < 3L) {
    stop(label, ": fewer than 3 complete pairs.")
  }
  
  d_idx <- d_idx[
    match(common, id[d_idx])
  ]
  
  e_idx <- e_idx[
    match(common, id[e_idx])
  ]
  
  delta <- y[, d_idx, drop = FALSE] -
    y[, e_idx, drop = FALSE]
  
  colnames(delta) <- common
  
  design <- matrix(
    1,
    nrow = length(common),
    ncol = 1,
    dimnames = list(
      common,
      "D_minus_E"
    )
  )
  
  fit <- lmFit(delta, design)
  
  fit <- eBayes(fit)
  
  message(
    label,
    ": ", length(common),
    " complete pairs"
  )
  
  list(
    p = setNames(
      fit$p.value[, 1],
      rownames(y)
    ),
    
    beta = setNames(
      fit$coefficients[, 1],
      rownames(y)
    ),
    
    t = setNames(
      fit$t[, 1],
      rownames(y)
    ),
    
    pairs = length(common)
  )
}


# ------------------------------------------------------------
# Select one sample per patient
# ------------------------------------------------------------

first_per_patient <- function(sel, ids) {
  
  idx <- which(
    sel & !is.na(ids)
  )
  
  idx[!duplicated(ids[idx])]
}


# ============================================================
# 3. ANALYSE EACH GEO DATASET
# ============================================================

analyse_GEO <- function(gse) {
  
  message("\n================================")
  message("Processing ", gse)
  message("================================")
  
  dat <- get_series(gse)
  expected_platforms <- c(GSE75214 = "GPL6244",
                          GSE16879 = "GPL570",
                          GSE6731 = "GPL8300")
  if (!identical(as.character(dat$gpl), unname(expected_platforms[gse]))) {
    stop(gse, ": unexpected GPL ", dat$gpl,
         "; expected ", expected_platforms[gse],
         ". Check the downloaded Series Matrix before continuing.")
  }
  
  y <- normalise_scale(
    dat$expr, gse
  )
  
  pd <- dat$pd
  
  t <- trimws(
    as.character(pd$title)
  )
  
  main_D <- main_E <- aux_D <- aux_E <-
    rep(FALSE, ncol(y))
  
  aux_paired <- FALSE
  
  aux_id <- rep(
    NA_character_,
    ncol(y)
  )
  
  
  # ==========================================================
  # GSE75214
  #
  # Primary:
  #   CD colon vs healthy colon
  #
  # Auxiliary:
  #   Active UC vs inactive UC
  #
  # Unpaired comparisons
  # ==========================================================
  
  if (gse == "GSE75214") {
    
    main_D <- grepl(
      "^CD_colon_",
      t,
      ignore.case = TRUE
    )
    
    main_E <- grepl(
      "^(controle|control)_colon_",
      t,
      ignore.case = TRUE
    )
    
    aux_D <- grepl(
      "^UC_colon_active_",
      t,
      ignore.case = TRUE
    )
    
    aux_E <- grepl(
      "^UC_colon_inactive_",
      t,
      ignore.case = TRUE
    )
  }
  
  
  # ==========================================================
  # GSE16879
  #
  # Primary:
  #   Baseline CD colitis vs healthy colon
  #
  # Auxiliary:
  #   UC after vs before infliximab
  #
  # Paired auxiliary comparison
  # ==========================================================
  
  if (gse == "GSE16879") {
    
    main_D <- grepl(
      "^CDc.*_beforeT$",
      t,
      ignore.case = TRUE
    )
    
    main_E <- grepl(
      "^(C|CO|COL|CL|CTRL|CONTROL|HEALTHY)[_-]?[0-9]+$",
      t,
      ignore.case = TRUE
    )
    
    aux_D <- grepl(
      "^UC.*_afterT$",
      t,
      ignore.case = TRUE
    )
    
    aux_E <- grepl(
      "^UC.*_beforeT$",
      t,
      ignore.case = TRUE
    )
    
    aux_id <- sub(
      "_(beforeT|afterT)$",
      "",
      t,
      ignore.case = TRUE
    )
    
    aux_paired <- TRUE
  }
  
  
  # ==========================================================
  # GSE6731
  #
  # Primary:
  #   Affected CD vs healthy
  #
  # Auxiliary:
  #   Affected UC vs unaffected UC
  #
  # Paired auxiliary comparison
  # ==========================================================
  
  if (gse == "GSE6731") {
    
    cd_aff <- grepl(
      "^CD-[0-9]+-Aff",
      t,
      ignore.case = TRUE
    )
    
    cd_id <- sub(
      "^CD-([0-9]+).*",
      "\\1",
      t,
      ignore.case = TRUE
    )
    
    main_D[
      first_per_patient(cd_aff, cd_id)
    ] <- TRUE
    
    main_E <- grepl(
      "^N[0-9]+",
      t,
      ignore.case = TRUE
    )
    
    aux_D <- grepl(
      "^UC-[0-9]+-Aff",
      t,
      ignore.case = TRUE
    )
    
    aux_E <- grepl(
      "^UC-[0-9]+-un",
      t,
      ignore.case = TRUE
    )
    
    aux_id <- sub(
      "^UC-([0-9]+).*",
      "\\1",
      t,
      ignore.case = TRUE
    )
    
    aux_paired <- TRUE
  }
  
  
  # ==========================================================
  # 4. CHECK SAMPLE GROUPS
  # ==========================================================
  
  pd$primary_group <- ifelse(
    main_D,
    "CD",
    ifelse(main_E, "Healthy", NA_character_)
  )
  
  pd$auxiliary_group <- ifelse(
    aux_D,
    "D",
    ifelse(aux_E, "E", NA_character_)
  )
  
  write.csv(
    pd,
    file = file.path(
      results_dir,
      paste0(gse, "_sample_metadata.csv")
    ),
    row.names = TRUE
  )
  
  message("Primary groups:")
  
  print(table(
    pd$primary_group,
    useNA = "ifany"
  ))
  
  message("Auxiliary groups:")
  
  print(table(
    pd$auxiliary_group,
    useNA = "ifany"
  ))
  
  if (any(main_D & main_E) ||
      any(aux_D & aux_E)) {
    stop(gse, ": overlapping comparison groups.")
  }
  
  if (any((main_D | main_E) &
          (aux_D | aux_E))) {
    stop(gse, ": primary and auxiliary samples overlap.")
  }
  if (sum(main_D) < 2L || sum(main_E) < 2L ||
      sum(aux_D) < 2L || sum(aux_E) < 2L) {
    stop(gse, ": too few samples in one or more groups. ",
         "Inspect ", file.path(results_dir,
                               paste0(gse, "_sample_metadata.csv")))
  }
  
  
  # ==========================================================
  # 5. GENE ANNOTATION
  # ==========================================================
  
  y <- to_gene_matrix(
    y,
    dat$gpl
  )
  
  message(
    "Mapped genes: ", nrow(y)
  )
  
  
  # ==========================================================
  # 6. PRIMARY LIMMA MODEL
  # ==========================================================
  
  primary <- fit_two_groups(
    y,
    main_D,
    main_E,
    paste(gse, "CD - Healthy")
  )
  
  
  # ==========================================================
  # 7. AUXILIARY LIMMA MODEL
  # ==========================================================
  
  if (aux_paired) {
    
    auxiliary <- fit_paired(
      y,
      aux_id,
      aux_D,
      aux_E,
      paste(gse, "Auxiliary")
    )
    
  } else {
    
    auxiliary <- fit_two_groups(
      y,
      aux_D,
      aux_E,
      paste(gse, "Auxiliary")
    )
  }
  
  
  # ==========================================================
  # 8. STORE RESULTS
  # ==========================================================
  
  out <- list(
    
    P = primary$p,
    
    X = auxiliary$t,
    
    X_abs = abs(auxiliary$t),
    
    X_logFC = auxiliary$beta,
    
    P_aux = auxiliary$p,
    
    primary = primary,
    
    auxiliary = auxiliary,
    
    platform = dat$gpl
  )
  
  saveRDS(
    out,
    file = file.path(
      results_dir,
      paste0(gse, "_results.rds")
    )
  )
  
  out
}


# ============================================================
# 9. RUN THREE DATASETS
# ============================================================

results <- setNames(
  lapply(datasets, function(gse) {
    tryCatch(
      analyse_GEO(gse),
      error = function(e) {
        stop("FAILED while processing ", gse, ": ", conditionMessage(e),
             call. = FALSE)
      }
    )
  }),
  datasets
)
gc(verbose = FALSE)


# ============================================================
# 10. FIND COMMON GENES
# ============================================================

common_genes <- Reduce(
  intersect,
  lapply(results, function(z) names(z$P))
)

common_genes <- sort(common_genes)

cat(
  "\nNumber of common genes:",
  length(common_genes),
  "\n"
)

if (length(common_genes) == 0L) {
  stop("No shared gene symbols.")
}


# ============================================================
# 11. CONSTRUCT MATRICES
# ============================================================

make_matrix <- function(field) {
  
  mat <- do.call(
    cbind,
    lapply(results, function(z) {
      z[[field]][common_genes]
    })
  )
  
  rownames(mat) <- common_genes
  colnames(mat) <- datasets
  
  mat
}

# Primary p-values
P_mat <- make_matrix("P")

# Signed auxiliary moderated t-statistics
X_mat <- make_matrix("X")

# Absolute auxiliary moderated t-statistics
X_abs_mat <- make_matrix("X_abs")

# Auxiliary log-fold changes
X_logFC_mat <- make_matrix("X_logFC")

# Auxiliary raw p-values
P_aux_mat <- make_matrix("P_aux")


# ============================================================
# 12. QUALITY CHECKS
# ============================================================

stopifnot(
  ncol(P_mat) == 3L,
  identical(colnames(P_mat), datasets),
  identical(dimnames(P_mat), dimnames(X_mat)),
  identical(dimnames(P_mat), dimnames(X_abs_mat)),
  identical(dimnames(P_mat), dimnames(X_logFC_mat)),
  identical(dimnames(P_mat), dimnames(P_aux_mat)),
  all(is.finite(P_mat)),
  all(P_mat >= 0 & P_mat <= 1),
  all(is.finite(X_mat)),
  all(is.finite(X_abs_mat)),
  all(is.finite(X_logFC_mat)),
  all(is.finite(P_aux_mat)),
  all(P_aux_mat >= 0 & P_aux_mat <= 1)
)

cat("\nDimensions:\n")
print(dim(P_mat))
print(dim(X_mat))

cat("\nPrimary p-values:\n")
print(head(P_mat))

cat("\nAuxiliary moderated t-statistics:\n")
print(head(X_mat))


# ============================================================
# 13. SAVE RESULTS
# ============================================================

save(
  P_mat,
  X_mat,
  X_abs_mat,
  X_logFC_mat,
  P_aux_mat,
  common_genes,
  datasets,
  file = file.path(
    results_dir,
    "CD_meta_analysis_3studies.RData"
  )
)

write.csv(
  P_mat,
  file.path(results_dir, "P_mat.csv")
)

write.csv(
  X_mat,
  file.path(results_dir, "X_mat_moderated_t.csv")
)

write.csv(
  X_abs_mat,
  file.path(results_dir, "X_abs_mat.csv")
)

write.csv(
  X_logFC_mat,
  file.path(results_dir, "X_logFC_mat.csv")
)

write.csv(
  P_aux_mat,
  file.path(results_dir, "P_aux_mat.csv")
)


# ============================================================
# 14. FINAL MATRICES FOR PARFILTER
# ============================================================

p_mat <- P_mat

# Signed moderated t-statistic
x_mat <- X_mat

# Absolute moderated t-statistic
x_abs_mat <- X_abs_mat

# Auxiliary logFC
x_logFC_mat <- X_logFC_mat

# Auxiliary p-values
p_aux_mat <- P_aux_mat

stopifnot(
  identical(dimnames(p_mat), dimnames(x_mat))
)

cat("\nFinal matrices for ParFilter:\n")

print(dim(p_mat))
print(dim(x_mat))

print(colnames(p_mat))


# ============================================================
# 15. OPTIONAL: SAVE PARFILTER INPUTS
# ============================================================

save(
  p_mat,
  x_mat,
  x_abs_mat,
  x_logFC_mat,
  p_aux_mat,
  file = file.path(
    results_dir,
    "ParFilter_inputs.RData"
  )
)


# ============================================================
# 16. COVARIATE LISTS FOR PARFILTER
# ============================================================
# IMPORTANT: This file only PREPARES p-values and covariates.
# It does not run ParFilter or comparison procedures, which are
# defined in your separate analysis code.

X_list_aux <- setNames(lapply(seq_len(ncol(X_mat)), function(j) {
  as.numeric(X_mat[, j])
}), colnames(X_mat))
X_list_none <- setNames(rep(list(rep(0, nrow(P_mat))), ncol(P_mat)),
                        colnames(P_mat))

# Use this in your separate analysis script:
#   X_list <- X_list_aux    # with auxiliary moderated-t covariates
#   X_list <- X_list_none   # no auxiliary covariates
X_list <- X_list_aux

stopifnot(
  ncol(p_mat) == 3L,
  identical(names(X_list_aux), colnames(p_mat)),
  all(vapply(X_list_aux, length, integer(1)) == nrow(p_mat))
)

save(p_mat, x_mat, x_abs_mat, x_logFC_mat, p_aux_mat,
     X_list_aux, X_list_none, X_list,
     file = file.path(results_dir, "ParFilter_inputs_with_X_lists.RData"))

message("\nSUCCESS: data preparation completed. Matrix dimensions: ",
        nrow(p_mat), " genes x ", ncol(p_mat), " studies.")
message("Auxiliary covariates retained in x_mat, X_mat and X_list_aux.")



##



# All-zero covariates for the reported analysis.

X_mat <- cbind(rep(0,dim(p_mat)[1]))
X_list <- list(X_mat,
               X_mat,
               X_mat)


n <- dim(p_mat)[2]
eta <- 0.5
methods <- c("BH", "Inflated-AdaFilter-BH", "AdaFilter-BH", "CAMT",
             "AdaPT", "IHW", "CoFilter-BH", "No-Covar-ParFilter")
if (nrow(p_mat) != 8161L) warning("Expected 8,161 common genes; check annotation versions.")
set.seed(1234568)

for(u in 2:n){
  print(u)
  q <- 0.05
  K <- u
  m <- nrow(p_mat)
  n <- ncol(p_mat)
  lambda <- 0.5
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
      R_set <-  run_competitor(CAMT_procedure(p_mat = p_mat, u = u, q = q, X_mat = X_mat), method, paste("replicability level", u))
      R_05_list[[method]] <- R_set
    }
    
    if(method == "AdaPT"){
      R_set <- AdaPT_procedure(p_mat = p_mat, X_mat = X_mat, u = u, q = q)
      R_05_list[[method]] <- R_set
    }
    
    if(method == "IHW"){
      IHW_covars <- rowMeans(X_mat)
      R_set <- IHW_procedure(p_mat = p_mat, X_mat = IHW_covars, u = u, q = q)
      R_05_list[[method]] <- R_set
    }
  }
  
  methods_index <- c(1,2,5,7,8,9,10,12)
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
  saveRDS(R_05_list, file.path(results_dir, paste0("rejection_sets_u", u, ".rds")))
  write.csv(R_05_dat, file.path(results_dir, paste0("rejection_counts_u", u, ".csv")), row.names = FALSE)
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
  
  pdf(file = paste("CD_",u,".pdf",sep = ""),
      width = 6, height = 5)
  print(R_05_plot)
  dev.off()
}

union_rejections_not_NCPF <- c(R_05_list$BH,
                               R_05_list$`Inflated-AdaFilter-BH`,
                               R_05_list$`AdaFilter-BH`,
                               R_05_list$CAMT,
                               R_05_list$AdaPT,
                               R_05_list$IHW,
                               R_05_list$`CoFilter-BH`)
union_rejections_not_NCPF <- unique(union_rejections_not_NCPF)

unique_NCPF_rejections <- setdiff(R_05_list$`No-Covar-ParFilter`,union_rejections_not_NCPF)
#rownames(p_mat)[unique_NCPF_rejections]

PC_p_vec <- apply(p_mat, MARGIN = 1, FUN = stouffer_fun, u = 3)
sort(PC_p_vec[unique_NCPF_rejections])
