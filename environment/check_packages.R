# Run from the repository root. Add --install to install missing packages.
packages <- c("CAMT", "proxy", "nnet", "mvtnorm", "adaFilter", "adaptMT", "IHW",
              "ggplot2", "ggpubr", "latex2exp", "reshape2", "reticulate", "curl",
              "GEOquery", "Biobase", "limma", "AnnotationDbi",
              "hugene10sttranscriptcluster.db", "hgu133plus2.db", "hgu95av2.db",
              "mogene20sttranscriptcluster.db")
missing <- function() packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if ("--install" %in% commandArgs(TRUE) && length(missing())) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager", repos = "https://cloud.r-project.org")
  }
  github_packages <- c(
    CAMT = "jchen1981/CAMT",
    adaFilter = "jingshuw/adaFilter",
    adaptMT = "lihualei71/adaptMT"
  )
  
  pkgs <- missing()
  idx <- pkgs %in% names(github_packages)
  pkgs[idx] <- unname(github_packages[pkgs[idx]])
  
  BiocManager::install(pkgs, ask = FALSE, update = FALSE)
}
versions <- vapply(packages, function(p) {
  if (requireNamespace(p, quietly = TRUE)) as.character(utils::packageVersion(p)) else NA_character_
}, character(1))
print(versions)
dir.create("generated/environment", recursive = TRUE, showWarnings = FALSE)
write.csv(data.frame(package = names(versions), version = unname(versions)),
          "generated/environment/package_versions.csv", row.names = FALSE)
writeLines(capture.output(sessionInfo()), "generated/environment/sessionInfo.txt")
if (length(missing())) stop("Missing packages: ", paste(missing(), collapse = ", "))
