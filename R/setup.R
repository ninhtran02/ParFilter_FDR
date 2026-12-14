# Run analysis scripts from the repository root.
if (!file.exists("R/ParFilter.R") || !file.exists("simulations/competing_methods.R")) {
  stop("Run this script from the ParFilter_FDR repository root.", call. = FALSE)
}
source("R/ParFilter.R")
source("R/beta_censor.R")
source("simulations/competing_methods.R")

# Do not interpret a failed competitor fit as a successful empty rejection set.
run_competitor <- function(expr, method, context = "") {
  tryCatch(expr, error = function(e) {
    stop(sprintf("%s failed (%s): %s", method, context, conditionMessage(e)),
         call. = FALSE)
  })
}

# Output locations for dependence runs include the actual correlation parameter.
dependence_dir <- function(rho) {
  if (!is.finite(rho) || abs(rho) >= 1 || rho == 0) {
    stop("rho must be nonzero and strictly between -1 and 1.")
  }
  file.path(Sys.getenv("PARFILTER_OUTPUT_DIR", "generated"), "dependence", paste0("rho_", rho))
}

read_rho <- function(value = "-0.8") {
  rho <- suppressWarnings(as.numeric(value))
  dependence_dir(rho) # validate
  rho
}
