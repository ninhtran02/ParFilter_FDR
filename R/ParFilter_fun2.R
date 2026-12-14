library(CAMT)
library(proxy)
#-------------------------------------------------------------------------------
#-------------------------------------------------------------------------------
# PC p-value Combining Functions
#-------------------------------------------------------------------------------
#-------------------------------------------------------------------------------

## Stouffer PC p-value
# For PC replicability u, combine the n-u+1 largest base p-values.
stouffer_fun <- function(p_vec, u){
  # Inputs
  # p_vec: vector of p-values
  # u: replicability
  
  # Return 0 if u = 0
  if(u == 0){
    return(0)
  }
  n <- length(p_vec)
  p_vec_new <- sort(p_vec)[u:n]
  PC_p <- 1 - pnorm(sum(qnorm(1 - p_vec_new))/sqrt(n-u+1))
  return(PC_p)
}

# Combine within groups and then combine groupwise PC p-values (helper).
stouffer_group_fun <- function(p_vec, groups, u_vec){
  K <- length(u_vec)
  gw_PC_p_vec <- rep(NA,K)
  for(k in 1:K){
    gw_PC_p_vec[k] <- stouffer_fun(p_vec = p_vec[groups[[k]]], u = u_vec[k])
  }
  PC_p <- stouffer_fun(p_vec = gw_PC_p_vec, u = K)
  return(PC_p)
}

## Fisher PC p-value
# Alternative PC combining rule (not used by the main ParFilter branch).
fisher_fun <- function(p_vec, u){
  # Inputs
  # p_vec: vector of p-values
  # u: replicability
  
  # Return 0 if u = 0
  if(u == 0){
    return(0)
  }
  n <- length(p_vec)
  p_vec_new <- sort(p_vec)[u:n]
  PC_p <- 1 - pchisq(-2*sum(log(p_vec_new)), df = 2*length(p_vec_new))
  return(PC_p)
}

# Groupwise Fisher-based PC combination.
fisher_group_fun <- function(p_vec, groups, u_vec){
  K <- length(u_vec)
  gw_PC_p_vec <- rep(NA,K)
  for(k in 1:K){
    gw_PC_p_vec[k] <- fisher_fun(p_vec = p_vec[groups[[k]]], u = u_vec[k])
  }
  PC_p <- fisher_fun(p_vec = gw_PC_p_vec, u = K)
  return(PC_p)
}

## Simes PC p-value
# Alternative PC combining rule.
simes_fun <- function(p_vec, u){
  # Inputs
  # p_vec: vector of p-values
  # u: replicability
  
  # Return 0 if u = 0
  if(u == 0){
    return(0)
  }
  n <- length(p_vec)
  p_vec_new <- sort(p_vec)[u:n]
  PC_p <- min(sort(p_vec_new)*length(p_vec_new)/(1:length(p_vec_new)))
  return(PC_p)
}

# Groupwise Simes-based PC combination.
simes_group_fun <- function(p_vec, groups, u_vec){
  K <- length(u_vec)
  gw_PC_p_vec <- rep(NA,K)
  for(k in 1:K){
    gw_PC_p_vec[k] <- simes_fun(p_vec = p_vec[groups[[k]]], u = u_vec[k])
  }
  PC_p <- simes_fun(p_vec = gw_PC_p_vec, u = K)
  return(PC_p)
}


# Logistic function
# Numerically unchanged helper; used by external working-model code.
logistic <- function(z){
  return(exp(z)/(exp(z) + 1))
}

#-------------------------------------------------------------------------------
#-------------------------------------------------------------------------------
# Initial Screen
#-------------------------------------------------------------------------------
#-------------------------------------------------------------------------------
# Returns an m-by-n logical matrix: each column uses its own eta_j.
initial_screen <- function(P, eta_vec = rep(0.5, ncol(P))) {
  sweep(P, MARGIN = 2, STATS = eta_vec, FUN = "<=")
}

#-------------------------------------------------------------------------------
#-------------------------------------------------------------------------------
# Testing Configuration
#-------------------------------------------------------------------------------
#-------------------------------------------------------------------------------
# Ordinary ParFilter: estimate study-specific conditional null probabilities.
# The legacy inflate branch below is retained for compatibility, but the
# ParFilter() dependence path now constructs common groups directly.
weights_for_testing_config <- function(P, X_list, screen_matrix,
                                       inflate = FALSE, u, eta_vec){
  n <- ncol(P)
  m <- nrow(P)
  wftc_mat <- matrix(NA, nrow = m, ncol = n)
  
  if(inflate){
    for(j in 1:n){
      X_study <- cbind(X_list[[j]])
      nc <- ncol(X_study)
      if(nc > 1){
        pca <- prcomp(X_study, center = TRUE, scale. = TRUE)
        z <- pca$x[, 1]   # m x 1 vector (PC1 scores)
        X_list[[j]] <- z
      }
    }
    
    wftc_mat <- do.call(cbind,X_list)
    return(wftc_mat)
  }
  
  Initial_Screen <- rowSums(screen_matrix) < u
  
  #for(j in 1:n){
  #  #training_indices <- !screen_matrix[,j] | Initial_Screen
  #  #training_p_vec <- P[training_indices,j]
  #  #training_covar <- cbind(cbind(X_list[[j]])[training_indices,])
  #  
  #  training_indices <- 1:m
  #  training_p_vec <- P[training_indices,j]
  #  training_covar <- cbind(cbind(X_list[[j]])[training_indices,])
  #  
  #  fit <- fit_nn(
  #    p = training_p_vec,
  #    x = training_covar, cut.off = eta_vec[j])
  #  
  #  pi0_new <- predict_pi0(fit, cbind(X_list[[j]]))
  #  wftc_mat[,j] <- pi0_new
  #  
  #}
  
  return(beta_censor(P = P, X_list = X_list, screen_matrix = screen_matrix, u = u, eta_vec = eta_vec))
  #return(wftc_mat)
  
}

# From study scores to featurewise zigzag groups and u_mat.
# In the dependence branch, this is invoked for only ONE synthetic row
# of across-feature mean covariates, then copied across all features.
groups_list_and_u_mat_maker <- function(wftc_mat,
                                        u,
                                        screen_matrix,
                                        inflate = FALSE){
  
  n <- ncol(screen_matrix)
  m <- nrow(screen_matrix)
  K <- u
  groups_list <- list()
  u_mat <- matrix(1, nrow = m, ncol = K)
  
  for(i in 1:m){
    x_row <- wftc_mat[i,]
    keep <- which(screen_matrix[i,])
    
    order_x_row <- order(x_row[keep])
    rank_x_row <- rank(x_row[keep], ties.method = "first")
    groups_i <- replicate(K, c(), simplify = FALSE)
    ell <- 1
    k <- 1
    dir <- "forwards"
    while(ell <= length(keep)){
      groups_i[[k]] <- c(groups_i[[k]], order_x_row[ell])
      if(dir == "forwards" & k + 1 <= K){
        dir <- "forwards"
        k <- k + 1
      } else if(dir == "forwards" & k == K){
        k <- k 
        dir <- "backwards"
      } else if(dir == "backwards" & k - 1 >= 1){
        k <- k - 1 
        dir <- "backwards"
      } else if(dir == "backwards" & k == 1){
        k <- k 
        dir <- "forwards"
      }
      ell <- ell + 1
    }
    for(k in 1:K){
      groups_i[[k]] <- keep[groups_i[[k]]]
    }
    groups_list[[i]] <- groups_i
  }
  
  output <- list(groups_list = groups_list,
                 u_mat = u_mat)
  return(output)
}



# Vector of group weights maker
# Equal error weights: sum_k w_k = 1.
w_vec_maker <- function(K){
  w_vec <- rep(1,K)/K
  return( w_vec )
}

# Local Stouffer PC p-values for the supplied study groups.
# The caller determines whether P contains raw or screening-adjusted values.
PC_p_mat_maker <- function(P, groups_list, u_mat){
  m <- nrow(P)
  K <- ncol(u_mat)
  PC_p_mat <- matrix(NA,m,K)
  for(k in 1:K){
    for(i in 1:m){
      # Non-candidates may have empty groups; their local p-values are unused.
      if (length(groups_list[[i]][[k]]) == 0L) next
      PC_p_mat[i,k] <- stouffer_fun(p_vec = P[i,groups_list[[i]][[k]]], u = u_mat[i,k])
    }
  }
  return(PC_p_mat)
}

# For group k, select candidates passing PC thresholds in every OTHER group.
# Uses raw p-values for selection, as permitted by the selection conditions.
selection_rule <- function(P, u_mat, w_vec, q, lambda_vec, screen_matrix,
                           groups_list){
  K <- length(w_vec)
  m <- nrow(P)
  selections <- list()
  
  PC_p_mat <- PC_p_mat_maker(P = P, groups_list = groups_list, u_mat = u_mat)
  
  for(k in 1:K){
    S <- 1:m
    for(l in (1:K)[-k] ){
      S <- intersect(S, which(PC_p_mat[,l] <= min(w_vec[l]*q,lambda_vec[l]) )  )
    }
    Initial_Screen <- which(rowSums(screen_matrix) >= u)
    selections[[k]] <- intersect(S,Initial_Screen)
  }
  return(selections)
}

# # Ordinary ParFilter weights, fitted on features outside S_k.
# # Return normalized positive rank-based weights for selected features.
# nu_mat_maker <- function(selections, P, X_list,
#                          u_mat, groups_list, screen_matrix) {
#   
#   K <- length(selections)
#   m <- nrow(P)
#   n <- ncol(P)
#   
#   eps <- 1e-12
#   tol <- 1e-5
#   max_em <- 20L
#   
#   nu_mat <- matrix(1, nrow = m, ncol = K)
#   
#   # --------------------------------------------------
#   # Expected Stouffer score under Beta(1-beta, 1)
#   # --------------------------------------------------
#   
#   
#   mu_beta <- function(beta) {
#     
#     # Handle invalid or boundary estimates
#     if (!is.finite(beta)) return(0)
#     
#     beta <- pmin(pmax(beta, 0), 1 - 1e-6)
#     
#     if (beta < 1e-8) return(0)
#     
#     a <- 1 - beta
#     
#     # --------------------------------------------------
#     # Stable integrand for expected Stouffer score
#     # --------------------------------------------------
#     
#     integrand <- function(z) {
#       
#       log_upper <- pnorm(
#         z, lower.tail = FALSE, log.p = TRUE
#       )
#       
#       log_lower <- pnorm(
#         z, lower.tail = TRUE, log.p = TRUE
#       )
#       
#       # expm1 avoids cancellation when Phi(z) ~ 1
#       result <- exp(a * log_upper) +
#         expm1(a * log_lower)
#       
#       pmax(result, 0)
#     }
#     
#     # --------------------------------------------------
#     # First attempt: adaptive numerical integration
#     # --------------------------------------------------
#     
#     result <- tryCatch(
#       
#       suppressWarnings(
#         integrate(
#           integrand,
#           lower = 0,
#           upper = Inf,
#           rel.tol = 1e-7,
#           subdivisions = 300L
#         )$value
#       ),
#       
#       error = function(e) NA_real_
#     )
#     
#     if (is.finite(result) && result >= 0) {
#       return(result)
#     }
#     
#     # --------------------------------------------------
#     # Safeguard: deterministic midpoint quadrature
#     # --------------------------------------------------
#     
#     upper <- max(12, sqrt(80 / a))
#     
#     N <- 4096L
#     
#     z <- ((seq_len(N) - 0.5) / N) * upper
#     
#     result <- mean(integrand(z)) * upper
#     
#     if (!is.finite(result)) {
#       return(0)
#     }
#     
#     return(max(result, 0))
#   }
#   
#   
#   # --------------------------------------------------
#   # EM fit for one study
#   # --------------------------------------------------
#   
#   fit_one_study <- function(j, training_indices) {
#     
#     X <- as.matrix(X_list[[j]])
#     
#     if (ncol(X) == 0L) {
#       X <- matrix(0, nrow = m, ncol = 1)
#     }
#     
#     storage.mode(X) <- "double"
#     
#     # Standardise covariates using training features
#     mu <- colMeans(
#       X[training_indices, , drop = FALSE]
#     )
#     
#     sig <- apply(
#       X[training_indices, , drop = FALSE],
#       2, sd
#     )
#     
#     varying_X <- any(is.finite(sig) & sig > eps)
#     
#     sig[!is.finite(sig) | sig < eps] <- 1
#     
#     X_scaled <- sweep(
#       sweep(X, 2, mu, "-"),
#       2, sig, "/"
#     )
#     
#     X_train <- X_scaled[
#       training_indices, , drop = FALSE
#     ]
#     
#     p_train <- pmin(
#       pmax(P[training_indices, j], eps),
#       1 - eps
#     )
#     
#     log_p <- log(p_train)
#     
#     # Initial mixture parameters
#     beta <- 0.5
#     pi_train <- rep(0.5, length(training_indices))
#     pi_all <- rep(0.5, m)
#     
#     previous_wts <- NULL
#     
#     for (iter in seq_len(max_em)) {
#       
#       # ----------------------------------------------
#       # E-step: posterior null probabilities
#       # ----------------------------------------------
#       
#       log_alt <- log1p(-beta) - beta * log_p
#       
#       tau <- plogis(
#         qlogis(pi_train) - log_alt
#       )
#       
#       tau <- pmin(pmax(tau, 1e-6), 1 - 1e-6)
#       
#       # ----------------------------------------------
#       # M-step: update pi(x) using neural network
#       # ----------------------------------------------
#       
#       if (!varying_X) {
#         
#         pi_new <- rep(mean(tau), m)
#         
#       } else {
#         
#         args <- list(
#           x = X_train,
#           y = matrix(tau, ncol = 1),
#           size = 5,
#           entropy = TRUE,
#           linout = FALSE,
#           decay = 0,
#           maxit = 200,
#           trace = FALSE,
#           MaxNWts = 10000
#         )
#         
#         # Warm-start the neural network at subsequent
#         # EM iterations.
#         if (!is.null(previous_wts)) {
#           args$Wts <- previous_wts
#         }
#         
#         fit <- tryCatch(
#           do.call(nnet::nnet, args),
#           error = function(e) NULL
#         )
#         
#         if (is.null(fit)) {
#           
#           pi_new <- rep(mean(tau), m)
#           previous_wts <- NULL
#           
#         } else {
#           
#           previous_wts <- fit$wts
#           
#           pi_new <- tryCatch(
#             as.numeric(predict(fit, X_scaled)),
#             error = function(e) rep(mean(tau), m)
#           )
#           
#           if (length(pi_new) != m) {
#             pi_new <- rep(mean(tau), m)
#           }
#           
#           pi_new[!is.finite(pi_new)] <- mean(tau)
#         }
#       }
#       
#       pi_new <- pmin(
#         pmax(pi_new, 1e-6),
#         1 - 1e-6
#       )
#       
#       # ----------------------------------------------
#       # M-step: closed-form beta update
#       # ----------------------------------------------
#       
#       alt_prob <- 1 - tau
#       
#       mean_neg_log_p <- sum(
#         alt_prob * (-log_p)
#       ) / sum(alt_prob)
#       
#       beta_new <- 1 - 1 / mean_neg_log_p
#       
#       beta_new <- pmin(
#         pmax(beta_new, 1e-6),
#         1 - 1e-6
#       )
#       
#       # ----------------------------------------------
#       # Convergence check
#       # ----------------------------------------------
#       
#       difference <- max(
#         abs(beta_new - beta),
#         max(abs(
#           pi_new[training_indices] - pi_train
#         ))
#       )
#       
#       beta <- beta_new
#       pi_all <- pi_new
#       pi_train <- pi_new[training_indices]
#       
#       if (difference < tol) break
#     }
#     
#     # Predicted E[Phi^(-1)(1-p) | x]
#     (1 - pi_all) * mu_beta(beta)
#   }
#   
#   # --------------------------------------------------
#   # Preserve the user's random-number state
#   # --------------------------------------------------
#   
#   had_seed <- exists(
#     ".Random.seed", envir = .GlobalEnv,
#     inherits = FALSE
#   )
#   
#   if (had_seed) {
#     old_seed <- get(".Random.seed", envir = .GlobalEnv)
#   }
#   
#   on.exit({
#     if (had_seed) {
#       assign(".Random.seed", old_seed, envir = .GlobalEnv)
#     } else if (exists(
#       ".Random.seed", envir = .GlobalEnv,
#       inherits = FALSE
#     )) {
#       rm(".Random.seed", envir = .GlobalEnv)
#     }
#   }, add = TRUE)
#   
#   # --------------------------------------------------
#   # Construct local PC weights
#   # --------------------------------------------------
#   
#   for (k in seq_len(K)) {
#     
#     Sk <- selections[[k]]
#     s <- length(Sk)
#     
#     if (s == 0L) next
#     
#     training_indices <- setdiff(seq_len(m), Sk)
#     
#     # Uniform weights if insufficient training data
#     if (length(training_indices) < 3L) next
#     
#     # ----------------------------------------------
#     # Predicted study-specific Stouffer scores
#     # ----------------------------------------------
#     
#     Z_hat <- matrix(
#       NA_real_,
#       nrow = m,
#       ncol = n
#     )
#     
#     for (j in seq_len(n)) {
#       
#       # Fixed initialisation independent of the data
#       set.seed(100000L + 1000L * k + j)
#       
#       Z_hat[, j] <- fit_one_study(
#         j, training_indices
#       )
#     }
#     
#     # ----------------------------------------------
#     # Predicted local PC scores
#     # ----------------------------------------------
#     
#     scores <- numeric(s)
#     
#     for (h in seq_along(Sk)) {
#       
#       i <- Sk[h]
#       
#       G <- groups_list[[i]][[k]]
#       uik <- u_mat[i, k]
#       
#       if (length(G) == 0L ||
#           !is.finite(uik) ||
#           uik < 1 ||
#           uik > length(G)) {
#         stop("Invalid local PC configuration.")
#       }
#       
#       d <- length(G) - uik + 1L
#       
#       # Weakest d predicted study-specific signals
#       z_ordered <- sort(Z_hat[i, G])
#       
#       scores[h] <- sum(
#         z_ordered[seq_len(d)]
#       ) / sqrt(d)
#     }
#     
#     # ----------------------------------------------
#     # Rank-based weights (unchanged)
#     # ----------------------------------------------
#     
#     r <- rank(
#       scores,
#       ties.method = "average"
#     )
#     
#     nu_mat[Sk, k] <- 2 * r / (s + 1)
#   }
#   
#   return(nu_mat)
# }
nu_mat_maker <- function(selections, P, X_list, u_mat, groups_list,
                         screen_matrix, p_cut = 0.05, auc_full = 0.70,
                         se_penalty = 2, min_class = 10L,
                         max_em = 20L, tol = 1e-5, size = 5L,
                         decay = 0, maxit = 200L, seed = 100000L,
                         verbose = FALSE) {
  P <- as.matrix(P)
  m <- nrow(P); n <- ncol(P); K <- length(selections)
  if (!is.numeric(P) || !m || !n || any(!is.finite(P)) ||
      any(P < 0 | P > 1)) stop("P must be a finite numeric p-value matrix.")
  if (length(X_list) != n || length(groups_list) != m ||
      !identical(dim(u_mat), c(m, K))) stop("Incompatible input dimensions.")
  scalar <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x)
  if (!scalar(p_cut) || p_cut <= 0 || p_cut >= 1 ||
      !scalar(auc_full) || auc_full <= 0.5 || auc_full > 1 ||
      !scalar(se_penalty) || se_penalty < 0 ||
      !scalar(min_class) || min_class < 2 || min_class != floor(min_class) ||
      !scalar(max_em) || max_em < 1 || max_em != floor(max_em) ||
      !scalar(tol) || tol <= 0 || !scalar(size) || size < 1 ||
      size != floor(size) || !scalar(decay) || decay < 0 ||
      !scalar(maxit) || maxit < 1 || maxit != floor(maxit) ||
      !scalar(seed) || seed < 0 || seed > .Machine$integer.max)
    stop("Invalid tuning parameter.")
  if (!requireNamespace("nnet", quietly = TRUE))
    stop("Install nnet first: install.packages('nnet')")
  eps <- 1e-12
  clip <- function(x, lo = 1e-6, hi = 1 - 1e-6) pmin(pmax(x, lo), hi)
  X_list <- lapply(X_list, function(X) {
    if (is.null(X)) X <- matrix(numeric(0), m, 0)
    X <- as.matrix(X)
    if (nrow(X) != m || !is.numeric(X) || any(!is.finite(X)))
      stop("Each X_list entry must have m rows and finite numeric columns; encode factors first.")
    X
  })
  selections <- lapply(selections, function(S) {
    if (is.logical(S)) {
      if (length(S) != m || anyNA(S)) stop("Invalid logical selection.")
      S <- which(S)
    }
    if (!length(S)) return(integer(0))
    if (!is.numeric(S) || any(!is.finite(S)) || any(S != floor(S)) ||
        any(S < 1 | S > m) || anyDuplicated(S)) stop("Invalid selection indices.")
    as.integer(S)
  })
  for (k in seq_len(K)) for (i in selections[[k]]) {
    if (length(groups_list[[i]]) < k) stop("Missing local group.")
    G <- groups_list[[i]][[k]]; u <- u_mat[i, k]
    if (!is.numeric(G) || !length(G) || any(!is.finite(G)) ||
        any(G != floor(G)) || any(G < 1 | G > n) || anyDuplicated(G) ||
        !is.finite(u) || u != floor(u) || u < 1 || u > length(G))
      stop("Invalid local PC configuration.")
  }
  had_seed <- exists(".Random.seed", .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", .GlobalEnv)
  on.exit({
    if (had_seed) assign(".Random.seed", old_seed, .GlobalEnv)
    else if (exists(".Random.seed", .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)
  set_seed <- function(k, j = 0L, f = 0L) {
    set.seed(as.integer((as.double(seed) + 100003 * k + 1009 * j + 37 * f) %%
                          .Machine$integer.max))
  }
  mu_beta <- function(beta) {
    a <- 1 - clip(beta, 0, 1 - 1e-6)
    if (a > 1 - 1e-8) return(0)
    fun <- function(z) pmax(0,
                            exp(a * pnorm(z, lower.tail = FALSE, log.p = TRUE)) +
                              expm1(a * pnorm(z, log.p = TRUE)))
    val <- tryCatch(suppressWarnings(integrate(fun, 0, Inf,
                                               rel.tol = 1e-7, subdivisions = 300L)$value), error = function(e) NA_real_)
    if (!is.finite(val) || val < 0) {
      upper <- max(12, sqrt(80 / a))
      val <- mean(fun(((seq_len(4096L) - 0.5) / 4096) * upper)) * upper
    }
    if (!is.finite(val)) stop("Stouffer expectation integration failed.")
    max(0, val)
  }
  # All preprocessing and parameter fitting use train only.
  fit_predict <- function(j, train, target) {
    X <- X_list[[j]]
    sig <- if (ncol(X)) apply(X[train, , drop = FALSE], 2, sd) else numeric(0)
    keep <- which(is.finite(sig) & sig > eps)
    varying <- length(keep) > 0L
    if (varying) {
      mu <- colMeans(X[train, keep, drop = FALSE])
      scale_rows <- function(idx) sweep(sweep(X[idx, keep, drop = FALSE],
                                              2, mu, "-"), 2, sig[keep], "/")
      Xt <- scale_rows(train); Xv <- scale_rows(target)
    }
    lp <- log(clip(P[train, j], eps, 1 - eps))
    beta <- 0.5; pit <- rep(0.5, length(train)); piv <- rep(0.5, length(target))
    wts <- NULL; failed <- FALSE; nonconverged <- FALSE
    for (it in seq_len(max_em)) {
      tau <- clip(plogis(qlogis(pit) - (log1p(-beta) - beta * lp)))
      nt <- rep(mean(tau), length(train)); nv <- rep(mean(tau), length(target))
      if (varying) {
        args <- list(x = Xt, y = matrix(tau, ncol = 1), size = size,
                     entropy = TRUE, linout = FALSE, decay = decay, maxit = maxit,
                     trace = FALSE, MaxNWts = 10000)
        if (!is.null(wts)) args$Wts <- wts
        fit <- tryCatch(do.call(nnet::nnet, args), error = function(e) NULL)
        pred <- if (is.null(fit)) NULL else tryCatch(list(
          t = as.numeric(predict(fit, Xt)), v = as.numeric(predict(fit, Xv))),
          error = function(e) NULL)
        if (is.null(pred) || length(pred$t) != length(train) ||
            length(pred$v) != length(target) ||
            any(!is.finite(c(pred$t, pred$v)))) {
          failed <- TRUE
          break
        }
        nonconverged <- nonconverged || fit$convergence != 0
        nt <- pred$t; nv <- pred$v; wts <- fit$wts
      }
      nt <- clip(nt); nv <- clip(nv)
      bn <- clip(1 - 1 / (sum((1 - tau) * (-lp)) / sum(1 - tau)))
      delta <- max(abs(bn - beta), abs(nt - pit))
      beta <- bn; pit <- nt; piv <- nv
      if (delta < tol) break
    }
    list(score = (1 - piv) * mu_beta(beta), failed = failed,
         nonconverged = nonconverged, varying = varying)
  }
  # Tie-aware AUC and placement-based SE, computed WITHIN each held-out fold.
  # This avoids comparing score scales from two different fitted networks.
  auc_info <- function(score, y) {
    n1 <- sum(y); n0 <- sum(!y)
    if (min(n1, n0) < min_class) return(c(auc = NA, se = NA))
    ra <- rank(score, ties.method = "average")
    v1 <- (ra[y] - rank(score[y], ties.method = "average")) / n0
    v0 <- 1 - (ra[!y] - rank(score[!y], ties.method = "average")) / n1
    c(auc = mean(v1), se = sqrt(var(v1) / n1 + var(v0) / n0))
  }
  nu <- matrix(1, m, K, dimnames = list(rownames(P), names(selections)))
  lambda <- numeric(K); diagnostics <- list()
  for (k in seq_len(K)) {
    S <- selections[[k]]; s <- length(S)
    if (!s) next
    T <- setdiff(seq_len(m), S)
    used <- sort(unique(unlist(lapply(S, function(i) groups_list[[i]][[k]]))))
    strengths <- numeric(n)
    # Random folds are independent of outcomes; same folds across studies.
    set_seed(k)
    fold <- if (length(T)) sample(rep(1:2, length.out = length(T))) else integer(0)
    for (j in used) {
      a <- se <- rep(NA_real_, 2); status <- "insufficient_validation_classes"
      nonconverged <- FALSE
      enough <- length(T) >= 6L && all(vapply(1:2, function(f) {
        yy <- P[T[fold == f], j] <= p_cut
        min(sum(yy), sum(!yy)) >= min_class
      }, logical(1)))
      if (enough) {
        status <- "ok"
        for (f in 1:2) {
          set_seed(k, j, f)
          fit <- fit_predict(j, T[fold != f], T[fold == f])
          nonconverged <- nonconverged || fit$nonconverged
          if (fit$failed) { status <- "fit_failed"; break }
          z <- auc_info(fit$score, P[T[fold == f], j] <= p_cut)
          a[f] <- z["auc"]; se[f] <- z["se"]
        }
      }
      # Mean of fold SEs: do not assume independent fold estimates and divide
      # by sqrt(2). Still a heuristic, not formal cross-fit uncertainty.
      lower <- if (all(is.finite(c(a, se)))) mean(a) - se_penalty * mean(se) else NA_real_
      if (is.finite(lower)) strengths[j] <- clip((lower - 0.5) /
                                                   (auc_full - 0.5), 0, 1)
      diagnostics[[length(diagnostics) + 1L]] <- data.frame(
        group = k, study = j, n_train = length(T), auc_fold1 = a[1],
        auc_fold2 = a[2], se_fold1 = se[1], se_fold2 = se[2],
        penalized_auc = lower, study_lambda = strengths[j], status = status,
        optimizer_limit_reached = nonconverged)
    }
    lambda[k] <- mean(vapply(S, function(i)
      mean(strengths[groups_list[[i]][[k]]]), numeric(1)))
    if (lambda[k] > 0) {
      Z <- matrix(0, s, n); final_failed <- FALSE
      for (j in used) {
        set_seed(k, j, 3L)
        fit <- fit_predict(j, T, S)
        if (fit$failed) { final_failed <- TRUE; break }
        Z[, j] <- fit$score
      }
      if (final_failed) {
        lambda[k] <- 0
        warning(sprintf("Group %d: final fit failed; using uniform weights.", k))
      } else {
        scores <- vapply(seq_along(S), function(h) {
          i <- S[h]; G <- groups_list[[i]][[k]]
          d <- length(G) - u_mat[i, k] + 1L
          sum(sort(Z[h, G])[seq_len(d)]) / sqrt(d)
        }, numeric(1))
        r <- rank(scores, ties.method = "average")
        nu[S, k] <- 1 + lambda[k] * (2 * r / (s + 1) - 1)
      }
    }
    if (verbose) message(sprintf("Group %d: |S|=%d, lambda=%.3f", k, s, lambda[k]))
  }
  attr(nu, "lambda") <- lambda
  attr(nu, "cv_diagnostics") <- if (length(diagnostics))
    do.call(rbind, diagnostics) else data.frame()
  nu
}



# # Local PC weights satisfying Condition 5(b).
# # Implements Appendix A.2 of the ParFilter manuscript.
# nu_mat_maker_dep <- function(selections, P, X_list,
#                              u_mat, groups_list) {
#   
#   m <- nrow(P)
#   n <- ncol(P)
#   K <- length(selections)
#   u <- sum(u_mat[1, ])
#   
#   eps <- 1e-8
#   tol <- 1e-5
#   max_em <- 20L
#   
#   nu_mat <- matrix(1, nrow = m, ncol = K)
#   
#   # Common study groupings are required.
#   common_groups <- groups_list[[1]]
#   
#   stopifnot(
#     length(common_groups) == K,
#     length(X_list) == n,
#     identical(dim(u_mat), c(m, K)),
#     all(rowSums(u_mat) == u),
#     all(vapply(groups_list,
#                function(g) identical(g, common_groups),
#                logical(1)))
#   )
#   
#   # --------------------------------------------------
#   # Expected Stouffer Z under Beta(1-beta, 1)
#   # --------------------------------------------------
#   
#   mu_beta <- function(beta) {
#     
#     # If T ~ Uniform(0,1), then
#     # P = T^(1/(1-beta)) ~ Beta(1-beta,1).
#     # Use log.p=TRUE for numerical stability.
#     
#     integrate(
#       function(t) {
#         t <- pmin(pmax(t, .Machine$double.xmin),
#                   1 - .Machine$double.eps)
#         
#         qnorm(
#           log(t) / (1 - beta),
#           lower.tail = FALSE,
#           log.p = TRUE
#         )
#       },
#       lower = 0,
#       upper = 1,
#       subdivisions = 200L,
#       rel.tol = 1e-7
#     )$value
#   }
#   
#   # --------------------------------------------------
#   # Fit the full beta-mixture model in study j.
#   # All m features are used (Appendix A.3.3).
#   # --------------------------------------------------
#   
#   fit_study <- function(j) {
#     
#     p <- pmin(pmax(P[, j], eps), 1 - eps)
#     X <- as.matrix(X_list[[j]])
#     storage.mode(X) <- "double"
#     
#     stopifnot(nrow(X) == m, all(is.finite(X)))
#     
#     # Standardise nonconstant covariates.
#     if (ncol(X) > 0L) {
#       keep <- apply(X, 2, sd) > 0
#       X <- X[, keep, drop = FALSE]
#       
#       if (ncol(X) > 0L) {
#         X <- scale(X)
#       }
#     }
#     
#     pi_hat <- rep(0.5, m)
#     beta_hat <- 0.5
#     
#     # Deterministic initial neural-network weights.
#     # Warm-start subsequent M-steps.
#     size <- 5L
#     
#     if (ncol(X) > 0L && m >= 3L) {
#       nw <- (ncol(X) + 1L) * size + size + 1L
#       wts <- 0.05 * sin(seq_len(nw))
#     }
#     
#     for (iter in seq_len(max_em)) {
#       
#       # E-step: posterior null probabilities
#       tau <- plogis(
#         qlogis(pi_hat) -
#           log1p(-beta_hat) +
#           beta_hat * log(p)
#       )
#       
#       # M-step: fit conditional null probabilities
#       if (ncol(X) == 0L || m < 3L) {
#         
#         pi_new <- rep(mean(tau), m)
#         
#       } else {
#         
#         fit <- nnet::nnet(
#           x = X,
#           y = tau,
#           size = size,
#           entropy = TRUE,
#           linout = FALSE,
#           decay = 0,
#           maxit = 200,
#           trace = FALSE,
#           Wts = wts,
#           MaxNWts = max(1000L, length(wts) + 1L)
#         )
#         
#         wts <- fit$wts
#         
#         pi_new <- as.numeric(
#           predict(fit, X, type = "raw")
#         )
#       }
#       
#       pi_new <- pmin(pmax(pi_new, eps), 1 - eps)
#       
#       # M-step: beta alternative parameter
#       alt_weight <- 1 - tau
#       
#       numerator <- sum(alt_weight)
#       denominator <- sum(alt_weight * (-log(p)))
#       
#       if (numerator <= eps || denominator <= eps) {
#         beta_new <- eps
#       } else {
#         beta_new <- 1 - numerator / denominator
#         beta_new <- pmin(pmax(beta_new, eps), 1 - eps)
#       }
#       
#       change <- max(
#         abs(beta_new - beta_hat),
#         max(abs(pi_new - pi_hat))
#       )
#       
#       pi_hat <- pi_new
#       beta_hat <- beta_new
#       
#       if (change < tol) break
#     }
#     
#     list(pi_hat = pi_hat, beta_hat = beta_hat)
#   }
#   
#   # --------------------------------------------------
#   # Model-based expected Stouffer Z-scores
#   # --------------------------------------------------
#   
#   z_hat <- matrix(NA_real_, nrow = m, ncol = n)
#   
#   # Fit each needed study once, using all m features.
#   needed <- sort(unique(unlist(
#     lapply(seq_len(K), function(k) {
#       Sk <- selections[[k]]
#       
#       if (length(Sk) == 0L ||
#           all(u - u_mat[Sk, k] <= 0L)) {
#         return(integer(0))
#       }
#       
#       setdiff(seq_len(n), common_groups[[k]])
#     }),
#     use.names = FALSE
#   )))
#   
#   for (j in needed) {
#     
#     fitted <- fit_study(j)
#     
#     # E[Phi^{-1}(1-P_ij) | x_ij]
#     z_hat[, j] <-
#       (1 - fitted$pi_hat) *
#       mu_beta(fitted$beta_hat)
#   }
#   
#   # --------------------------------------------------
#   # Complementary PC p-value predictions and weights
#   # --------------------------------------------------
#   
#   for (k in seq_len(K)) {
#     
#     Sk <- sort(selections[[k]])
#     s <- length(Sk)
#     
#     if (s == 0L) next
#     
#     outside <- setdiff(seq_len(n), common_groups[[k]])
#     
#     # Complementary replicability levels
#     u_other <- u - u_mat[Sk, k]
#     
#     if (all(u_other == 0L)) {
#       nu_mat[Sk, k] <- 1
#       next
#     }
#     
#     # Predicted complementary Stouffer statistics.
#     # Ordering Z decreasingly is equivalent to
#     # ordering the predicted p-values increasingly.
#     z_score <- vapply(seq_len(s), function(h) {
#       
#       r <- u_other[h]
#       
#       if (r == 0L) return(-Inf)
#       
#       z <- sort(
#         z_hat[Sk[h], outside],
#         decreasing = TRUE
#       )
#       
#       sum(z[seq.int(r, length(z))]) /
#         sqrt(length(z) - r + 1)
#       
#     }, numeric(1))
#     
#     # Stouffer complementary PC p-value:
#     # pc_hat = pnorm(z_score, lower.tail = FALSE)
#     #
#     # Rank Z directly to avoid numerical underflow
#     # in extremely small predicted p-values.
#     #
#     # This gives descending ranks of pc_hat.
#     ranks <- rank(z_score, ties.method = "average")
#     
#     nu_mat[Sk, k] <- 2 * ranks / (s + 1)
#   }
#   
#   return(nu_mat)
# }
nu_mat_maker_dep <- function(selections, P, X_list, u_mat, groups_list,
                             p_cut = 0.05, auc_full = 0.70,
                             se_penalty = 2, min_class = 10L,
                             max_em = 20L, tol = 1e-5, size = 5L,
                             decay = 0, maxit = 200L, seed = 100000L,
                             fold_id = NULL, verbose = FALSE) {
  P <- as.matrix(P)
  m <- nrow(P); n <- ncol(P); K <- length(selections)
  if (!K) stop("At least one group is required.")
  if (!is.numeric(P) || !m || !n || any(!is.finite(P)) ||
      any(P < 0 | P > 1)) stop("P must be a finite numeric p-value matrix.")
  if (length(X_list) != n || length(groups_list) != m ||
      !identical(dim(u_mat), c(m, K))) stop("Incompatible input dimensions.")
  scalar <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x)
  if (!scalar(p_cut) || p_cut <= 0 || p_cut >= 1 ||
      !scalar(auc_full) || auc_full <= 0.5 || auc_full > 1 ||
      !scalar(se_penalty) || se_penalty < 0 ||
      !scalar(min_class) || min_class < 2 || min_class != floor(min_class) ||
      !scalar(max_em) || max_em < 1 || max_em != floor(max_em) ||
      !scalar(tol) || tol <= 0 || !scalar(size) || size < 1 ||
      size != floor(size) || !scalar(decay) || decay < 0 ||
      !scalar(maxit) || maxit < 1 || maxit != floor(maxit) ||
      !scalar(seed) || seed < 0 || seed > .Machine$integer.max)
    stop("Invalid tuning parameter.")
  if (!requireNamespace("nnet", quietly = TRUE))
    stop("Install nnet first: install.packages('nnet')")
  eps <- 1e-8
  clip <- function(x, lo = 1e-6, hi = 1 - 1e-6) pmin(pmax(x, lo), hi)
  X_list <- lapply(X_list, function(X) {
    if (is.null(X)) X <- matrix(numeric(0), m, 0)
    X <- as.matrix(X)
    if (nrow(X) != m || !is.numeric(X) || any(!is.finite(X)))
      stop("Each X_list entry must have m rows and finite numeric columns; encode factors first.")
    X
  })
  selections <- lapply(selections, function(S) {
    if (is.logical(S)) {
      if (length(S) != m || anyNA(S)) stop("Invalid logical selection.")
      S <- which(S)
    }
    if (!length(S)) return(integer(0))
    if (!is.numeric(S) || any(!is.finite(S)) || any(S != floor(S)) ||
        any(S < 1 | S > m) || anyDuplicated(S)) stop("Invalid selection indices.")
    as.integer(S)
  })
  common_groups <- groups_list[[1L]]
  if (length(common_groups) != K ||
      !all(vapply(groups_list, function(g) identical(g, common_groups), logical(1))))
    stop("The study groups must be common across all features.")
  for (G in common_groups) {
    if (!is.numeric(G) || !length(G) || any(!is.finite(G)) ||
        any(G != floor(G)) || any(G < 1 | G > n) || anyDuplicated(G))
      stop("Invalid study group.")
  }
  flat <- unlist(common_groups, use.names = FALSE)
  if (length(flat) != n || anyDuplicated(flat) || !setequal(flat, seq_len(n)))
    stop("Common groups must form a partition of all studies.")
  if (!is.numeric(u_mat) || any(!is.finite(u_mat)) ||
      any(u_mat != floor(u_mat)) || any(u_mat < 1))
    stop("Local replicability levels must be positive integers.")
  u <- sum(u_mat[1L, ])
  if (any(rowSums(u_mat) != u) || u > n)
    stop("All rows of u_mat must sum to the same valid replicability level.")
  for (k in seq_len(K)) {
    if (any(u_mat[, k] > length(common_groups[[k]])) ||
        any(u - u_mat[, k] > n - length(common_groups[[k]])))
      stop("Infeasible local or complementary replicability level.")
  }
  if (!is.null(fold_id) && (length(fold_id) != m || anyNA(fold_id) ||
                            !all(fold_id %in% 1:2) || !all(1:2 %in% fold_id)))
    stop("fold_id must have length m, with both labels 1 and 2 present.")
  had_seed <- exists(".Random.seed", .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", .GlobalEnv)
  on.exit({
    if (had_seed) assign(".Random.seed", old_seed, .GlobalEnv)
    else if (exists(".Random.seed", .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)
  set_seed <- function(k, j = 0L, f = 0L) {
    set.seed(as.integer((as.double(seed) + 100003 * k + 1009 * j + 37 * f) %%
                          .Machine$integer.max))
  }
  mu_beta <- function(beta) {
    a <- 1 - clip(beta, 0, 1 - 1e-6)
    if (a > 1 - 1e-8) return(0)
    fun <- function(z) pmax(0,
                            exp(a * pnorm(z, lower.tail = FALSE, log.p = TRUE)) +
                              expm1(a * pnorm(z, log.p = TRUE)))
    val <- tryCatch(suppressWarnings(integrate(fun, 0, Inf,
                                               rel.tol = 1e-7, subdivisions = 300L)$value), error = function(e) NA_real_)
    if (!is.finite(val) || val < 0) {
      upper <- max(12, sqrt(80 / a))
      val <- mean(fun(((seq_len(4096L) - 0.5) / 4096) * upper)) * upper
    }
    if (!is.finite(val)) stop("Stouffer expectation integration failed.")
    max(0, val)
  }
  # All preprocessing and parameter fitting use train only.
  fit_predict <- function(j, train, target) {
    X <- X_list[[j]]
    sig <- if (ncol(X)) apply(X[train, , drop = FALSE], 2, sd) else numeric(0)
    keep <- which(is.finite(sig) & sig > eps)
    varying <- length(keep) > 0L
    if (varying) {
      mu <- colMeans(X[train, keep, drop = FALSE])
      scale_rows <- function(idx) sweep(sweep(X[idx, keep, drop = FALSE],
                                              2, mu, "-"), 2, sig[keep], "/")
      Xt <- scale_rows(train); Xv <- scale_rows(target)
    }
    lp <- log(clip(P[train, j], eps, 1 - eps))
    beta <- 0.5; pit <- rep(0.5, length(train)); piv <- rep(0.5, length(target))
    wts <- if (varying) {
      nw <- (ncol(Xt) + 1L) * size + size + 1L
      0.05 * sin(seq_len(nw))
    } else NULL
    failed <- FALSE; nonconverged <- FALSE
    for (it in seq_len(max_em)) {
      tau <- clip(plogis(qlogis(pit) - (log1p(-beta) - beta * lp)))
      nt <- rep(mean(tau), length(train)); nv <- rep(mean(tau), length(target))
      if (varying) {
        args <- list(x = Xt, y = matrix(tau, ncol = 1), size = size,
                     entropy = TRUE, linout = FALSE, decay = decay, maxit = maxit,
                     trace = FALSE, MaxNWts = max(1000L, length(wts) + 1L))
        if (!is.null(wts)) args$Wts <- wts
        fit <- tryCatch(do.call(nnet::nnet, args), error = function(e) NULL)
        pred <- if (is.null(fit)) NULL else tryCatch(list(
          t = as.numeric(predict(fit, Xt)), v = as.numeric(predict(fit, Xv))),
          error = function(e) NULL)
        if (is.null(pred) || length(pred$t) != length(train) ||
            length(pred$v) != length(target) ||
            any(!is.finite(c(pred$t, pred$v)))) {
          failed <- TRUE
          break
        }
        nonconverged <- nonconverged || fit$convergence != 0
        nt <- pred$t; nv <- pred$v; wts <- fit$wts
      }
      nt <- clip(nt); nv <- clip(nv)
      bn <- clip(1 - 1 / (sum((1 - tau) * (-lp)) / sum(1 - tau)))
      delta <- max(abs(bn - beta), abs(nt - pit))
      beta <- bn; pit <- nt; piv <- nv
      if (delta < tol) break
    }
    list(score = (1 - piv) * mu_beta(beta), failed = failed,
         nonconverged = nonconverged, varying = varying)
  }
  # Tie-aware AUC and placement-based SE, computed WITHIN each held-out fold.
  # This avoids comparing score scales from two different fitted networks.
  auc_info <- function(score, y) {
    n1 <- sum(y); n0 <- sum(!y)
    if (min(n1, n0) < min_class) return(c(auc = NA, se = NA))
    ra <- rank(score, ties.method = "average")
    v1 <- (ra[y] - rank(score[y], ties.method = "average")) / n0
    v0 <- 1 - (ra[!y] - rank(score[!y], ties.method = "average")) / n1
    c(auc = mean(v1), se = sqrt(var(v1) / n1 + var(v0) / n0))
  }
  nu <- matrix(1, m, K, dimnames = list(rownames(P), names(selections)))
  lambda <- numeric(K)
  group_status <- rep("empty_selection", K)
  strengths <- numeric(n)
  diagnostics <- vector("list", n)
  z_hat <- matrix(NA_real_, m, n)
  full_ok <- rep(FALSE, n)
  all_features <- seq_len(m)
  if (is.null(fold_id)) {
    set_seed(0)
    fold_id <- sample(rep(1:2, length.out = m))
  }
  # Each study is evaluated independently, then cached. Never pool AUCs
  # across all studies to determine a group's strength.
  needed <- sort(unique(unlist(lapply(seq_len(K), function(k) {
    S <- selections[[k]]
    if (!length(S) || all(u - u_mat[S, k] == 0L)) return(integer(0))
    setdiff(seq_len(n), common_groups[[k]])
  }), use.names = FALSE)))
  for (j in needed) {
    a <- se <- rep(NA_real_, 2)
    status <- "insufficient_validation_classes"
    nonconverged <- FALSE
    enough <- m >= 6L && all(vapply(1:2, function(f) {
      yy <- P[fold_id == f, j] <= p_cut
      min(sum(yy), sum(!yy)) >= min_class
    }, logical(1)))
    if (enough) {
      status <- "ok"
      for (f in 1:2) {
        fit <- fit_predict(j, which(fold_id != f), which(fold_id == f))
        nonconverged <- nonconverged || fit$nonconverged
        if (fit$failed) { status <- "cv_fit_failed"; break }
        z <- auc_info(fit$score, P[fold_id == f, j] <= p_cut)
        a[f] <- z["auc"]; se[f] <- z["se"]
      }
    }
    # Average fold SEs, without an independence-based sqrt(2) reduction.
    lower <- if (all(is.finite(c(a, se))))
      mean(a) - se_penalty * mean(se) else NA_real_
    if (is.finite(lower)) strengths[j] <- clip(
      (lower - 0.5) / (auc_full - 0.5), 0, 1)
    diagnostics[[j]] <- data.frame(
      study = j, n_train = m, auc_fold1 = a[1], auc_fold2 = a[2],
      se_fold1 = se[1], se_fold2 = se[2], penalized_auc = lower,
      study_lambda = strengths[j], status = status,
      cv_optimizer_limit_reached = nonconverged,
      final_status = "not_needed", final_optimizer_limit_reached = FALSE)
  }
  for (k in seq_len(K)) {
    S <- selections[[k]]; s <- length(S)
    if (!s) next
    outside <- setdiff(seq_len(n), common_groups[[k]])
    u_other <- u - u_mat[S, k]
    if (all(u_other == 0L)) {
      group_status[k] <- "no_complementary_signal_required"
      next
    }
    # Only outside-group diagnostics enter lambda_k.
    lambda[k] <- mean(strengths[outside])
    group_status[k] <- "uniform_from_cv"
    if (lambda[k] > 0) {
      # Fit once per study, on ALL features, preserving the original dep design.
      for (j in outside) {
        if (diagnostics[[j]]$final_status != "not_needed") next
        fit <- fit_predict(j, all_features, all_features)
        diagnostics[[j]]$final_optimizer_limit_reached <- fit$nonconverged
        diagnostics[[j]]$final_status <- if (fit$failed) "fit_failed" else "ok"
        if (!fit$failed) {
          z_hat[, j] <- fit$score
          full_ok[j] <- TRUE
        }
      }
      if (!all(full_ok[outside])) {
        lambda[k] <- 0
        group_status[k] <- "uniform_from_final_fit_failure"
        warning(sprintf("Group %d: outside-study fit failed; using uniform weights.", k))
      } else {
        scores <- vapply(seq_along(S), function(h) {
          r <- u_other[h]
          if (r == 0L) return(-Inf)  # Preserve the supplied ranking convention.
          z <- sort(z_hat[S[h], outside], decreasing = TRUE)
          sum(z[seq.int(r, length(z))]) / sqrt(length(z) - r + 1L)
        }, numeric(1))
        ranks <- rank(scores, ties.method = "average")
        nu[S, k] <- 1 + lambda[k] * (2 * ranks / (s + 1) - 1)
        group_status[k] <- "adaptive_rank_weights"
      }
    }
    if (verbose) message(sprintf("Group %d: |S|=%d, lambda=%.3f", k, s, lambda[k]))
  }
  attr(nu, "lambda") <- lambda
  attr(nu, "group_status") <- group_status
  attr(nu, "study_lambda") <- strengths
  attr(nu, "cv_diagnostics") <- if (length(needed))
    do.call(rbind, diagnostics[needed]) else data.frame()
  attr(nu, "fold_id") <- fold_id
  nu
}


# Adaptive weighted Storey-type leave-one-out estimates.
# Each estimate omits feature i's own local PC p-value.
pi_hat_mat_maker <- function(nu_mat, lambda_vec,selections, adj_PC_p_mat, groups_list,
                             eta_vec){
  K <- length(lambda_vec)
  m <- nrow(nu_mat)
  pi_hat_mat <- matrix(0, nrow = m, ncol = K)
  
  for(k in 1:K){
    Sk <- selections[[k]]
    for(i in 1:length(Sk)){
      ell <- Sk[i]
      Sk_i_omit <- Sk[-i]
      summand <- sum(nu_mat[Sk_i_omit,k]*(adj_PC_p_mat[Sk_i_omit,k] > lambda_vec[k]))
      pi_hat_mat[ell,k] <- (nu_mat[ell,k] + summand)/((1-lambda_vec[k])*length(Sk))
    }
  }
  return(pi_hat_mat)
}

# Candidate rejections passing ALL selected groupwise weighted thresholds.
R_fun <- function(t_vec, adj_PC_p_mat, selections, groups_list, nu_mat, lambda_vec,
                  pi_hat_mat, eta_vec){
  K <- length(lambda_vec)
  m <- nrow(nu_mat)
  
  R_set <- 1:m
  for(k in 1:K){
    PC_p_threshold <- pmin(nu_mat[,k]*t_vec[k]/pi_hat_mat[,k], lambda_vec[k])
    R_k <- intersect(which(adj_PC_p_mat[,k] <= PC_p_threshold),selections[[k]])
    R_set <- intersect(R_set,R_k)
  }
  
  return(R_set)
}

# Monotone FDP fixed-point iteration for the componentwise largest
# feasible threshold vector; interface unchanged.
find_optimal_t_vec <- function(selections, adj_PC_p_mat, groups_list, nu_mat,
                               lambda_vec, pi_hat_mat, q, w_vec,
                               eta_vec) {
  
  K <- length(lambda_vec)
  S_sizes <- lengths(selections)
  
  # No rejections if any selection set is empty
  if (any(S_sizes == 0L)) {
    return(rep(0, K))
  }
  
  # Constants in the estimated FDP constraints
  c_vec <- w_vec * q / S_sizes
  
  # Initial upper bounds for the optimal thresholds
  t_vec <- w_vec * q
  
  repeat {
    
    # Compute the current rejection set
    R_set <- R_fun(
      t_vec = t_vec,
      adj_PC_p_mat = adj_PC_p_mat,
      selections = selections,
      groups_list = groups_list,
      nu_mat = nu_mat,
      lambda_vec = lambda_vec,
      pi_hat_mat = pi_hat_mat,
      eta_vec = eta_vec
    )
    
    # Update thresholds using the estimated FDP constraints
    t_vec_new <- c_vec * max(length(R_set), 1L)
    
    # Stop when the thresholds no longer change
    if (identical(t_vec_new, t_vec)) {
      break
    }
    
    t_vec <- t_vec_new
  }
  
  return(t_vec)
}


####

# Main entry point used by existing HPC scripts.
# inflate = FALSE: ordinary ParFilter.
# inflate = TRUE: arbitrary-dependence Inflated-ParFilter; internally
# enforces eta_j = lambda_k = 1, common covariate-based groupings,
# outside-group weights, and harmonic corrections.
# ARGUMENTS AND RETURN LIST ARE UNCHANGED.
ParFilter <- function(P, u, X_list, 
                      q = 0.05, lambda_vec = rep(0.5,u),
                      inflate = FALSE, 
                      eta_vec = rep(0.5,ncol(P))){
  
  m <- nrow(P)
  n <- ncol(P)
  
  # ARBITRARY-DEPENDENCE MODE (Inflated-ParFilter): the theorem requires
  # no initial screening and non-adaptive weighted null proportions.
  # Override the defaults internally; the function arguments remain unchanged.
  if (inflate) {
    eta_vec <- rep(1, n)
    lambda_vec <- rep(1, u)
  }
  
  # Step 1: identify candidates passing screening in at least u studies.
  # When inflate = TRUE, every feature is a candidate because eta_j = 1.
  screen_matrix <- initial_screen(P = P, eta_vec = eta_vec)
  C <- which(rowSums(screen_matrix) >= u)
  if (length(C) == 0L) {
    return(list(
      R_set = integer(0),
      groups_list = list(),
      Initial_Screen = C
    ))
  }
  
  # Step 2: construct the testing configuration.
  # Ordinary ParFilter fits the censored working model when u < n.
  # Inflated-ParFilter uses covariates only, so it skips that fitting step.
  if (u < n && !inflate) {
    wftc_mat <- weights_for_testing_config(P = P, X_list = X_list,
                                           screen_matrix = screen_matrix,
                                           inflate = inflate, u = u, eta_vec = eta_vec)
  } else {
    wftc_mat <- matrix(data = 1, nrow = m, ncol = n)
  }
  
  if (inflate) {
    # Common partition G_1,...,G_u for ALL features (required under dependence).
    if (u == n) {
      # No imbalance is possible: give each study its own group.
      grps <- as.list(seq_len(n))
    } else {
      # Appendix A.1: univariate covariates, comparable across studies.
      # Smaller across-feature means indicate more promising studies.
      stopifnot(length(X_list) == n)
      xbar <- vapply(seq_len(n), function(j) {
        Xj <- as.matrix(X_list[[j]])
        if (nrow(Xj) != m || ncol(Xj) != 1L) {
          stop("Inflated-ParFilter with u < n requires one covariate per study-feature pair.")
        }
        mean(Xj[, 1])
      }, numeric(1))
      if (any(!is.finite(xbar))) {
        stop("Inflated-ParFilter requires finite study-average covariates.")
      }
      
      # Reuse the EXISTING zigzag routine on one synthetic feature,
      # whose n scores are the n study-average covariates.
      # The routine orders by increasing score and breaks ties by study index.
      grps <- groups_list_and_u_mat_maker(
        wftc_mat = matrix(xbar, nrow = 1),
        u = u,
        screen_matrix = matrix(TRUE, nrow = 1, ncol = n)
      )$groups_list[[1]]
    }
    
    # Repeat the common partition for all m features.
    groups_list <- replicate(m, grps, simplify = FALSE)
    u_mat <- matrix(data = 1, nrow = m, ncol = u)
  } else if(length(unique(c(ncol(P),u)))==1){
    groups_list <- replicate(m, as.list(1:n), simplify = FALSE)
    u_mat <- matrix(data = 1, nrow = m, ncol = u)
  } else {
    groups_list_and_u_mat <- groups_list_and_u_mat_maker(wftc_mat = wftc_mat, 
                                                         u = u, 
                                                         screen_matrix = screen_matrix,
                                                         inflate = inflate)
    u_mat <- groups_list_and_u_mat$u_mat
    groups_list <- groups_list_and_u_mat$groups_list
  }
  
  # Equal group weights w_k = 1/u in either mode.
  w_vec <- w_vec_maker(K = u)
  
  # Step 3: select promising features using UNADJUSTED local PC p-values.
  # The selection rule only uses evidence from the OTHER groups.
  if(inflate){
    # Optional extra harmonic correction H_m during selection, retained
    # to reproduce the original simulation definition of Inflated-ParFilter.
    selections <- selection_rule(P = P, u_mat = u_mat, w_vec = w_vec,
                                 q = q / sum(1 / seq_len(m)), lambda_vec = lambda_vec,
                                 screen_matrix = screen_matrix, 
                                 groups_list = groups_list)
  } else {
    # Ordinary ParFilter: selection at the usual group-specific levels.
    selections <- selection_rule(P = P, u_mat = u_mat, w_vec = w_vec, q = q,
                                 lambda_vec = lambda_vec,
                                 screen_matrix = screen_matrix, 
                                 groups_list = groups_list)
  }
  # If any group selects no features, intersection-based rejection is empty.
  if (any(lengths(selections) == 0L)) {
    return(list(
      R_set = integer(0),
      groups_list = groups_list,
      Initial_Screen = C
    ))
  }
  
  # Step 4: form local weights.
  if(inflate){
    # Condition 5(b): fit the model using only studies OUTSIDE group k.
    nu_mat <- nu_mat_maker_dep(selections = selections, P = P, X_list = X_list,
                               groups_list = groups_list,
                               u_mat = u_mat)
  } else {
    # Condition 5(a): fit using features NOT selected in group k.
    nu_mat <- nu_mat_maker(selections = selections, P = P,
                           X_list = X_list,
                           u_mat = u_mat, groups_list = groups_list, screen_matrix = screen_matrix)
  }
  
  # Step 5: compute TESTING local PC p-values from screened-in base p-values.
  # Under inflated mode eta_j = 1, so adj_P equals P.
  adj_P <- sweep(P, MARGIN = 2, STATS = eta_vec, FUN = "/")
  adj_PC_p_mat <- PC_p_mat_maker(P = adj_P, groups_list = groups_list, u_mat = u_mat)
  
  # Step 6: non-adaptive null proportion for dependence, leave-one-out
  # Storey-type estimates for ordinary adaptive ParFilter.
  if(inflate || all(lambda_vec == 1)){
    # pi_hat = 1 is required under arbitrary dependence.
    pi_hat_mat <- matrix(data = 1, nrow = m, ncol = u)
  } else {
    # Adaptive null proportion estimates from testing local PC p-values.
    pi_hat_mat <- pi_hat_mat_maker(nu_mat = nu_mat,
                                   adj_PC_p_mat = adj_PC_p_mat, lambda_vec = lambda_vec,
                                   selections = selections, eta_vec = eta_vec, 
                                   groups_list = groups_list)
  }
  
  # Step 7: apply the REQUIRED BY-type harmonic correction to the
  # groupwise FDP constraints, with H_|S_k| = sum_{r=1}^{|S_k|} 1/r.
  # Selections are nonempty by the early return above.
  if(inflate){
    for(k in 1:u){
      w_vec[k] <- w_vec[k] / sum(1 / seq_len(length(selections[[k]])))
    }
  }
  
  # Step 8: solve the estimated FDP constraints for optimal thresholds.
  t_vec <- find_optimal_t_vec(selections = selections,
                              adj_PC_p_mat = adj_PC_p_mat, eta_vec = eta_vec,
                              nu_mat = nu_mat, groups_list = groups_list,
                              lambda_vec = lambda_vec,
                              pi_hat_mat = pi_hat_mat, q = q, w_vec = w_vec)
  
  # Step 9: intersect the groupwise rejections.
  rej <- R_fun(t_vec = t_vec, selections = selections, groups_list = groups_list,
               adj_PC_p_mat = adj_PC_p_mat,
               nu_mat = nu_mat, lambda_vec = lambda_vec, pi_hat_mat = pi_hat_mat,
               eta_vec = eta_vec)
  # IMPORTANT: preserve the original names/structure expected by HPC scripts.
  output <- list(R_set = rej, 
                 groups_list = groups_list,
                 Initial_Screen = which(rowSums(screen_matrix) >= u))
  return(output)
}
