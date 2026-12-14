# AdaFilter 
AdaFilter_procedure <- function(p_mat, u, q){
  AF_rej <- which(adaFilter::adaFilter(p.matrix = p_mat, r = u, type.I.err = "FDR", alpha = q)$decision == 1)
  return(AF_rej)
}

# BH procedure
BH_procedure <- function(p_mat, u, q, method = "Stouffer"){
  
  if(method == "Stouffer"){
    p_values <- apply(X = p_mat, MARGIN = 1, FUN = stouffer_fun, u = u)
  }
  if(method == "Fisher"){
    p_values <- apply(X = p_mat, MARGIN = 1, FUN = fisher_fun, u = u)
  }
  if(method == "Simes"){
    p_values <- apply(X = p_mat, MARGIN = 1, FUN = simes_fun, u = u)
  }
  
  R_set <- which(p.adjust(p = p_values, method = "BH") <= q)
  
  return(R_set)
}

# CoFilter
CoFilter_procedure <- function(p_mat, u, q, tau = 0.10){
  
  p_values <- apply(X = p_mat, MARGIN = 1, FUN = fisher_fun, u = u)
  
  S <- which(p_values <= tau)
  if(length(S) == 0){
    return(c())
  }
  
  adj_p_values <- p_values[S]/tau
  
  R_res <- which(p.adjust(p = adj_p_values, method = "BH") <= q)
  
  R_set <- S[R_res]
  
  return(R_set)
}

Adaptive_CoFilter_procedure <- function(p_mat, u, q, tau = 0.10){
  
  p_values <- apply(X = p_mat, MARGIN = 1, FUN = fisher_fun, u = u)
  
  S <- which(p_values <= tau)
  if(length(S) == 0){
    return(c())
  }
  
  
  adj_p_values <- p_values[S]/tau
  
  pi_0 <- (1 + sum(adj_p_values > 0.5))/((1 - 0.5)*length(S))
  
  R_res <- which(p.adjust(p = adj_p_values, method = "BH") <= q/pi_0)
  
  R_set <- S[R_res]
  
  return(R_set)
}

# Adaptive-BH procedure
Adaptive_BH_procedure <- function(p_mat, u, q, method = "Stouffer"){
  
  if(method == "Stouffer"){
    p_values <- apply(X = p_mat, MARGIN = 1, FUN = stouffer_fun, u = u)
  }
  if(method == "Fisher"){
    p_values <- apply(X = p_mat, MARGIN = 1, FUN = fisher_fun, u = u)
  }
  if(method == "Simes"){
    p_values <- apply(X = p_mat, MARGIN = 1, FUN = simes_fun, u = u)
  }
  
  lambda <- 0.5
  m <- length(p_values)
  pi_hat <- (1 + sum(p_values > lambda))/(m*(1-lambda))
  rej.index <- max(which(sort(p_values) < (1:m)*q/(m * pi_hat)))
  if(length(rej.index) == 0){
    return(rej.index)
  }
  R_set <- which(p_values <= sort(p_values)[rej.index])
  return(R_set)
}

# CAMT procedure
CAMT_procedure <- function(p_mat, X_mat, u, q, method = "Stouffer"){
  
  if(method == "Stouffer"){
    p_values <- apply(X = p_mat, MARGIN = 1, FUN = stouffer_fun, u = u)
  }
  if(method == "Fisher"){
    p_values <- apply(X = p_mat, MARGIN = 1, FUN = fisher_fun, u = u)
  }
  if(method == "Simes"){
    p_values <- apply(X = p_mat, MARGIN = 1, FUN = simes_fun, u = u)
  }
  
  R_set <- which(CAMT::camt.fdr(pvals = p_values, pi0.var = X_mat, f1.var = X_mat)$fdr <= q)
  
  return(R_set)
}

# AdaPT procedure
AdaPT_procedure <- function(p_mat, X_mat, u, q, method = "Stouffer"){
  
  if(method == "Stouffer"){
    p_values <- apply(X = p_mat, MARGIN = 1, FUN = stouffer_fun, u = u)
  }
  if(method == "Fisher"){
    p_values <- apply(X = p_mat, MARGIN = 1, FUN = fisher_fun, u = u)
  }
  if(method == "Simes"){
    p_values <- apply(X = p_mat, MARGIN = 1, FUN = simes_fun, u = u)
  }
  
  n.covariates <- ncol(cbind(X_mat))
  x <- as.data.frame(X_mat)
  names(x) <- paste0("x", 1:n.covariates)
  res <- adaptMT::adapt_glm(x = x, pvals = p_values,
                            pi_formulas = paste0("x", 1:n.covariates),
                            mu_formulas = paste0("x", 1:n.covariates), 
                            verbose = list(print = FALSE, fit = FALSE, ms = FALSE), alphas = q)
  
  R_set <- as.numeric(res$rejs)
  
  return(R_set)
}

IHW_procedure <- function(p_mat, X_mat, u, q, method = "Stouffer"){
  
  if(method == "Stouffer"){
    p_values <- apply(X = p_mat, MARGIN = 1, FUN = stouffer_fun, u = u)
  }
  if(method == "Fisher"){
    p_values <- apply(X = p_mat, MARGIN = 1, FUN = fisher_fun, u = u)
  }
  if(method == "Simes"){
    p_values <- apply(X = p_mat, MARGIN = 1, FUN = simes_fun, u = u)
  }
  
  ihwRes <- IHW::ihw(p_values ~ X_mat, alpha = q)
  R_set <- which(IHW::adj_pvalues(ihwRes) <= q)
  return(R_set)
}

#repfdr_procedure <- function(z_mat, u, q){
#  
#  input.to.repfdr3 <- repfdr::ztobins(zmat = z_mat, n.association.status = 2)
#  pbz <- input.to.repfdr3$pdf.binned.z
#  bz <- input.to.repfdr3$binned.z.mat
#  H <- repfdr::hconfigs(n, n.association.status = 2, studies.names = NULL)
#  
#  output.rep <- repfdr::repfdr(pbz, bz, non.null = "user.defined", non.null.rows = which(rowSums(H) >= u))
#  BayesFdr.rep <- output.rep$mat[,"Fdr"]
#  Rej <- (BayesFdr.rep <= q)
#  R_set <- which(Rej)
#  return(R_set)
#}

p_to_z <- function(p_mat, eps = .Machine$double.xmin) {
  p_mat <- as.matrix(p_mat)
  
  # Keep p-values in a valid finite range
  p_mat <- pmin(pmax(p_mat, eps), 1)
  
  # Equivalent to qnorm(1 - p/2), but numerically stable
  qnorm(p_mat / 2, lower.tail = FALSE)
}


Z_to_cpch <- function(Z, u, N = 10000,
                      method = c("Fisher", "Simes")) {
  
  method <- match.arg(method)
  
  Z <- as.matrix(Z)
  n <- ncol(Z)
  
  if (u < 2 || u > n)
    stop("u must satisfy 2 <= u <= n.")
  
  f <- switch(
    method,
    Fisher = f_fisher,
    Simes  = f_simes
  )
  
  as.numeric(
    cpch(
      T = Z,
      m = as.integer(n),
      r = as.integer(u),
      f = f,
      N = as.integer(N)
    )
  )
}

####


# ParFilter with K groups for maximum replicability (u = n).
# Compatible with the current ParFilter implementation.
#
# inflate = FALSE: ordinary ParFilter.
# inflate = TRUE: arbitrary-dependence Inflated-ParFilter.
#
# ARGUMENT ORDER AND RETURN LIST ARE PRESERVED.

ParFilterK <- function(P, u, X_list,
                       q = 0.05, lambda_vec = rep(0.5, u),
                       inflate = FALSE,
                       eta_vec = rep(0.5, ncol(P)), K) {
  
  m <- nrow(P)
  n <- ncol(P)
  
  # --------------------------------------------------
  # Validate maximum-replicability configuration
  # --------------------------------------------------
  
  if (u != n) {
    stop("ParFilterK is intended for maximum replicability (u = n).")
  }
  
  if (missing(K) || length(K) != 1L ||
      !is.numeric(K) || !is.finite(K) ||
      K < 1 || K > n || K != as.integer(K)) {
    stop("K must be an integer between 1 and n.")
  }
  
  K <- as.integer(K)
  
  if (length(X_list) != n) {
    stop("X_list must contain one entry per study.")
  }
  
  # --------------------------------------------------
  # Arbitrary-dependence restrictions
  # --------------------------------------------------
  
  if (inflate) {
    
    # Theorem 4.2: no screening, no adaptive pi_hat.
    eta_vec <- rep(1, n)
    lambda_vec <- rep(1, K)
    
  } else {
    
    # The original signature defaults to length u.
    # Convert the default (or a common tuning value)
    # to the required length K.
    
    if (missing(lambda_vec)) {
      
      lambda_vec <- rep(0.5, K)
      
    } else if (length(lambda_vec) == 1L) {
      
      lambda_vec <- rep(lambda_vec, K)
      
    } else if (length(lambda_vec) == K) {
      
      # Already the correct length.
      
    } else if (length(lambda_vec) == u &&
               all(lambda_vec == lambda_vec[1])) {
      
      lambda_vec <- rep(lambda_vec[1], K)
      
    } else {
      
      stop("lambda_vec must have length K or be a common value.")
    }
  }
  
  stopifnot(
    length(eta_vec) == n,
    all(is.finite(eta_vec)),
    all(eta_vec > 0 & eta_vec <= 1),
    length(lambda_vec) == K,
    all(is.finite(lambda_vec)),
    all(lambda_vec > 0 & lambda_vec <= 1)
  )
  
  # --------------------------------------------------
  # Step 1: Initial screening
  # --------------------------------------------------
  
  screen_matrix <- initial_screen(
    P = P,
    eta_vec = eta_vec
  )
  
  C <- which(rowSums(screen_matrix) >= u)
  
  # --------------------------------------------------
  # Step 2: Testing configuration with K groups
  #
  # Example F.1:
  # G_k = {j : ((j - 1) %% K) + 1 == k}
  # u_ik = |G_k|
  # w_k = 1/K
  # --------------------------------------------------
  
  group_key <- ((seq_len(n) - 1L) %% K) + 1L
  
  common_groups <- lapply(seq_len(K), function(k) {
    which(group_key == k)
  })
  
  # Identical groups for all features.
  groups_list <- replicate(
    m, common_groups, simplify = FALSE
  )
  
  # Each local hypothesis requires maximum replicability
  # within its group.
  u_vec <- lengths(common_groups)
  
  u_mat <- matrix(
    rep(u_vec, each = m),
    nrow = m,
    ncol = K
  )
  
  w_vec <- w_vec_maker(K = K)
  
  # No prospective features: no rejections.
  if (length(C) == 0L) {
    return(list(
      R_set = integer(0),
      groups_list = groups_list,
      Initial_Screen = C,
      u_mat = u_mat
    ))
  }
  
  # --------------------------------------------------
  # Step 3: Selection using unadjusted local PC p-values
  # --------------------------------------------------
  
  if (K == 1L) {
    
    # With one group, no other-group filtering is possible.
    selections <- list(C)
    
  } else if (inflate) {
    
    # Preserve the additional H_m correction used by
    # the current Inflated-ParFilter simulations.
    
    H_m <- sum(1 / seq_len(m))
    
    selections <- selection_rule(
      P = P,
      u_mat = u_mat,
      w_vec = w_vec,
      q = q / H_m,
      lambda_vec = lambda_vec,
      screen_matrix = screen_matrix,
      groups_list = groups_list
    )
    
  } else {
    
    selections <- selection_rule(
      P = P,
      u_mat = u_mat,
      w_vec = w_vec,
      q = q,
      lambda_vec = lambda_vec,
      screen_matrix = screen_matrix,
      groups_list = groups_list
    )
  }
  
  if (length(selections) != K) {
    stop("selection_rule returned an incorrect number of groups.")
  }
  
  # Intersection-based rejection is empty if any
  # group has no selected features.
  if (any(lengths(selections) == 0L)) {
    
    return(list(
      R_set = integer(0),
      groups_list = groups_list,
      Initial_Screen = C,
      u_mat = u_mat
    ))
  }
  
  # --------------------------------------------------
  # Step 4: Local PC weights
  # --------------------------------------------------
  
  if (inflate) {
    
    # Condition 5(b):
    # only outside-group p-values enter the weights.
    nu_mat <- nu_mat_maker_dep(
      selections = selections,
      P = P,
      X_list = X_list,
      groups_list = groups_list,
      u_mat = u_mat
    )
    
  } else {
    
    # Condition 5(a):
    # train using features outside S_k.
    nu_mat <- nu_mat_maker(
      selections = selections,
      P = P,
      X_list = X_list,
      u_mat = u_mat,
      groups_list = groups_list,
      screen_matrix = screen_matrix
    )
  }
  
  # --------------------------------------------------
  # Step 5: Testing local PC p-values
  # --------------------------------------------------
  
  # Rescale studywise, i.e. divide COLUMN j by eta_j.
  adj_P <- sweep(
    P,
    MARGIN = 2,
    STATS = eta_vec,
    FUN = "/"
  )
  
  adj_PC_p_mat <- PC_p_mat_maker(
    P = adj_P,
    groups_list = groups_list,
    u_mat = u_mat
  )
  
  # --------------------------------------------------
  # Step 6: Weighted null proportion estimators
  # --------------------------------------------------
  
  if (inflate || all(lambda_vec == 1)) {
    
    pi_hat_mat <- matrix(
      1, nrow = m, ncol = K
    )
    
  } else {
    
    pi_hat_mat <- pi_hat_mat_maker(
      nu_mat = nu_mat,
      adj_PC_p_mat = adj_PC_p_mat,
      lambda_vec = lambda_vec,
      selections = selections,
      eta_vec = eta_vec,
      groups_list = groups_list
    )
  }
  
  # --------------------------------------------------
  # Step 7: Harmonic corrections under dependence
  # --------------------------------------------------
  
  if (inflate) {
    
    for (k in seq_len(K)) {
      
      H_Sk <- sum(
        1 / seq_len(length(selections[[k]]))
      )
      
      w_vec[k] <- w_vec[k] / H_Sk
    }
  }
  
  # --------------------------------------------------
  # Step 8: Optimal rejection thresholds
  # --------------------------------------------------
  
  t_vec <- find_optimal_t_vec(
    selections = selections,
    adj_PC_p_mat = adj_PC_p_mat,
    eta_vec = eta_vec,
    nu_mat = nu_mat,
    groups_list = groups_list,
    lambda_vec = lambda_vec,
    pi_hat_mat = pi_hat_mat,
    q = q,
    w_vec = w_vec
  )
  
  # --------------------------------------------------
  # Step 9: Final intersection of groupwise rejections
  # --------------------------------------------------
  
  rej <- R_fun(
    t_vec = t_vec,
    selections = selections,
    groups_list = groups_list,
    adj_PC_p_mat = adj_PC_p_mat,
    nu_mat = nu_mat,
    lambda_vec = lambda_vec,
    pi_hat_mat = pi_hat_mat,
    eta_vec = eta_vec
  )
  
  # Preserve the original four output fields.
  return(list(
    R_set = rej,
    groups_list = groups_list,
    Initial_Screen = C,
    u_mat = u_mat
  ))
}


