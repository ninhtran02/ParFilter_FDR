beta_censor <- function(P, X_list, screen_matrix, u, eta_vec,
                        size = 5, decay = 0){
  
  eps <- 1e-8
  
  P <- pmin(pmax(P, eps), 1 - eps)
  
  m <- nrow(P)
  n <- ncol(P)
  
  # This does not depend on j
  Initial_Screen <- rowSums(screen_matrix) < u
  
  
  fit_one_study <- function(j){
    
    eta <- eta_vec[j]
    X <- as.matrix(X_list[[j]])
    
    # --------------------------------------------------
    # Indices
    # --------------------------------------------------
    
    training_indices <-
      !screen_matrix[,j] | Initial_Screen
    
    Class_1 <- which(training_indices)
    Class_2 <- which(!training_indices)
    
    # Quantities that never change during EM
    P_1 <- P[Class_1,j]
    log_P_1 <- log(P_1)
    
    log_eta <- log(eta)
    
    
    # --------------------------------------------------
    # Initial pi neural network
    # --------------------------------------------------
    
    pi_fit <- nnet::nnet(
      x = X,
      y = matrix(rep(0.5, m), ncol = 1),
      size = size,
      entropy = TRUE,
      linout = FALSE,
      decay = decay,
      maxit = 1,
      trace = FALSE,
      MaxNWts = 10000
    )
    
    pi_est <- rep(0.5, m)
    
    
    # --------------------------------------------------
    # Initial global k
    # --------------------------------------------------
    
    k_est <- 0.5
    
    old_log_likelihood <- -Inf
    
    
    for(iter in 1:1000){
      
      
      # ==================================================
      # E Step
      # ==================================================
      
      # Observed p-values: i not in F_j
      alt_density_1 <-
        (1-k_est) *
        exp(-k_est * log_P_1)
      
      
      post_tau_Class_1 <-
        pi_est[Class_1] /
        (
          pi_est[Class_1] +
            (1-pi_est[Class_1]) *
            alt_density_1
        )
      
      
      # Censored p-values: i in F_j, so p_ij <= eta_j
      if(length(Class_2) > 0){
        
        alt_cdf <-
          exp((1-k_est) * log_eta)
        
        post_tau_Class_2 <-
          pi_est[Class_2] * eta /
          (
            pi_est[Class_2] * eta +
              (1-pi_est[Class_2]) *
              alt_cdf
          )
        
      } else {
        
        post_tau_Class_2 <- numeric(0)
      }
      
      
      post_tau <- numeric(m)
      
      post_tau[Class_1] <- post_tau_Class_1
      post_tau[Class_2] <- post_tau_Class_2
      
      
      # ==================================================
      # M Step for pi
      # ==================================================
      
      pi_fit <- nnet::nnet(
        x = X,
        y = matrix(post_tau, ncol = 1),
        size = size,
        entropy = TRUE,
        linout = FALSE,
        decay = decay,
        maxit = 50,
        trace = FALSE,
        MaxNWts = 10000,
        Wts = pi_fit$wts
      )
      
      
      pi_est <- as.vector(
        predict(pi_fit, X, type = "raw")
      )
      
      pi_est <- pmin(
        pmax(pi_est, eps),
        1 - eps
      )
      
      
      # ==================================================
      # M Step for global k
      #
      # Q_k =
      # A log(1-k) - k B
      # + C (1-k) log(eta)
      # ==================================================
      
      alt_weight_1 <- 1 - post_tau[Class_1]
      alt_weight_2 <- 1 - post_tau[Class_2]
      
      A <- sum(alt_weight_1)
      
      B <- sum(
        alt_weight_1 *
          log_P_1
      )
      
      C <- sum(alt_weight_2)
      
      
      k_function <- function(k){
        
        Q_k <-
          A * log(1-k) -
          k * B +
          C * (1-k) * log_eta
        
        -Q_k
      }
      
      
      k_est <- optimize(
        f = k_function,
        interval = c(eps, 1-eps),
        tol = 1e-8
      )$minimum
      
      
      # ==================================================
      # Observed likelihood
      # ==================================================
      
      alt_density_1 <-
        (1-k_est) *
        exp(-k_est * log_P_1)
      
      
      likelihood_terms_class_1 <-
        pi_est[Class_1] +
        (1-pi_est[Class_1]) *
        alt_density_1
      
      
      log_likelihood <-
        sum(log(likelihood_terms_class_1))
      
      
      if(length(Class_2) > 0){
        
        alt_cdf <-
          exp((1-k_est) * log_eta)
        
        likelihood_terms_class_2 <-
          pi_est[Class_2] * eta +
          (1-pi_est[Class_2]) *
          alt_cdf
        
        log_likelihood <-
          log_likelihood +
          sum(log(likelihood_terms_class_2))
      }
      
      
      # ==================================================
      # Check convergence
      # ==================================================
      
      if(abs(
        log_likelihood -
        old_log_likelihood
      ) < 1e-6){
        
        break
      }
      
      old_log_likelihood <- log_likelihood
    }
    
    
    pi_est
  }
  
  
  # --------------------------------------------------
  # Fit studies in parallel
  # --------------------------------------------------
  
  if(.Platform$OS.type == "unix" && n > 1){
    
    num_cores <- min(
      n,
      max(1, parallel::detectCores() - 1)
    )
    
    pi_list <- parallel::mclapply(
      1:n,
      fit_one_study,
      mc.cores = num_cores
    )
    
  } else {
    
    pi_list <- lapply(
      1:n,
      fit_one_study
    )
  }
  
  
  pi_est_mat <- do.call(
    cbind,
    pi_list
  )
  
  
  return(pi_est_mat)
}

beta_full <- function(p_vec_train, X_mat_train, X_mat_full,
                      size = 5, decay = 0){
  
  eps <- 1e-8
  p_vec_train <- pmin(pmax(p_vec_train, eps), 1 - eps)
  
  m <- length(p_vec_train)
  
  X_train <- as.matrix(X_mat_train)
  X_full <- as.matrix(X_mat_full)
  
  # Precompute
  log_p <- log(p_vec_train)
  
  
  # --------------------------------------------------
  # Initialise pi network
  # --------------------------------------------------
  
  pi_fit <- nnet::nnet(
    x = X_train,
    y = matrix(rep(0.5, m), ncol = 1),
    size = size,
    entropy = TRUE,
    linout = FALSE,
    decay = decay,
    maxit = 1,
    trace = FALSE,
    MaxNWts = 10000
  )
  
  pi_est <- as.vector(
    predict(pi_fit, X_train, type = "raw")
  )
  
  pi_est <- pmin(
    pmax(pi_est, eps),
    1 - eps
  )
  
  
  # --------------------------------------------------
  # Initialise global k
  # --------------------------------------------------
  
  k_est <- 0.5
  
  
  old_log_likelihood <- -Inf
  
  
  for(iter in 1:1000){
    
    
    # ==================================================
    # E Step
    # ==================================================
    
    alt_density <-
      (1-k_est) *
      exp(-k_est * log_p)
    
    
    post_tau <-
      pi_est /
      (
        pi_est +
          (1-pi_est) *
          alt_density
      )
    
    
    # ==================================================
    # M Step for pi
    # ==================================================
    
    pi_fit <- nnet::nnet(
      x = X_train,
      y = matrix(post_tau, ncol = 1),
      size = size,
      entropy = TRUE,
      linout = FALSE,
      decay = decay,
      maxit = 50,
      trace = FALSE,
      MaxNWts = 10000,
      Wts = pi_fit$wts
    )
    
    
    pi_est <- as.vector(
      predict(pi_fit, X_train, type = "raw")
    )
    
    pi_est <- pmin(
      pmax(pi_est, eps),
      1 - eps
    )
    
    
    # ==================================================
    # M Step for global k
    #
    # Q_k =
    # sum_i (1-tau_i)
    # [log(1-k) - k log(p_i)]
    #
    # = A log(1-k) - k B
    # ==================================================
    
    alt_weight <- 1 - post_tau
    
    A <- sum(alt_weight)
    
    B <- sum(
      alt_weight * log_p
    )
    
    
    # Closed-form maximiser
    k_est <- 1 + A / B
    
    k_est <- pmin(
      pmax(k_est, eps),
      1 - eps
    )
    
    
    # ==================================================
    # Likelihood
    # ==================================================
    
    alt_density <-
      (1-k_est) *
      exp(-k_est * log_p)
    
    
    likelihood_terms <-
      pi_est +
      (1-pi_est) *
      alt_density
    
    
    log_likelihood <- sum(
      log(likelihood_terms)
    )
    
    
    # ==================================================
    # Check convergence
    # ==================================================
    
    if(abs(
      log_likelihood -
      old_log_likelihood
    ) < 1e-6){
      
      break
    }
    
    
    old_log_likelihood <- log_likelihood
  }
  
  
  # --------------------------------------------------
  # Predict pi for full covariate matrix
  # --------------------------------------------------
  
  pi_est_full <- as.vector(
    predict(
      pi_fit,
      X_full,
      type = "raw"
    )
  )
  
  
  pi_est_full <- pmin(
    pmax(pi_est_full, eps),
    1 - eps
  )
  
  
  return(pi_est_full)
}