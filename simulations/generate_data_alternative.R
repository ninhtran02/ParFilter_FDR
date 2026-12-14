# c(0.78, 0.80, 0.82, 0.84, 0.86)
# Generate covariates for the generate_data function
# Covariates are normally distributed

# Find the FDP and TDP
find_FDP_TDP <- function(rej, H, u){
  H_un <- which(rowSums(H) < u)
  A_un <- which(rowSums(H) >= u)
  FD <- length(intersect(rej,H_un))
  R <- max(length(rej),1)
  TD <- length(intersect(rej,A_un))
  TP <- max(length(A_un),1)
  FDP <- FD/R
  TDP <- TD/TP
  FDP_TDP_object <- list(FDP = FDP,
                         TDP = TDP)
  return(FDP_TDP_object)
}

imbalance <- function(H,groups_list,u, Initial_Screen){
  m <- dim(H)[1]
  n <- dim(H)[2]
  imbalance_track <- c()
  which_imbalance <- c()
  for(i in 1:m){
    if(sum(H[i,]) >= u & i %in% Initial_Screen){
      status <- 0
      for(k in 1:u){
        if(sum(H[i,groups_list[[i]][[k]]]) < 1){
          status <- 1
          which_imbalance <- c(which_imbalance,i)
          break
        }
      }
      imbalance_track <- c(imbalance_track,status)
    }
  }
  
  return(mean(imbalance_track))
}

imbalanceK <- function(H,groups_list,u, Initial_Screen, u_mat){
  m <- dim(H)[1]
  n <- dim(H)[2]
  K <- length(groups_list[[1]])
  imbalance_track <- c()
  which_imbalance <- c()
  for(i in 1:m){
    if(sum(H[i,]) >= u & i %in% Initial_Screen){
      status <- 0
      for(k in 1:K){
        if(sum(H[i,groups_list[[i]][[k]]]) < u_mat[i,k]){
          status <- 1
          which_imbalance <- c(which_imbalance,i)
          break
        }
      }
      imbalance_track <- c(imbalance_track,status)
    }
  }
  
  return(mean(imbalance_track))
}

generate_data_uleqn3 <- function(m,n,zeta,rho=0,
                                 u, xmean = 2, alpha_0){
  
  # --------------------------------------------------
  # Generate covariates
  # --------------------------------------------------
  
  X_list <- vector("list", n)
  
  for(j in 1:n){
    X_list[[j]] <- rnorm(n = m, mean = 0, sd = 1)
  }
  
  
  # --------------------------------------------------
  # Generate signal probabilities
  # --------------------------------------------------
  
  signal_prob <- matrix(NA, m, n)
  
  for(j in 1:n){
    X <- X_list[[j]]
    signal_prob[,j] <- plogis(alpha_0 + xmean*( X^2 + X )*(-1.5)^(j-1) )
    #signal_prob[,j] <- plogis(alpha_0 + xmean*( X^2 + X )*(1.5)^j )
  }
  
  
  # --------------------------------------------------
  # Generate status matrix H
  # --------------------------------------------------
  
  H <- matrix(NA, m, n)
  
  for(j in 1:n){
    
    H[,j] <- rbinom(
      n = m,
      size = 1,
      prob = signal_prob[,j]
    )
  }
  
  
  # --------------------------------------------------
  # Generate p-values
  # --------------------------------------------------
  
  P <- matrix(
    runif(m * n),
    nrow = m,
    ncol = n
  )
  
  B <- matrix(NA, m, n)
  
  for(j in 1:n){
    
    B[,j] <- rbeta(
      m,
      shape1 = (1-zeta),
      shape2 = 2*n
    )
    
  }
  
  P[H == 1] <- B[H == 1]
  
  rownames(P) <- c()
  
  data_object <- list(
    P = P,
    H = H,
    X_list = X_list
  )
  
  return(data_object)
}


find_beta <- function(n, u,
                      target_u = 0.10){
  
  objective <- function(p){
    
    dbinom(
      u,
      size = n,
      prob = p
    ) - target_u
    
  }
  
  p_grid <- seq(1e-6, 1 - 1e-6, length.out = 10000)
  
  obj_grid <- sapply(
    p_grid,
    objective
  )
  
  change <- which(
    obj_grid[-length(obj_grid)] *
      obj_grid[-1] <= 0
  )
  
  if(length(change) == 0){
    stop("No solution")
  }
  
  # Smaller-p solution
  k <- change[1]
  
  p <- uniroot(
    objective,
    interval = p_grid[c(k, k + 1)]
  )$root
  
  beta_0 <- qlogis(p)
  
  return(beta_0)
}
