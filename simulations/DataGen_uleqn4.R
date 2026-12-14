# Generate covariates for the generate_data function
# Covariates are normally distributed
generate_covariates_uleqn3 <- function(m,n){
  
  SS <- matrix(0.0, n, n)
  diag(SS) <- 1
  X <- mvtnorm::rmvnorm(n = m, mean = rep(0,n), sigma = SS)
  return(X)
}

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

# Generate data
generate_data_uleqn3 <- function(m,n,zeta,rho=0,
                                 u, xmean = 2){
  
  # Generate a matrix of covariates
  X <- generate_covariates_uleqn3(m = m, n = n)
  
  Z <- matrix(NA,m,n)
  for(j in 1:n){
    Z[,j] <- arima.sim(model = list(ar = rho), n = m, sd = sqrt(1 - rho^2))
  }
  
  H <- c()
  P <- c()
  
  feature_index <- 1
  for(j in 1:n){
    if(j == u - 1){
      m1 <- m*0.10
      shape1 <- 0.01
      shape2 <- 10
    } else if(j < u - 1){
      m1 <- m*0.10
      shape1 <- 0.01
      shape2 <- 10
    } else {
      m1 <- m*0.10
      shape1 <- 1 - zeta
      shape2 <- n*2
    }
    for(i in 1:m1){
      h <- c(rep(1,j),rep(0,n-j))
      h <- sample(x = h, size = n, replace = FALSE)
      H <- rbind(H,h)
      
      p <- qbeta(p = pnorm(Z[feature_index,]), shape1 = 1, shape2 = 1)
      b <- qbeta(p = pnorm(Z[feature_index,]), shape1 = shape1, shape2 = shape2)
      p[which(h == 1)] <- b[which(h == 1)]
      P <- rbind(P,p)
      
      feature_index <- feature_index + 1
    }
  }
  
  for(i in feature_index:m){
    h <- rep(0,n)
    H <- rbind(H,h)
    
    p <- qbeta(p = pnorm(Z[i,]), shape1 = 1, shape2 = 1)
    P <- rbind(P,p)
  }
  
  for(j in 1:n){
    x0 <- X[which(H[,j] == 0),j] 
    X[which(H[,j] == 0),j] <- x0^3 + x0
    
    x1 <- X[which(H[,j] == 1),j] 
    #X[which(H[,j] == 1),j] <- x1^3 + x1 + (-1)^(-j)*(xmean*j)
    #X[which(H[,j] == 1),j] <- x1^3 + x1 + (xmean*j)
    X[which(H[,j] == 1),j] <- x1^3 + x1 + (-1)^(-j)*xmean
  }
  
  
  X_list <- split(X, col(X))
  rownames(P) <- c()
  #X_list
  data_object <- list(P = P,
                      H = H,
                      X_list = X_list)
  return(data_object)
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