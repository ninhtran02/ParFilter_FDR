source("R/setup.R")
source("simulations/generate_data_baseline.R")

cmd_args <- commandArgs(TRUE)

xmean_index = as.numeric(cmd_args[1])
mu_index = as.numeric(cmd_args[2])
u_n_index = as.numeric(cmd_args[3])
paral_index = as.numeric(cmd_args[4])

nsims <- as.integer(Sys.getenv("PARFILTER_NSIMS", "20"))
if (is.na(nsims) || nsims < 1L) stop("PARFILTER_NSIMS must be a positive integer.")
xmean_options <- c(0, 1.5, 3)
#xmean_options <- c(0.4, 1.0, 1.2)
mu_options <- c(0.70, 0.72, 0.74, 0.76, 0.78)
u_n_options <- list(c(2,3),c(2,4),c(3,4),c(2,5),c(2,2),c(3,3),c(4,4),c(5,5))
paral_options <- 1:50
rho <- read_rho(if (length(cmd_args) >= 5L) cmd_args[5L] else "-0.8")
eta <- 0.5

indices <- c(xmean_index, mu_index, u_n_index, paral_index)
limits <- c(length(xmean_options), length(mu_options), length(u_n_options), length(paral_options))
if (length(cmd_args) < 4L || anyNA(indices) || any(!is.finite(indices)) ||
    any(indices != as.integer(indices)) || any(indices < 1L | indices > limits)) {
  stop("Supply four valid indices: covariate, signal, (u,n), batch.")
}

m <- 5000

paral <- paral_options[paral_index]
set.seed(123832649 + 10*round(paral))

xmean <- xmean_options[xmean_index]
mu <- zeta <- mu_options[mu_index]
u_n <- u_n_options[[u_n_index]]
u <- u_n[1]
n <- u_n[2]

q <- 0.05

print(c(zeta,xmean,u,n))


methods <- c("Non-adaptive-ParFilter", "Adaptive-BH",
             "Inflated-ParFilter", "BY", "ParFilter", "BH", "Inflated-AdaFilter-BH",
             "AdaFilter-BH", "CAMT", "AdaPT", "IHW", "CoFilter-BH", "Adaptive-CoFilter-BH", 
             "Naive-ParFilter")



FDR_list <- rep(list(0), length(methods))
TPR_list <- rep(list(0), length(methods))
imbalance_list <- rep(list(0), 4)

names(FDR_list) <- methods
names(TPR_list) <- methods
names(imbalance_list) <- c("Non-adaptive-ParFilter", 
                           "Inflated-ParFilter", "ParFilter",
                           "Naive-ParFilter")

start_time <- Sys.time()
for(iter in 1:nsims){

  print(paste("Iteration:", iter, "out of", nsims))
  
  data_object <- generate_data_uleqn3(m = m, n = n, zeta = zeta, 
                                      rho = rho, u = u, xmean = xmean)
  P <- p_mat <- data_object$P
  H <- data_object$H
  
  X_list <- data_object$X_list
  
  X_cov <- do.call(cbind, X_list)
  #X_cov <- do.call(
  #  cbind,
  #  lapply(seq_len(ncol(X_cov)), function(j) {
  #    splines::bs(X_cov[, j], degree = 3, intercept = FALSE)
  #  })
  #)
  
  #X_list <- lapply(X_list,function(x){
  #  splines::bs(x,degree = 3)
  #})
  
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
      obj <- ParFilter(P = P, u = u, X_list = X_list,
                         q = q, lambda_vec = lambda_vec,
                         eta_vec = eta_vec)
      R_set <- obj$R_set
      Initial_Screen <- obj$Initial_Screen
      imb <- imbalance(H = H, groups_list = obj$groups_list,
                u = u, Initial_Screen = Initial_Screen)
      imbalance_list[[method]] <- imbalance_list[[method]]+imb/nsims
      
      rates <- find_FDP_TDP(rej = R_set, H = H, u = u)
      FDR_list[[method]] <- FDR_list[[method]] + rates$FDP/nsims
      TPR_list[[method]] <- TPR_list[[method]] + rates$TDP/nsims
    }
    
    if(method == "Non-adaptive-ParFilter"){
      if(u == n){
        K <- n
        lambda_vec <- rep(1,K)
        eta_vec <- rep(1,K)
      }
      if(u < n){
        K <- u
        lambda_vec <- rep(1,K)
        eta_vec <- rep(eta,n)
      }
      obj <- ParFilter(P = P, u = u, X_list = X_list,
                         q = q, lambda_vec = lambda_vec,
                         eta_vec = eta_vec)
      
      R_set <- obj$R_set
      Initial_Screen <- obj$Initial_Screen
      imb <- imbalance(H = H, groups_list = obj$groups_list,
                       u = u, Initial_Screen = Initial_Screen)
      imbalance_list[[method]] <- imbalance_list[[method]]+imb/nsims
      
      rates <- find_FDP_TDP(rej = R_set, H = H, u = u)
      FDR_list[[method]] <- FDR_list[[method]] + rates$FDP/nsims
      TPR_list[[method]] <- TPR_list[[method]] + rates$TDP/nsims
    }
    
    if(method == "Naive-ParFilter"){
      if(u == n){
        K <- n
        lambda_vec <- rep(0.5,n)
        eta_vec <- rep(1,n)
      }
      if(u < n){
        K <- u
        #lambda_vec <- rep(eta/2,K)
        lambda_vec <- rep(0.5,K)
        eta_vec <- rep(eta,n)
      }
      X_list_no_covar <- rep(list(rep(0,m)),n)
      obj <- ParFilter(P = P, u = u, X_list = X_list_no_covar,
                         q = q, lambda_vec = lambda_vec,
                         eta_vec = eta_vec)
      
      R_set <- obj$R_set
      Initial_Screen <- obj$Initial_Screen
      imb <- imbalance(H = H, groups_list = obj$groups_list,
                       u = u, Initial_Screen = Initial_Screen)
      imbalance_list[[method]] <- imbalance_list[[method]]+imb/nsims
      
      rates <- find_FDP_TDP(rej = R_set, H = H, u = u)
      FDR_list[[method]] <- FDR_list[[method]] + rates$FDP/nsims
      TPR_list[[method]] <- TPR_list[[method]] + rates$TDP/nsims
    }
    
    if(method == "Inflated-ParFilter"){
      if(u == n){
        K <- n
        lambda_vec <- rep(1,n)
        eta_vec <- rep(1,n)
      }
      if(u < n){
        K <- u
        lambda_vec <- rep(1,K)
        eta_vec <- rep(1,n)
      }
      obj <- ParFilter(P = P, u = u, X_list = X_list,
                         q = q, lambda_vec = lambda_vec,
                         eta_vec = eta_vec, inflate = TRUE)
      R_set <- obj$R_set
      Initial_Screen <- obj$Initial_Screen
      imb <- imbalance(H = H, groups_list = obj$groups_list,
                       u = u, Initial_Screen = Initial_Screen)
      imbalance_list[[method]] <- imbalance_list[[method]]+imb/nsims
      
      rates <- find_FDP_TDP(rej = R_set, H = H, u = u)
      FDR_list[[method]] <- FDR_list[[method]] + rates$FDP/nsims
      TPR_list[[method]] <- TPR_list[[method]] + rates$TDP/nsims
    }
    
    if(method == "Inflated-AdaFilter-BH"){
      R_set <- AdaFilter_procedure(p_mat = p_mat, u = u, q = q/sum(1/(1:m)))
      
      rates <- find_FDP_TDP(rej = R_set, H = H, u = u)
      FDR_list[[method]] <- FDR_list[[method]] + rates$FDP/nsims
      TPR_list[[method]] <- TPR_list[[method]] + rates$TDP/nsims
    }
    
    if(method == "AdaFilter-BH"){
      R_set <- AdaFilter_procedure(p_mat = p_mat, u = u, q = q)
      rates <- find_FDP_TDP(rej = R_set, H = H, u = u)
      FDR_list[[method]] <- FDR_list[[method]] + rates$FDP/nsims
      TPR_list[[method]] <- TPR_list[[method]] + rates$TDP/nsims
    }
    
    if(method == "BH"){
      R_set <- BH_procedure(p_mat = p_mat, u = u, q = q)
      rates <- find_FDP_TDP(rej = R_set, H = H, u = u)
      FDR_list[[method]] <- FDR_list[[method]] + rates$FDP/nsims
      TPR_list[[method]] <- TPR_list[[method]] + rates$TDP/nsims
    }
    
    if(method == "CoFilter-BH"){ 
      R_set <- CoFilter_procedure(p_mat = p_mat, u = u, q = q)
      rates <- find_FDP_TDP(rej = R_set, H = H, u = u)
      FDR_list[[method]] <- FDR_list[[method]] + rates$FDP/nsims
      TPR_list[[method]] <- TPR_list[[method]] + rates$TDP/nsims
    }
    
    if(method == "Adaptive-CoFilter-BH"){ 
      R_set <- Adaptive_CoFilter_procedure(p_mat = p_mat, u = u, q = q)
      rates <- find_FDP_TDP(rej = R_set, H = H, u = u)
      FDR_list[[method]] <- FDR_list[[method]] + rates$FDP/nsims
      TPR_list[[method]] <- TPR_list[[method]] + rates$TDP/nsims
    }
    
    if(method == "Adaptive-BH"){
      R_set <- Adaptive_BH_procedure(p_mat = p_mat, u = u, q = q)
      rates <- find_FDP_TDP(rej = R_set, H = H, u = u)
      FDR_list[[method]] <- FDR_list[[method]] + rates$FDP/nsims
      TPR_list[[method]] <- TPR_list[[method]] + rates$TDP/nsims
    }
    
    if(method == "BY"){
      R_set <- BH_procedure(p_mat = p_mat, u = u, q = q/sum(1/(1:m)) )
      rates <- find_FDP_TDP(rej = R_set, H = H, u = u)
      FDR_list[[method]] <- FDR_list[[method]] + rates$FDP/nsims
      TPR_list[[method]] <- TPR_list[[method]] + rates$TDP/nsims
    }
    
    if(method == "CAMT"){
      R_set <- run_competitor(CAMT_procedure(p_mat = p_mat, u = u, q = q, X_mat = X_cov), method, paste("iteration", iter))
      rates <- find_FDP_TDP(rej = R_set, H = H, u = u)
      FDR_list[[method]] <- FDR_list[[method]] + rates$FDP/nsims
      TPR_list[[method]] <- TPR_list[[method]] + rates$TDP/nsims
    }
    
    if(method == "AdaPT"){
      R_set <- AdaPT_procedure(p_mat = p_mat, X_mat = X_cov, u = u, q = q)
      rates <- find_FDP_TDP(rej = R_set, H = H, u = u)
      FDR_list[[method]] <- FDR_list[[method]] + rates$FDP/nsims
      TPR_list[[method]] <- TPR_list[[method]] + rates$TDP/nsims
    }
    
    if(method == "IHW"){
      R_set <- IHW_procedure(p_mat = p_mat, X_mat = rowMeans(X_cov), u = u, q = q)
      rates <- find_FDP_TDP(rej = R_set, H = H, u = u)
      FDR_list[[method]] <- FDR_list[[method]] + rates$FDP/nsims
      TPR_list[[method]] <- TPR_list[[method]] + rates$TDP/nsims
    }
    
  }
  
}

end_time <- Sys.time()

##
if(rho == 0){
  file.name <- paste("Independence_uleqn4/","mu",mu,"setup",u,n,"xmean",xmean,"paral",paral,".RD",sep = "")
} else if(rho > 0){
  file.name <- paste("PositiveDependence_uleqn4/","mu",mu,"setup",u,n,"xmean",xmean,"paral",paral,".RD",sep = "")
} else if(rho < 0){
  file.name <- paste("NegativeDependence_uleqn4/","mu",mu,"setup",u,n,"xmean",xmean,"paral",paral,".RD",sep = "")
}
file.name <- file.path(dependence_dir(rho), basename(file.name))
dir.create(dirname(file.name), recursive = TRUE, showWarnings = FALSE)
save(FDR_list, TPR_list, imbalance_list, nsims, file = file.name)

print(end_time - start_time)
