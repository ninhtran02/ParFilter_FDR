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
u_n_options <- list(c(2,2),c(3,3),c(4,4),c(5,5))
paral_options <- 1:50
rho <- 0.0
#eta <- 0.5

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

all_methods <- c("PF_K_2", "PF_K_3", "PF_K_4", "PF_K_5")

methods <- all_methods[1:(n-1)]

FDR_list <- rep(list(0), length(methods))
TPR_list <- rep(list(0), length(methods))
imbalance_list <- rep(list(0), length(methods))

names(FDR_list) <- methods
names(TPR_list) <- methods
names(imbalance_list) <- methods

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
    
    K <- as.numeric(sub(".*_", "", method))
    #lambda_vec <- rep(eta/2,K)
    lambda_vec <- rep(0.5,K)
    eta_vec <- rep(1,n)
    
    obj <- ParFilterK(P = P, u = u, X_list = X_list,
                     q = q, lambda_vec = lambda_vec,
                     eta_vec = eta_vec, K = K)
    R_set <- obj$R_set
    Initial_Screen <- obj$Initial_Screen
    imbalance_list[[method]] <- NULL
    
    rates <- find_FDP_TDP(rej = R_set, H = H, u = u)
    FDR_list[[method]] <- FDR_list[[method]] + rates$FDP/nsims
    TPR_list[[method]] <- TPR_list[[method]] + rates$TDP/nsims
    
  }
  
}

end_time <- Sys.time()

##
if(rho == 0){
  file.name <- paste("Independence_uleqn4_different_K/","mu",mu,"setup",u,n,"xmean",xmean,"paral",paral,".RD",sep = "")
} else if(rho > 0){
  file.name <- paste("PositiveDependence_uleqn4_different_K/","mu",mu,"setup",u,n,"xmean",xmean,"paral",paral,".RD",sep = "")
} else if(rho < 0){
  file.name <- paste("NegativeDependence_uleqn4_different_K/","mu",mu,"setup",u,n,"xmean",xmean,"paral",paral,".RD",sep = "")
}
file.name <- file.path(Sys.getenv("PARFILTER_OUTPUT_DIR", "generated"), file.name)
dir.create(dirname(file.name), recursive = TRUE, showWarnings = FALSE)
save(FDR_list, TPR_list, imbalance_list, nsims, file = file.name)

print(end_time - start_time)
