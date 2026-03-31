### Data generation
source("../../src/func_lib.R")
# Initialization
num_rep <- 50 # number of replications
N <- 300 # number of observations
p <- 30 # number of predictors
k <- 4 # true number of factors
# theta <- seq(0.6, by = -0.1, length.out = k) # sparsity parameter
theta <- c(0.5, 0.4, 0.35, 0.3)

gen_eta <- function(Z, theta){
  Z <- as.matrix(Z)
  num_slab <- sum(Z)
  eta <- matrix(0, nrow(Z), ncol(Z))
  # rand <- sapply(1:num_slab, function(x){MH(func=pmom, step_size=1, psi=0.5)})
  # eta[Z==1] <- rand
  eta <- sapply(1:dim(Z)[2], function(h) MH(n=dim(Z)[1], m=100*dim(Z)[1], func=pmom, step_size=1, psi=1 / 3 / theta[h]) * Z[, h])
  # eta <- sapply(1:dim(Z)[2], function(h) rnorm(n=dim(Z)[1], mean=0, sd=sqrt(1/ theta[h])) * Z[, h])
  return(eta)
}
data <- lapply(1:num_rep, function(rep){
  Lambda_flg01 <- sapply(1:k, function(i) rbinom(p, 1, 0.7))
  Lambda_flgnp <- matrix(ifelse(runif(p*k) > 0.5, 1, -1), p, k)
  Lambda <- matrix(1, p, k) * Lambda_flg01 * Lambda_flgnp
  # Lambda <- matrix(runif(p*k, 0.8, 1), p, k) * Lambda_flg01 * Lambda_flgnp
  # Lambda <- LaplacesDemon::rmvn(p, Sigma=diag(k))
  Z <- sapply(theta, function(p){rbinom(N, 1, p)})
  eta <- gen_eta(Z, theta)
  # Sigma <- diag(1/rgamma(p, shape=1, rate=0.25))
  Sigma <- diag(runif(p, 0, 1))
  epsilon <- LaplacesDemon::rmvn(N, 0, Sigma)
  Y <- eta %*% t(Lambda) + epsilon
  return(list(Y=Y, Lambda=Lambda, eta=eta, Sigma=Sigma))
})

# Save data
file_name <- sprintf("../data/simul_data_p%d_k%d_n%d_rep%d_scenario45.RData", p, k, N, num_rep)
save(data, file=file_name)