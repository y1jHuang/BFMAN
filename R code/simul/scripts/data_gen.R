### Data generation for the simulation study (manuscript, Tables 1-2)
### Generates the seven scenarios of the revised manuscript. Slab scores are
### drawn EXACTLY: pMOM(1/(3 theta)) via rpmom() (Corollary 2.2), or
### N(0, 1/theta); both give Var(eta) = 1.
source("../../src/func_lib.R")

num_rep <- 50 # number of replications
settings <- list(
  S1 = list(N = 100, p = 20, k = 3, theta = rep(0.4, 3),              slab = "pmom"),
  S2 = list(N = 300, p = 20, k = 3, theta = c(0.8, 0.6, 0.4),         slab = "pmom"),
  S3 = list(N = 300, p = 20, k = 3, theta = c(0.8, 0.6, 0.4),         slab = "norm"),
  S4 = list(N = 50,  p = 60, k = 6, theta = seq(0.9, 0.4, by = -0.1), slab = "pmom"),
  # S5: theta = 0.4 as in the manuscript; the earlier 'scenario5b' files may
  # have used a different theta -- please confirm before rerunning.
  S5 = list(N = 500, p = 40, k = 4, theta = rep(0.4, 4),              slab = "pmom"),
  S6 = list(N = 500, p = 40, k = 4, theta = rep(0.4, 4),              slab = "norm"),
  S7 = list(N = 200, p = 30, k = 4, theta = c(0.35, 0.30, 0.25, 0.20), slab = "pmom")
)

gen_eta <- function(Z, theta, slab){
  sapply(seq_along(theta), function(h){
    n <- nrow(Z)
    if (slab == "pmom") {
      draw <- rpmom(n, psi = 1 / (3 * theta[h]))
    } else {
      draw <- rnorm(n, mean = 0, sd = sqrt(1 / theta[h]))
    }
    draw * Z[, h]
  })
}

set.seed(2026)
for (s in names(settings)){
  st <- settings[[s]]
  data <- lapply(1:num_rep, function(rep){
    Lambda <- LaplacesDemon::rmvn(st$p, Sigma = diag(st$k))
    Z <- sapply(st$theta, function(th) rbinom(st$N, 1, th))
    eta <- gen_eta(Z, st$theta, st$slab)
    Sigma <- diag(runif(st$p, 0, 1))
    epsilon <- LaplacesDemon::rmvn(st$N, 0, Sigma)
    Y <- eta %*% t(Lambda) + epsilon
    list(Y = Y, Lambda = Lambda, eta = eta, Z = Z, Sigma = Sigma)
  })
  setting <- st
  file_name <- sprintf("../data/simul_data_%s_%s_p%d_k%d_n%d_rep%d.RData",
                       s, st$slab, st$p, st$k, st$N, num_rep)
  save(data, setting, file = file_name)
}
