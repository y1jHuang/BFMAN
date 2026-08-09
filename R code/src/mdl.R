suppressMessages({
  library(magrittr)
  library(LaplacesDemon)
  library(FactoMineR)
})

BFMAN <- function(Y, num_iter = 500,  num_burn = 300, thin = 1,
                  num_slice = (num_iter - num_burn) / thin,
                  eta0, Lambda0, Sigma0){
  # Parameter initialization
  N <- nrow(Y)
  p <- ncol(Y)
  # std <- apply(Y, 2, sd)
  # Y <- scale(Y)

  k_ast <- ncol(Lambda0) * 2 # Initial guess of k
  psi <- rep(1, k_ast) # dispersion parameter for pMOM density (one per factor)
  theta <- rep(0.5, k_ast)
  a_theta <- 1
  b_theta <- 5 # hyperparameter for the prior of theta
  a_sigma <- 1
  b_sigma <- 0.3
  a1 <- 2.1 # shape parameter for \delta_1 prior
  b1 <- 1 # rate parameter for \delta_1 prior
  a2 <- 3.1 # shape parameter for \delta_l prior
  b2 <- 1 # rate parameter for \delta_l prior
  df <- 3 # degree of freedom
  alpha0 <- -1 # \alpha_0 in adaptation probability
  alpha1 <- -5e-4 # \alpha_1 in adaptation probability
  epsilon <- 1e-4 # threshold for setting elements to 0

  Z <- matrix(1, N, k_ast)
  eta <- matrix(0, nrow=N, ncol=k_ast)
  Lambda <- matrix(0, nrow=p, ncol=k_ast)
  Sigma_inv <- rgamma(p, shape=a_sigma, rate=b_sigma)
  phi <- rgamma(p*k_ast, shape=df/2, rate=df/2) %>% matrix(nrow=p, ncol=k_ast)
  delta <- c(rgamma(1, shape=a1, rate=b1), rgamma(k_ast-1, shape=a2, rate=b2))
  tau <- cumprod(delta)

  # A cube to store eta in each iteration after the burn-in phase
  cube_eta <- array(0, dim=c(N, k_ast, num_slice))
  # A cube to store Lambda in each iteration after the burn-in phase
  cube_Lambda <- array(0, dim=c(p, k_ast, num_slice))

  # Gibbs sampling
  for (iter in 1:num_iter){

    Rmat <- Y - eta %*% t(Lambda)

    # Update Z
    for (k in 1:k_ast){
      w_k    <- Sigma_inv * Lambda[, k]
      quad_k <- sum(Lambda[, k]^2 * Sigma_inv)         # = t(Lambda[,k]) %*% diag(Sigma_inv) %*% Lambda[,k], in O(p) not O(p^2)
      a_k    <- 1 / psi[k] + quad_k
      b_vec  <- as.vector(Rmat %*% w_k) + eta[, k] * quad_k   # b for every i at once
      t_vec  <- (a_k * psi[k])^(-3/2) * (1 + b_vec^2 / a_k) * exp(b_vec^2 / (2 * a_k))
      prob   <- 1 - (1 - theta[k]) / (1 - theta[k] + theta[k] * t_vec)
      Z[, k] <- rbinom(N, 1, prob)                     # one vectorized draw instead of N scalar draws
    }

    # Update eta
    for (k in 1:k_ast){
      old_col <- eta[, k]
      new_col <- rep(0, N)
      active  <- which(Z[, k] == 1)
      if (length(active) > 0){
        w_k    <- Sigma_inv * Lambda[, k]
        quad_k <- sum(Lambda[, k]^2 * Sigma_inv)
        a_k    <- 0.5 * (quad_k + 1 / psi[k])          # does not depend on i -- computed once per k, not N times
        b_vec  <- -0.5 * as.vector(Rmat[active, , drop = FALSE] %*% w_k) -
                    0.5 * old_col[active] * quad_k
        new_col[active] <- MH_vec(init=old_col[active], M=2, step_size=1,
                                   func=pos_eta, a=a_k, b=b_vec)
      }
      Rmat     <- Rmat - outer(new_col - old_col, Lambda[, k])  # O(N*p) incremental update, not a full recompute
      eta[, k] <- new_col
    }

    # Update theta & psi
    n_h <- colSums(Z)
    S_h <- colSums(eta^2)                      # = sum_{i: Z_ih=1} eta_ih^2, since eta is 0 wherever Z=0
    theta_cand <- rbeta(k_ast, n_h + a_theta, N - n_h + b_theta)
    log_g      <- function(th) 1.5 * n_h * log(th) - 1.5 * S_h * th
    log_accept <- log_g(theta_cand) - log_g(theta)
    accept     <- log(runif(k_ast)) <= log_accept
    theta[accept] <- theta_cand[accept]
    psi <- 1 / 3 / theta

    # Update Lambda
    Ete <- t(eta) %*% eta
    Lambda <- sapply(1:p, function(j){
      D_inv <- diag(phi[j,] * tau)
      # Covariance of lambda posterior
      cov_lambda <- (D_inv + Sigma_inv[j] * Ete) %>%
        chol %>% chol2inv
      # Mean of lambda posterior
      mean_lambda <- (Sigma_inv[j] * cov_lambda %*% t(eta) %*% Y[,j]) %>%
        as.vector
      rmvn(1, mean_lambda, cov_lambda)
    }) %>% t

    # Update phi
    rate_phi <- df/2 + Lambda^2 %*% diag(tau) # rate of phi posterior
    phi <- matrix(rgamma(p*k_ast, shape=(df+1)/2, rate=as.vector(rate_phi)),
                  nrow=p, ncol=k_ast)

    # update delta & tau
    for (h in 1:k_ast){
      if (h == 1){
        ad <- a1 + p * k_ast / 2
      } else {
        ad <- a2 + p * (k_ast - h + 1) / 2
      }
      bd <- 1 + 0.5 / delta[h] * tau[h:k_ast] %*% phiLambda[h:k_ast]
      delta[h] <- rgamma(1, shape=ad, rate=bd)
      # update tau
      tau <- cumprod(delta)
    }

    # Update Sigma
    res <- (Y - eta %*% t(Lambda))^2
    Sigma_inv <- rgamma(p, shape=a_sigma + N / 2, rate=b_sigma + 0.5 * colSums(res))

    if (iter > num_burn && iter %% thin == 0){
      cube_Lambda[, , (iter-num_burn)/thin] <- Lambda
      cube_eta[, , (iter-num_burn)/thin] <- eta
    }

    if (iter %% 1000 == 0){
      cat(iter)
      cat("\n")
    }
  }

  Lambda_hat <- apply(cube_Lambda, 1, function(arr){
      apply(arr, 1, median)
  }) %>% t

  eta_hat <- apply(cube_eta, 1, function(arr){
      apply(arr, 1, median)
  }) %>% t

  # Compute RV coefficient
  RV_Lambda = coeffRV(Lambda_hat %*% t(Lambda_hat), Lambda0 %*% t(Lambda0))$rv
  RV_eta = coeffRV(eta_hat %*% t(eta_hat), eta0 %*% t(eta0))$rv
  theta_est = (apply(eta_hat!=0, 2, sum) / nrow(eta_hat)) %>%
    sort(decreasing = T)
  return(list(RV_Lambda=RV_Lambda, RV_eta=RV_eta, theta_est=theta_est))
}

MGPS <- function(Y, num_iter = 500,  num_burn = 300, thin = 1,
                 num_slice = (num_iter - num_burn) / thin, 
                 eta0, Lambda0, Sigma0){
  n <- nrow(Y)
  p <- ncol(Y)
  k_tilde <- round(5*log(p)) # initial guess of k
  k_ast <- 10
  a_sigma <- 1
  b_sigma <- 0.3
  a1 <- 2.1 # shape parameter for \delta_1 prior
  b1 <- 1 # rate parameter for \delta_1 prior
  a2 <- 3.1 # shape parameter for \delta_l prior
  b2 <- 1 # rate parameter for \delta_l prior
  df <- 3 # degree of freedom
  alpha0 <- -1 # \alpha_0 in adaptation probability
  alpha1 <- -5e-4 # \alpha_1 in adaptation probability
  epsilon <- 1e-4 # threshold for setting elements to 0
  
  Lambda <- matrix(0, nrow=p, ncol=k_ast)
  sigma_inv <- rgamma(p, shape=a_sigma, rate=b_sigma)
  Sigma <- diag(1/sigma_inv)
  phi <- rgamma(p*k_ast, shape=df/2, rate=df/2) %>% matrix(nrow=p, ncol=k_ast)
  delta <- c(rgamma(1, shape=a1, rate=b1), rgamma(k_ast-1, shape=a2, rate=b2))
  tau <- cumprod(delta)
  
  k_est <- rep(0, num_slice)
  Sigma_eta <- matrix(0, n, n)
  Sigma_Lambda <- matrix(0, p, p)
  
  # Gibbs sampling
  for (iter in 1:num_iter){
    
    # Update eta
      # Covariance of eta posterior
    cov_eta <- (diag(1, k_ast) + t(Lambda) %*% diag(sigma_inv) %*% Lambda) %>%
      chol %>% chol2inv
      # Mean of eta posterior
    mean_eta <- cov_eta %*% t(Lambda) %*% diag(sigma_inv) %*% t(Y)
    eta <- t(mean_eta) + rmvn(n, rep(0, k_ast), cov_eta)
    
    # Update Lambda
    Lambda <- sapply(1:p, function(j){
      D_inv <- diag(phi[j,] * tau)
      # Covariance of lambda posterior
      cov_lambda <- (D_inv + sigma_inv[j] * t(eta) %*% eta) %>%
        chol %>% chol2inv
      # Mean of lambda posterior
      mean_lambda <- (sigma_inv[j] * cov_lambda %*% t(eta) %*% Y[,j]) %>%
        as.vector
      rmvn(1, mean_lambda, cov_lambda)
    }) %>% t
    
    # Update phi
    rate_phi <- df/2 + Lambda^2 %*% diag(tau) # rate of phi posterior
    phi <- sapply(1:p, function(j){
      sapply(1:k_ast, function(h){
        rgamma(1, shape=(df+1)/2, rate=rate_phi[j,h])
      })
    }) %>% t
    
    # Update delta & tau
    phiLambda <- apply(phi*Lambda^2, 2, sum) # the product of phi' and Lambda
    for (h in 1:k_ast){
      if (h == 1){
        ad <- a1 + p * k_ast / 2
      } else {
        ad <- a2 + p * (k_ast - h + 1) / 2
      }
      bd <- 1 + 0.5 / delta[h] * tau[h:k_ast] %*% phiLambda[h:k_ast]
      delta[h] <- rgamma(1, shape=ad, rate=bd)
      tau <- cumprod(delta)
    }
    
    # Update Sigma
    res <- (Y - eta %*% t(Lambda))^2
    sigma_inv <- sapply(1:p, function(j){
      rgamma(1, shape=a_sigma + n / 2, rate=b_sigma + 0.5 * sum(res[,j]))
    })
    Sigma <- diag(1 / sigma_inv)
    
    ### adaptation strategy ###
    prob <- exp(alpha0 + alpha1 * iter)
    u <- runif(1)
    # proportion of elements closed to 0 in each column
    prop_zero <- apply(Lambda, 2, function(col){
      sum(abs(col) < epsilon)/p
    })
    # index of redundant columns whose elements are all closed to 0
    idx_red <- which(prop_zero == 1)
    m <- length(idx_red) # number of redundant factors in each iteration
    
    if (u < prob){
      if (iter > 20 && m == 0 && all(prop_zero < .995)){
        k_ast <- k_ast + 1
        Lambda <- cbind(Lambda, rep(0,p))
        eta <- cbind(eta, rnorm(n, 0, 1))
        phi <- cbind(phi, rgamma(p, shape=df/2, rate=df/2))
        delta <- c(delta, rgamma(1, shape=a2, rate=b2))
        tau <- cumprod(delta)
      } else if (m > 0) {
        k_ast <- max(k_ast-m, 1)
        Lambda <- Lambda[, -idx_red]
        eta <- eta[, -idx_red]
        phi <- phi[, -idx_red]
        delta <- delta[-idx_red]
        tau <- cumprod(delta)
      }
    }
    
    if (iter > num_burn && iter %% thin == 0){
      Sigma_eta <- Sigma_eta + eta %*% t(eta) / num_slice
      Sigma_Lambda <- Sigma_Lambda + Lambda %*% t(Lambda) /num_slice
      k_est[(iter-num_burn)/thin] <- k_ast
    }
    
    if (iter %% 5000 == 0){
      cat(iter)
      cat("\n")
    }
  }
  RV_Lambda <- coeffRV(Sigma_Lambda, Lambda0 %*% t(Lambda0))$rv
  RV_eta <- coeffRV(Sigma_eta, eta0 %*% t(eta0))$rv
  return(list(RV_Lambda=RV_Lambda, RV_eta=RV_eta, k_est=get_mode(k_est)))
}

CUSP <- function(y, 
                 my_seed = 6784, 
                 N_sampl = 500, 
                 N_burn = 300, 
                 thin = 1,
                 N_slice = (N_sampl - N_burn) / thin,
                 alpha = 5, a_sig = 1, b_sig = 0.3, 
                 a_theta = 2, b_theta = 2, theta_inf = 0.05,
                 start_adapt = 500, Hmax = dim(y)[2] + 1,
                 alpha0 = -1, alpha1 = -5e-4,
                 Lambda0 = NA, eta0 = NA){
  
  set.seed(my_seed)
  # statistical units
  n<-dim(y)[1]
  # number of variables
  p<-dim(y)[2]
  # uniform rvs for adaptation
  u<-runif(N_sampl)
  ########################################################################
  # VARIABLES TO UPDATE
  ########################################################################
  # number of factors
  H<-rep(NA,N_sampl)
  # number of active factors
  Hstar<-rep(NA,N_sampl)
  # factor loadings matrix
  Lambda_post<-vector("list",N_sampl)
  # factor scores matrix
  eta_post<-vector("list",N_sampl)
  # column-specific loadings precisions
  theta_inv_post<-vector("list",N_sampl)
  # stick-breaking weights
  w_post<-vector("list",N_sampl)
  # augmented data
  z_post<-vector("list",N_sampl)
  # error variances
  inv_sigma_sq_post<-matrix(NA,p,N_sampl)
  ########################################################################
  #INITIALIZATION
  ########################################################################
  H[1]<-p+1
  Hstar[1]<-p
  Lambda_post[[1]]<-matrix(rnorm(p*H[1]),p,H[1])
  eta_post[[1]]<-matrix(rnorm(n*H[1]),n,H[1])
  quad_Lambda <- matrix(0, p, p)
  quad_eta <- matrix(0, n, n)
  theta_inv_post[[1]]<-rep(1,H[1])
  w_post[[1]]<-rep(1/H[1],H[1])
  z_post[[1]]<-rep(H[1],H[1])
  inv_sigma_sq_post[,1]<-1
  ########################################################################
  # GIBBS SAMPLING #######################################################
  ########################################################################
  t0 <- proc.time()
  for (t in 2:N_sampl){
    Lambda_post[[t]]<-matrix(NA,p,H[t-1])
    eta_post[[t]]<-matrix(NA,n,H[t-1])
    theta_inv_post[[t]]<-rep(NA,H[t-1])
    w_post[[t]]<-rep(NA,H[t-1])
    z_post[[t]]<-rep(NA,H[t-1])
    # 1) sample the j-th row of Lambda
    for (j in 1:p){
      V_j<-chol2inv(chol(diag(theta_inv_post[[t-1]],nrow=H[t-1])+inv_sigma_sq_post[j,t-1]*(t(eta_post[[t-1]])%*%eta_post[[t-1]])))
      mu_j<-V_j%*%t(eta_post[[t-1]])%*%(y[,j])*inv_sigma_sq_post[j,t-1]
      Lambda_post[[t]][j,]<-mvrnorm(1,mu_j,V_j)
    }
    # 2) sample sigma^{-2}
    diff_y<-apply((y-(eta_post[[t-1]]%*%t(Lambda_post[[t]])))^2,2,sum)
    for (j in 1:p){
      inv_sigma_sq_post[j,t]<-rgamma(n=1,shape=a_sig+0.5*n,rate=b_sig+0.5*diff_y[j])
    }		
    # 3) sample eta
    V_eta<-chol2inv(chol(diag(H[t-1])+t(Lambda_post[[t]])%*%diag(inv_sigma_sq_post[,t])%*%Lambda_post[[t]]))
    for (i in 1:n){
      mu_eta_i<-V_eta%*%t(Lambda_post[[t]])%*%diag(inv_sigma_sq_post[,t])%*%y[i,]
      eta_post[[t]][i,]<-mvrnorm(1,mu_eta_i,V_eta)
    }	
    # 4) sample z
    lhd_spike<-rep(0,H[t-1])
    lhd_slab<-rep(0,H[t-1])
    for (h in 1:H[t-1]){
      lhd_spike[h]<-exp(sum(log(dnorm(Lambda_post[[t]][,h], mean = 0, sd = theta_inf^(1/2), log = FALSE))))
      lhd_slab[h]<-dmvt(x=Lambda_post[[t]][,h], mu=rep(0,p), S=(b_theta/a_theta)*diag(p), df=2*a_theta)
      prob_h<-w_post[[t-1]]*c(rep(lhd_spike[h],h),rep(lhd_slab[h],H[t-1]-h))
      if (sum(prob_h)==0){
        prob_h<-c(rep(0,H[t-1]-1),1)
      }
      else{
        prob_h<-prob_h/sum(prob_h)
      }
      z_post[[t]][h]<-c(1:H[t-1])%*%rmultinom(n=1, size=1, prob=prob_h)
    }
    # 5) sample v and update w
    v<-rep(NA,H[t-1])
    for (h in 1:(H[t-1]-1)){
      v[h]<-rbeta(1, shape1 = 1+sum(z_post[[t]]==h), shape2 = alpha+sum(z_post[[t]]>h))
    }
    v[H[t-1]]<-1
    w_post[[t]][1]<-v[1]
    for (h in 2:H[t-1]){
      w_post[[t]][h]<-v[h]*prod(1-v[1:(h-1)])  
    }
    # 6) sample theta^{-1}
    for (h in 1:H[t-1]){
      if (z_post[[t]][h]<=h){
        theta_inv_post[[t]][h]<-theta_inf^(-1)
      }
      else{
        theta_inv_post[[t]][h]<-rgamma(n=1,shape=a_theta+0.5*p,rate=b_theta+0.5*t(Lambda_post[[t]][,h])%*%Lambda_post[[t]][,h])
      }
    }
    # 7) update H[t]
    active <- which(z_post[[t]]>c(1:H[t-1]))
    Hstar[t] <- length(active)
    H[t]<-H[t-1]
    # by default, keep the same truncation, unless...
    if (t>=start_adapt & u[t]<=exp(alpha0+alpha1*t)){
      if (Hstar[t]<H[t-1]-1){
        # set truncation to Hstar[t] and subset all variables, keeping only active columns
        H[t]<-Hstar[t]+1
        eta_post[[t]]<-cbind(eta_post[[t]][,active],rnorm(n))
        theta_inv_post[[t]]<-c(theta_inv_post[[t]][active],theta_inf^(-1))
        w_post[[t]]<-c(w_post[[t]][active],1-sum(w_post[[t]][active]))
        Lambda_post[[t]]<-cbind(Lambda_post[[t]][,active],rnorm(p,mean=0,sd=sqrt(theta_inf)))
      } else if (H[t-1]<Hmax) {
        # increase truncation by 1 and extend all variables, sampling from the prior/model
        H[t]<-H[t-1]+1
        eta_post[[t]]<-cbind(eta_post[[t]],rnorm(n))
        v[H[t-1]]<-rbeta(1,shape1=1,shape2=alpha)
        v<-c(v,1)
        w_post[[t]]<-rep(NA,H[t])
        w_post[[t]][1]<-v[1]
        for (h in 2:H[t]){
          w_post[[t]][h]<-v[h]*prod(1-v[1:(h-1)])  
        }
        theta_inv_post[[t]]<-c(theta_inv_post[[t]],theta_inf^(-1))
        Lambda_post[[t]]<-cbind(Lambda_post[[t]],rnorm(p,mean=0,sd=sqrt(theta_inf)))
      }
    }
    
    if (t %% 5000 == 0) {
      print(t)
    }
    
    if (t > N_burn && t %% thin == 0) {
      quad_Lambda <- quad_Lambda + Lambda_post[[t]] %*% t(Lambda_post[[t]]) / N_slice
      quad_eta <- quad_eta + eta_post[[t]] %*% t(eta_post[[t]]) / N_slice
    }
  }
  
  rm(Lambda_post, eta_post)
  
  # runtime <- proc.time()-t0
  # output<-list("y"=y,"my_seed"=my_seed,"N_sampl"=N_sampl,
  #              "alpha"=alpha,"a_sig"=a_sig,"b_sig"=b_sig,"a_theta"=a_theta,"b_theta"=b_theta,
  #              "theta_inf"=theta_inf,"start_adapt"=start_adapt,"Hmax"=Hmax,
  #              "alpha0"=alpha0,"alpha1"=alpha1,
  #              "H"=H,"Hstar"=Hstar,"Lambda_post"=Lambda_post,"eta_post"=eta_post,
  #              "theta_inv_post"=theta_inv_post,"w_post"=w_post,"z_post"=z_post,
  #              "inv_sigma_sq_post"=inv_sigma_sq_post,"runtime"=runtime)
  # if (is.matrix(eta0) && is.matrix(Lambda0)) {
  RV_Lambda <- coeffRV(quad_Lambda, Lambda0 %*% t(Lambda0))$rv
  RV_eta <- coeffRV(quad_eta, eta0 %*% t(eta0))$rv
  output <- list(RV_Lambda=RV_Lambda, RV_eta=RV_eta, 
                  k_est=get_mode(H[seq(N_burn + 1, N_sampl, thin)]))
  # } else {
  #   output <- list("quad_Lambda" = quad_Lambda, "quad_eta" = quad_eta, 
  #                  k_est = get_mode(H[seq(N_burn + 1, N_sampl, thin)]))
  # }
  return(output)
}