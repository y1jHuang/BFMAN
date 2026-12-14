# Requires the following packages to be installed & attached:
#   magrittr      (%>%)
#   LaplacesDemon (rmvn)
#   FactoMineR    (coeffRV)
# and the helper functions in func_lib.R (update_scores, rpmom_post,
# ica_start, eval_scores). The package 'clue' is optional (exact column
# matching in eval_scores; a greedy match is used otherwise).
suppressMessages({
  library(magrittr)
  library(LaplacesDemon)
  library(FactoMineR)
})

# -----------------------------------------------------------------------------
# BFMAN Gibbs sampler (manuscript, Algorithm 1).
#
# Changes in the revision (manuscript, Sections 2.2 and 2.5):
#   * the upper bound on the number of factors is the argument K (default 10,
#     the starting value of the MGPS reference code); it no longer uses the
#     true Lambda0, which is now needed only to evaluate the fit;
#   * (Z[, h], eta[, h]) are updated jointly, factor by factor, with an exact
#     draw of the scores (update_scores() in func_lib.R). This replaces the
#     loop that drew all Z before the scores and refreshed each score with
#     one Metropolis step, which did not leave the posterior invariant;
#   * phi is drawn from the full conditional of the stated MGPS prior,
#     Ga((df + 1)/2, (df + tau_h lambda_jh^2)/2);
#   * optional ICA starting values (init = "ica"); see BFMAN_2chains();
#   * the output contains the posterior medians, the posterior inclusion
#     probabilities, theta_est, the retained columns (theta_est > c_thr) and,
#     when the truth is supplied, the evaluation metrics on the retained columns.
# The positional order of the original arguments (Y, num_iter, num_burn,
# thin, num_slice, eta0, Lambda0, Sigma0) is unchanged, so old calls such as
# BFMAN(Y, num_iter, num_burn, eta0 = ..., Lambda0 = ...) still work.
# -----------------------------------------------------------------------------
BFMAN <- function(Y, num_iter = 500, num_burn = 300, thin = 1, num_slice = NULL,
                  eta0 = NULL, Lambda0 = NULL, Sigma0 = NULL,
                  K = 10, init = c("zero", "ica"), c_thr = 0.05, verbose = TRUE){
  init <- match.arg(init)
  # Parameter initialization
  N <- nrow(Y)
  p <- ncol(Y)

  k_ast <- K # upper bound on the number of factors
  psi <- rep(1, k_ast) # dispersion parameter for pMOM density (one per factor)
  theta <- rep(0.5, k_ast)
  a_theta <- 1
  b_theta <- 5 # hyperparameter for the prior of theta (a_theta < b_theta, Prop. 2.6)
  a_sigma <- 1
  b_sigma <- 0.3
  a1 <- 2.1 # shape parameter for \delta_1 prior
  b1 <- 1 # rate parameter for \delta_1 prior
  a2 <- 3.1 # shape parameter for \delta_l prior
  b2 <- 1 # rate parameter for \delta_l prior
  df <- 3 # degree of freedom

  Z <- matrix(1, N, k_ast)
  eta <- matrix(0, nrow=N, ncol=k_ast)
  Lambda <- matrix(0, nrow=p, ncol=k_ast)
  if (init == "ica"){
    st <- ica_start(Y, k_ast)
    Lambda[, 1:st$m] <- st$Lambda
    eta[, 1:st$m] <- st$eta
  }
  Sigma_inv <- rgamma(p, shape=a_sigma, rate=b_sigma)
  phi <- rgamma(p*k_ast, shape=df/2, rate=df/2) %>% matrix(nrow=p, ncol=k_ast)
  delta <- c(rgamma(1, shape=a1, rate=b1), rgamma(k_ast-1, shape=a2, rate=b2))
  tau <- cumprod(delta)

  # Number of retained iterations
  if (is.null(num_slice)) num_slice <- sum(((num_burn + 1):num_iter) %% thin == 0)
  # A cube to store eta in each iteration after the burn-in phase
  cube_eta <- array(0, dim=c(N, k_ast, num_slice))
  # A cube to store Lambda in each iteration after the burn-in phase
  cube_Lambda <- array(0, dim=c(p, k_ast, num_slice))
  # Running sum of Z, for the posterior inclusion probabilities
  Z_sum <- matrix(0, N, k_ast)
  s <- 0
  # NOTE (removed): this function used to also maintain running averages
  #   Sigma_eta    <- Sigma_eta    + eta %*% t(eta) / num_slice        (N x N)
  #   Sigma_Lambda <- Sigma_Lambda + Lambda %*% t(Lambda) / num_slice  (p x p)
  # every retained iteration. Neither object is read anywhere afterwards --
  # the RV coefficients below are computed from the *median* cube_Lambda/cube_eta,
  # not from these running averages. For N in the thousands this N x N update
  # was the single most expensive line in the sampler and it did not
  # contribute to the final answer. Deleted; no output of BFMAN() depends on it.

  # Gibbs sampling
  for (iter in 1:num_iter){

    # Update (Z, eta): blocked, factor by factor, with an exact draw of the
    # scores (Algorithm 1; update_scores() in func_lib.R). The residual matrix
    # is updated incrementally inside, O(N*p) per factor.
    upd <- update_scores(Y, eta, Z, Lambda, Sigma_inv, theta, psi)
    eta <- upd$eta
    Z   <- upd$Z

    # Update theta & psi.
    # Because psi_h = 1/(3*theta_h) is imposed, theta_h is simultaneously the
    # Bernoulli mixing weight AND the pMOM scale parameter, so its exact full
    # conditional is
    #   p(theta_h | Z_h, eta_h) propto Beta(a_theta+n_h, b_theta+N-n_h)  x  theta_h^(3 n_h/2) exp(-1.5 S_h theta_h)
    # -- a Beta kernel times a Gamma kernel, not a plain Beta (n_h = #active
    # individuals on factor h, S_h = sum of their squared scores). We draw
    # from the Beta kernel as an independence-MH proposal and correct with the
    # Gamma-kernel ratio in the acceptance step; the Beta parts cancel exactly.
    # When n_h=0 the correction is a no-op (log_accept=0, always accepted).
    n_h <- colSums(Z)
    S_h <- colSums(eta^2)                      # = sum_{i: Z_ih=1} eta_ih^2, since eta is 0 wherever Z=0
    theta_cand <- rbeta(k_ast, n_h + a_theta, N - n_h + b_theta)
    theta_cand <- pmin(pmax(theta_cand, 1e-12), 1 - 1e-12)   # guard against log(0) = -Inf
    log_g      <- function(th) 1.5 * n_h * log(th) - 1.5 * S_h * th
    log_accept <- log_g(theta_cand) - log_g(theta)
    accept     <- log(runif(k_ast)) <= log_accept
    theta[accept] <- theta_cand[accept]
    psi <- 1 / 3 / theta

    # Update Lambda.
    # t(eta) %*% eta does not depend on j, so it is computed once per sweep.
    # The Lambda update is the most expensive block (p separate k x k Cholesky
    # decompositions), which is inherent to the model.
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

    # Update phi: full conditional of the stated MGPS prior,
    # phi_jh | - ~ Ga((df + 1)/2, (df + tau_h lambda_jh^2)/2).
    # (The MGPS reference code uses the rate df/2 + tau_h lambda_jh^2, which
    # corresponds to no joint prior; see the manuscript, Section 3.1.)
    # sweep() avoids the diag(tau) pitfall when k_ast = 1.
    rate_phi <- (df + sweep(Lambda^2, 2, tau, "*")) / 2
    phi <- matrix(rgamma(p*k_ast, shape=(df+1)/2, rate=as.vector(rate_phi)),
                  nrow=p, ncol=k_ast)

    # update delta & tau
    # (kept as a for-loop: delta[h]'s posterior depends on tau[h:k_ast],
    # which depends on delta[1:h] -- a genuinely sequential conjugate update)
    phiLambda <- apply(phi*Lambda^2, 2, sum) # the product of phi' and Lambda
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

    # Update Sigma (one vectorized rgamma call)
    res <- (Y - eta %*% t(Lambda))^2
    Sigma_inv <- rgamma(p, shape=a_sigma + N / 2, rate=b_sigma + 0.5 * colSums(res))

    if (iter > num_burn && iter %% thin == 0){
      s <- s + 1
      cube_Lambda[, , s] <- Lambda
      cube_eta[, , s] <- eta
      Z_sum <- Z_sum + Z
    }

    if (verbose && iter %% 1000 == 0){
      cat(iter)
      cat("\n")
    }
  }

  # Posterior summaries (elementwise posterior medians; manuscript, Section 2.4)
  Lambda_hat <- apply(cube_Lambda[, , 1:s, drop = FALSE], c(1, 2), median)
  eta_hat    <- apply(cube_eta[, , 1:s, drop = FALSE], c(1, 2), median)
  pip        <- Z_sum / s                           # posterior inclusion probabilities
  theta_col  <- colMeans(eta_hat != 0)              # proportion of non-zero medians, per column
  keep       <- which(theta_col > c_thr)            # retained factors (Section 2.5)

  out <- list(Lambda_hat = Lambda_hat, eta_hat = eta_hat, pip = pip,
              theta_est = sort(theta_col, decreasing = TRUE),  # sorted, as before
              theta_col = theta_col, keep = keep, k_est = length(keep),
              activity = sum(theta_col[keep]), init = init)

  # Evaluation against the truth (simulations only)
  if (!is.null(Lambda0) && !is.null(eta0)){
    # all K columns (as in the previous version)
    out$RV_Lambda_all <- coeffRV(Lambda_hat %*% t(Lambda_hat), Lambda0 %*% t(Lambda0))$rv
    out$RV_eta_all    <- coeffRV(eta_hat %*% t(eta_hat), eta0 %*% t(eta0))$rv
    if (length(keep) > 0){
      # retained columns (used in the manuscript)
      L <- Lambda_hat[, keep, drop = FALSE]
      E <- eta_hat[, keep, drop = FALSE]
      out$RV_Lambda <- coeffRV(L %*% t(L), Lambda0 %*% t(Lambda0))$rv
      out$RV_eta    <- coeffRV(E %*% t(E), eta0 %*% t(eta0))$rv
      ev <- eval_scores(L, pip[, keep, drop = FALSE], Lambda0, eta0)
      out$congruence <- ev$congruence
      out$auc        <- ev$auc
    } else {
      out$RV_Lambda <- NA
      out$RV_eta    <- NA
      out$congruence <- 0
      out$auc        <- 0.5
    }
  }
  out
}

# -----------------------------------------------------------------------------
# Two chains, one from the default start (Lambda = 0, eta = 0) and one from the
# ICA start, keeping the chain whose scores are sparser, i.e. with the smaller
# total activity sum(theta_est) over the retained columns: rotated local modes
# always have denser scores (manuscript, Section 2.2). A chain that retains no
# factor is selected only if both do. All other arguments are passed to BFMAN()
# (do not pass 'init').
# -----------------------------------------------------------------------------
BFMAN_2chains <- function(Y, ...){
  fit_zero <- BFMAN(Y, init = "zero", ...)
  fit_ica  <- BFMAN(Y, init = "ica", ...)
  if (fit_zero$k_est == 0) {
    pick_ica <- TRUE
  } else if (fit_ica$k_est == 0) {
    pick_ica <- FALSE
  } else {
    pick_ica <- fit_ica$activity < fit_zero$activity
  }
  best <- if (pick_ica) fit_ica else fit_zero
  best$activity_chains <- c(zero = fit_zero$activity, ica = fit_ica$activity)
  best$chosen <- if (pick_ica) "ica" else "zero"
  best
}
