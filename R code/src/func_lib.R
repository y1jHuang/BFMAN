# Density of pMOM distribution
pmom <- function(x, psi=0.01, Log=T){
  if(Log){
    - 0.5 * log(2 * pi) - 1.5 * log(psi) - 0.5 * x^2 / psi + log(x^2)
  } else {
    (2 * pi)^(-0.5) * psi^(-1.5) * exp(-0.5 * x^2 / psi) * x^2
  }
}

# Posterior of eta
# (no longer used by BFMAN(): the scores are now drawn exactly by rpmom_post())
pos_eta <- function(x, a=1, b=0, log=T){
  if(log){
    - a * (x + b/a)^2 + log(x^2)
  } else {
    exp(- a * (x + b/a)^2) * x^2
  }
}

# Get mode from a vector
get_mode <- function(x){
  uniq_vals <- unique(x)
  freq <- tabulate(match(x, uniq_vals))
  uniq_vals[which.max(freq)]
}

# Metropolis-Hastings algorithm
# (no longer used by BFMAN() or by data_gen.R; kept for reference)
MH <- function(init=0, M=200, num_burn=100, step_size=0.1, func, ...){
  param <- c(init, rep(0, M-1))
  for(i in 2:M){
    cand <- rnorm(n=1, mean=param[i-1], sd=step_size)
    r <- exp(func(cand, ...) - func(param[i-1], ...))
    u <- runif(1, 0, 1)
    z <- u <= r
    param[i] <- z * cand + (1-z) * param[i-1]
  }
  return(param[M])
}

# Vectorized Metropolis-Hastings: runs length(init) independent scalar chains
# in parallel (elementwise). Valid whenever the targets are conditionally
# independent given the arguments passed in '...', which is the case for
# eta[,k] across individuals i=1,...,N (each y_i depends only on its own
# eta_i, so their full conditionals factorize). Same math as calling MH()
# once per element; just avoids the per-element R-level loop overhead.
# (no longer used by BFMAN(); see update_scores() below)
MH_vec <- function(init, M=200, step_size=0.1, func, ...){
  cur <- init
  n <- length(cur)
  for (m in 2:M){
    cand <- cur + rnorm(n, mean=0, sd=step_size)
    log_r <- func(cand, ...) - func(cur, ...)
    accept <- log(runif(n)) <= log_r
    cur[accept] <- cand[accept]
  }
  return(cur)
}

# Approach to solve orthogonal procrustes problem
OP <- function(L_list, tol=10^-5, itermax=50){
  iter <- 1
  L_ast <- L_list[[length(L_list)]]
  repeat {
    if (iter > itermax) break
    L_tild <- sapply(L_list, 
                     function(L, L_ast){
                       s <- svd(t(L) %*% L_ast)
                       return(L %*% s$u %*% t(s$v))},
                     L_ast) %>% t %>%
      apply(2, mean) %>% 
      matrix(nrow(L_ast), ncol(L_ast))
    dist <- norm(L_tild - L_ast, type="F")
    iter <- iter + 1
    L_ast <- L_tild
    if (dist <= tol) break
  }
  return(L_tild)
}


# =============================================================================
# NEW (revision): exact samplers for the pMOM distribution
# (manuscript, Lemma 2.1 and Corollary 2.2)
# =============================================================================

# Exact draw from f(x) proportional to x^2 N(x; m, v), the full conditional of
# a pMOM-slab score given Z = 1. Write x = m + e. Then |e| is half-normal with
# sd sqrt(v) with probability m^2 / (m^2 + v), and sqrt(v) * chi_3 (Maxwell)
# otherwise; given |e| = r, e > 0 with probability (r + m)^2 / (2 (r^2 + m^2)).
# Vectorised over m; v may be a scalar or a vector of the same length as m.
rpmom_post <- function(m, v){
  n    <- length(m)
  v    <- rep_len(v, n)
  sd   <- sqrt(v)
  half <- runif(n) < m^2 / (m^2 + v)
  r    <- ifelse(half, sd * abs(rnorm(n)), sd * sqrt(rchisq(n, df = 3)))
  pp   <- (r + m)^2 / (2 * (r^2 + m^2))
  pp[!is.finite(pp)] <- 0.5                      # only if r = m = 0 (probability zero)
  m + ifelse(runif(n) < pp, 1, -1) * r
}

# Exact pMOM(psi) draws: a symmetrised Maxwell variable, sign * sqrt(psi) * chi_3
# (Corollary 2.2). Used by data_gen.R instead of a Metropolis chain.
rpmom <- function(n, psi){
  sample(c(-1, 1), n, replace = TRUE) * sqrt(psi) * sqrt(rchisq(n, df = 3))
}


# =============================================================================
# NEW (revision): blocked update of the indicators and the scores
# (manuscript, Algorithm 1)
# =============================================================================
# For each factor h in turn:
#   (i)   draw Z[, h] with eta[, h] integrated out (Bayes factor T_ih);
#   (ii)  draw eta[, h] EXACTLY from its full conditional given Z[, h];
#   (iii) update the residuals before moving to factor h + 1.
# Steps (i)-(ii) are an exact draw from the joint full conditional of
# (Z[, h], eta[, h]), so the update leaves the posterior invariant
# (Proposition C.1). Drawing all Z before the scores, or refreshing eta by a
# Metropolis step after a collapsed draw of Z, does not.
update_scores <- function(Y, eta, Z, Lambda, Sigma_inv, theta, psi){
  N <- nrow(Y)
  R <- Y - eta %*% t(Lambda)                       # residuals with all factors
  for (h in seq_len(ncol(Lambda))){
    w    <- Sigma_inv * Lambda[, h]
    quad <- sum(Lambda[, h] * w)                   # lambda_h' Sigma^{-1} lambda_h
    A    <- quad + 1 / psi[h]                      # precision of the full conditional
    B    <- as.vector(R %*% w) + eta[, h] * quad   # partial residuals excluding factor h
    logT <- -1.5 * log(A * psi[h]) + log1p(B^2 / A) + B^2 / (2 * A)   # log Bayes factor
    Z[, h] <- rbinom(N, 1, plogis(log(theta[h]) - log1p(-theta[h]) + logT))
    new <- numeric(N)
    on  <- Z[, h] == 1
    if (any(on)) new[on] <- rpmom_post(B[on] / A, 1 / A)
    R <- R - outer(new - eta[, h], Lambda[, h])
    eta[, h] <- new
  }
  list(eta = eta, Z = Z)
}


# =============================================================================
# NEW (revision): ICA starting values (manuscript, Section 2.2)
# =============================================================================
# Symmetric FastICA (logcosh contrast) on the leading principal components;
# their number m is chosen by the largest ratio of consecutive eigenvalues
# among the first K. Returns loadings (p x m) and unit-variance scores (n x m)
# to fill the first m columns of (Lambda, eta). Identification rests on the
# non-Gaussianity of the scores, so this start avoids the rotated local modes
# that can be reached from Lambda = 0.
ica_start <- function(Y, K, maxit = 1000, tol = 1e-7){
  n  <- nrow(Y)
  Yc <- scale(Y, center = TRUE, scale = FALSE)
  sv <- svd(Yc)
  ev <- sv$d^2 / n
  Kc <- min(K, length(ev) - 1)
  m  <- which.max(ev[1:Kc] / ev[2:(Kc + 1)])
  W  <- sv$u[, 1:m, drop = FALSE] * sqrt(n)        # whitened components
  R  <- qr.Q(qr(matrix(rnorm(m * m), m, m)))       # random orthogonal start
  for (it in seq_len(maxit)){
    G  <- tanh(W %*% R)
    Rn <- crossprod(W, G) / n - sweep(R, 2, colMeans(1 - G^2), "*")
    s  <- svd(Rn)
    Rn <- s$u %*% t(s$v)                           # symmetric decorrelation
    done <- max(abs(abs(colSums(Rn * R)) - 1)) < tol
    R  <- Rn
    if (done) break
  }
  S <- W %*% R                                     # unit-variance sources
  list(Lambda = crossprod(Yc, S) / n, eta = S, m = m)
}


# =============================================================================
# NEW (revision): evaluation helpers for the simulation study
# =============================================================================

# AUC by the rank (Mann-Whitney) formula
auc_rank <- function(score, label){
  label <- as.logical(label)
  n1 <- sum(label)
  n0 <- sum(!label)
  if (n1 == 0 || n0 == 0) return(NA_real_)
  r <- rank(score)
  (sum(r[label]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

# Match true columns to estimated columns by maximum total similarity.
# C is (estimated columns) x (true columns); returns, for each true column, the
# index of the matched estimated column (NA if unmatched). Uses the Hungarian
# algorithm from the 'clue' package when available, a greedy match otherwise.
match_cols <- function(C){
  kh <- nrow(C)
  k0 <- ncol(C)
  idx <- rep(NA_integer_, k0)
  if (requireNamespace("clue", quietly = TRUE)){
    n <- max(kh, k0)
    M <- matrix(0, n, n)
    M[1:kh, 1:k0] <- C
    a <- as.vector(clue::solve_LSAP(M, maximum = TRUE))
    for (i in seq_len(kh)){
      if (a[i] <= k0) idx[a[i]] <- i
    }
  } else {
    Cw <- C
    for (s in seq_len(min(kh, k0))){
      w <- which(Cw == max(Cw), arr.ind = TRUE)[1, ]
      idx[w[2]] <- w[1]
      Cw[w[1], ] <- -Inf
      Cw[, w[2]] <- -Inf
    }
  }
  idx
}

col_normalise <- function(M){
  sweep(M, 2, pmax(sqrt(colSums(M^2)), 1e-12), "/")
}

# BFMAN: mean absolute Tucker congruence between the (unrotated) retained
# loading columns and the true ones after signed-permutation matching, and AUC
# of the posterior inclusion probabilities for the true non-zero scores.
# Unmatched true columns count as congruence 0 and AUC 0.5.
eval_scores <- function(Lhat, pip, Lambda0, eta0){
  k0   <- ncol(Lambda0)
  C    <- abs(crossprod(col_normalise(Lhat), col_normalise(Lambda0)))
  idx  <- match_cols(C)
  cong <- sapply(1:k0, function(h) if (is.na(idx[h])) 0 else C[idx[h], h])
  aucs <- sapply(1:k0, function(h){
    if (is.na(idx[h])) 0.5 else auc_rank(pip[, idx[h]], eta0[, h] != 0)
  })
  list(congruence = mean(cong), auc = mean(aucs, na.rm = TRUE), match = idx)
}

# MGPS / CUSP: loadings from a varimax rotation of the rank-k decomposition of
# the posterior mean of Lambda Lambda' (ELL, p x p), and two-stage regression
# scores from those loadings and the posterior mean of Sigma (vector or
# diagonal matrix). Requires MGPS() and CUSP() to return ELL and Sigma_hat.
eval_gaussian_fit <- function(ELL, Sigma_hat, Y, Lambda0, eta0){
  k0  <- ncol(Lambda0)
  e   <- eigen(ELL, symmetric = TRUE)
  L   <- e$vectors[, 1:k0, drop = FALSE] %*% diag(sqrt(pmax(e$values[1:k0], 0)), k0)
  Lv  <- unclass(stats::varimax(L)$loadings)
  C   <- abs(crossprod(col_normalise(Lv), col_normalise(Lambda0)))
  idx <- match_cols(C)
  Si  <- if (is.matrix(Sigma_hat)) 1 / diag(Sigma_hat) else 1 / Sigma_hat
  Fs  <- Y %*% (Si * Lv) %*% solve(diag(k0) + t(Lv) %*% (Si * Lv))
  cong <- sapply(1:k0, function(h) if (is.na(idx[h])) 0 else C[idx[h], h])
  aucs <- sapply(1:k0, function(h){
    if (is.na(idx[h])) 0.5 else auc_rank(abs(Fs[, idx[h]]), eta0[, h] != 0)
  })
  list(congruence = mean(cong), auc = mean(aucs, na.rm = TRUE))
}
