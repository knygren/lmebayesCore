## Helpers shared by the phi1d tests: simulated design in the lmebayes layout,
## and a dense reference for the full (gamma, b) system at a given phi.
## Simulated design in the lmebayes layout: random intercept + slope, one
## population-level coefficient per RE component (W[[k]] = column of ones).
sim_design <- function(J, nj, tau2 = c(1, 1), sigma2 = 1, seed = 1,
                       weights = FALSE, offset = FALSE) {
  set.seed(seed)
  N <- J * nj
  grp <- factor(rep(sprintf("g%03d", seq_len(J)), each = nj))
  x <- rnorm(N)
  D <- cbind("(Intercept)" = 1, x = x)
  gam <- c(1, 0.5)
  bj <- sweep(matrix(rnorm(J * 2), J, 2) %*% diag(sqrt(tau2)), 2, gam, "+")
  w <- if (weights) runif(N, 0.5, 2) else rep(1, N)
  o <- if (offset) rnorm(N, sd = 0.3) else rep(0, N)
  y <- rowSums(D * bj[as.integer(grp), ]) + o + rnorm(N, sd = sqrt(sigma2 / w))
  W <- list("(Intercept)" = matrix(1, J, 1, dimnames = list(NULL, "(Intercept)")),
            "x"           = matrix(1, J, 1, dimnames = list(NULL, "(Intercept)")))
  design <- list(y = y, D = D, group = grp, W = W, groupef.names = c("(Intercept)", "x"),
                 weights = w, offset = o)
  mpl <- list(group.Sigma = diag(tau2),
              pop.prior_list = list(
                "(Intercept)" = list(mu = 0, Sigma = matrix(100), dispersion = tau2[1]),
                "x"           = list(mu = 0, Sigma = matrix(100), dispersion = tau2[2])))
  list(design = design, mpl = mpl)
}
disp_prior <- list(shape = 0.01, rate = 0.01)

## Dense reference: the full (gamma, b) system for a given phi.
dense_ref <- function(pre, design, psi) {
  phi <- exp(psi); J <- pre$J; p <- pre$p_re; Pt <- pre$P_total; d <- Pt + J * p
  w <- design$weights; r <- design$y - design$offset
  X <- matrix(0, length(r), d)
  gi <- as.integer(design$group)
  for (i in seq_along(r)) X[i, Pt + (gi[i] - 1) * p + 1:p] <- design$D[i, ]
  P <- matrix(0, d, d); P[1:Pt, 1:Pt] <- pre$P_gamma
  for (j in 1:J) {
    H <- pre$grp[[j]]$H; bi <- Pt + (j - 1) * p + 1:p
    P[bi, bi] <- P[bi, bi] + diag(pre$Pb)
    P[bi, 1:Pt] <- P[bi, 1:Pt] - diag(pre$Pb) %*% H
    P[1:Pt, bi] <- P[1:Pt, bi] - t(H) %*% diag(pre$Pb)
    P[1:Pt, 1:Pt] <- P[1:Pt, 1:Pt] + t(H) %*% diag(pre$Pb) %*% H
  }
  mu0 <- c(pre$mu_gamma, as.vector(t(sapply(1:J, function(j)
    pre$grp[[j]]$H %*% pre$mu_gamma))))
  A <- crossprod(X, w * X); Q <- phi * A + P
  m <- solve(Q, phi * crossprod(X, w * r) + P %*% mu0)
  res <- r - X %*% m
  S <- phi * sum(w * res^2) + t(m - mu0) %*% P %*% (m - mu0)
  ## exact marginal log density of psi (up to a constant)
  ldQ <- as.numeric(determinant(Q)$modulus)
  N <- sum(w > 0)
  ell <- (pre$a + N / 2) * psi - pre$b * phi - 0.5 * ldQ - 0.5 * as.numeric(S)
  list(ldQ = ldQ, S = as.numeric(S), trQA = sum(diag(solve(Q, A))), ell = ell,
       mean = as.vector(m), cov = solve(Q), rss = sum(w * res^2))
}

