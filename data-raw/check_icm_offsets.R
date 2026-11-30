## Check of the a priori offsets in .rGLMM_icm_offsets (Proposition F.3)
## against the actual mean-mode offsets of toy ridge conditionals, by
## quadrature (q = 1) and grid integration (q = 2), for binomial logit and
## probit. Also checks the probit TD constant and that the legacy sqrt(q)
## route of .rGLMM_k_prop56 is unchanged.
##
## Sources the current R/rGLMM_reg.R into an environment whose parent is the
## installed lmebayesCore namespace (no compile needed). Run from the
## package root.

env <- new.env(parent = asNamespace("lmebayesCore"))
sys.source("R/rGLMM_reg.R", envir = env)

## --- TD constants ---------------------------------------------------------
td_probit <- env$.rGLMM_td_constant("probit")
cat(sprintf("TD probit = %.6f (theory ~0.296); TD logit = %.6f\n",
            td_probit, env$.rGLMM_td_constant("logit")))
eta <- seq(-8, 8, by = 1e-3)
fd3 <- function(f, h = 1e-3) (f(eta + 2 * h) - 2 * f(eta + h) +
                                2 * f(eta - h) - f(eta - 2 * h)) / (2 * h^3)
cat(sprintf("  finite-difference sup |l'''|: probit %.6f, logit %.6f\n",
            max(abs(fd3(function(e) stats::pnorm(e, log.p = TRUE)))),
            max(abs(fd3(function(e) stats::plogis(e, log.p = TRUE))))))

## --- legacy route ---------------------------------------------------------
leg <- env$.rGLMM_k_prop56(0.93, 3, 120, 0.01)
via <- env$.rGLMM_k_prop56(0.93, 3, 120, 0.01, g_bar = sqrt(0.93 * 120),
                           r_norm = 0)
cat(sprintf("legacy k = %d, G = %.6f; g_bar = sqrt(rho sum q): k = %d, G = %.6f\n",
            leg$k, leg$G, via$k, via$G))

## --- toy groups -----------------------------------------------------------
loglik <- function(beta, y, Z, link) {
  u <- ifelse(y == 1, 1, -1) * drop(Z %*% beta)
  if (link == "logit") sum(stats::plogis(u, log.p = TRUE))
  else sum(stats::pnorm(u, log.p = TRUE))
}
obs_curv <- function(beta, y, Z, link) {
  eta <- drop(Z %*% beta)
  u <- ifelse(y == 1, 1, -1) * eta
  w <- if (link == "logit") {
    stats::plogis(eta) * (1 - stats::plogis(eta))
  } else {
    lam <- exp(stats::dnorm(u, log = TRUE) - stats::pnorm(u, log.p = TRUE))
    lam * (u + lam)
  }
  crossprod(Z, w * Z)
}

make_group <- function(n, q, link) {
  Z <- if (q == 1) matrix(1, n, 1) else cbind(1, stats::rnorm(n))
  beta0 <- c(stats::rnorm(1, 0, 1.2), if (q == 2) stats::rnorm(1, 0, 0.8))
  inv <- if (link == "logit") stats::plogis else stats::pnorm
  y <- stats::rbinom(n, 1, inv(drop(Z %*% beta0)))
  list(Z = Z, y = y)
}

## Actual ||mean - mode||_{K_lo} of the ridge conditional
## (1 - rwt) l(beta) + rwt T_m(beta) - (beta - mu)' P_b (beta - mu) / 2,
## T_m the second-order Taylor expansion of l at the mode m, l'(m) =
## P_b (m - mu); m is then also the mode of the ridge conditional.
actual_offset <- function(g, link, mu, P_b, rwt) {
  q <- ncol(g$Z)
  nlp0 <- function(b) -(loglik(b, g$y, g$Z, link) -
                          0.5 * sum((b - mu) * (P_b %*% (b - mu))))
  m <- stats::optim(mu, nlp0, method = "BFGS",
                    control = list(reltol = 1e-14, maxit = 1000))$par
  C_Q <- obs_curv(m, g$y, g$Z, link)
  K_lo <- rwt * C_Q + P_b
  l_m <- loglik(m, g$y, g$Z, link)
  grad_m <- drop(P_b %*% (m - mu))
  lp <- function(b) {
    d <- b - m
    (1 - rwt) * (loglik(b, g$y, g$Z, link) - l_m) +
      rwt * (sum(grad_m * d) - 0.5 * sum(d * (C_Q %*% d))) -
      0.5 * sum((b - mu) * (P_b %*% (b - mu)))
  }
  sd <- sqrt(diag(solve(K_lo)))
  if (q == 1) {
    f <- function(x) vapply(x, function(b) exp(lp(b) - lp(m)), 0)
    lo <- m - 12 * sd; hi <- m + 12 * sd
    z0 <- stats::integrate(f, lo, hi, rel.tol = 1e-10)$value
    z1 <- stats::integrate(function(x) x * f(x), lo, hi,
                           rel.tol = 1e-10)$value
    mean_b <- z1 / z0
  } else {
    n_g <- 301
    g1 <- seq(m[1] - 10 * sd[1], m[1] + 10 * sd[1], length.out = n_g)
    g2 <- seq(m[2] - 10 * sd[2], m[2] + 10 * sd[2], length.out = n_g)
    pts <- as.matrix(expand.grid(g1, g2))
    lv <- apply(pts, 1, lp)
    w <- exp(lv - max(lv))
    mean_b <- colSums(pts * w) / sum(w)
  }
  d <- mean_b - m
  list(off = sqrt(sum(d * (K_lo %*% d))), C_Q = C_Q, K_lo = K_lo)
}

run_case <- function(link, q, J = 8, rwt = 0.25, n_range = c(3, 40)) {
  P_b <- if (q == 1) matrix(1 / 0.8) else solve(matrix(c(0.8, 0.1, 0.1, 0.3), 2))
  groups <- lapply(seq_len(J), function(j) {
    make_group(sample(n_range[1]:n_range[2], 1), q, link)
  })
  res <- lapply(groups, actual_offset, link = link, mu = rep(0, q),
                P_b = P_b, rwt = rwt)
  lev <- paste0("g", seq_len(J))
  n_j <- vapply(groups, function(g) nrow(g$Z), 0L)
  rate <- list(
    P11 = diag(q) + J * P_b,
    P22 = as.matrix(Matrix::bdiag(lapply(res, `[[`, "K_lo"))),
    P12 = do.call(cbind, rep(list(-P_b), J)),
    dims = list(p_re = q), lambda_star = 0.9
  )
  mode_w <- list(B_lik = stats::setNames(lapply(res, `[[`, "C_Q"), lev))
  design <- list(D = do.call(rbind, lapply(groups, `[[`, "Z")),
                 group = rep(lev, n_j))
  off <- env$.rGLMM_icm_offsets(rate, mode_w, design,
                                stats::binomial(link), rwt, lev)
  actual <- vapply(res, `[[`, 0, "off")
  data.frame(link = link, q = q, rwt = rwt, n = n_j, actual = actual,
             b_a = off$b_a, b_b = off$b_b, b_sqrt = off$b_sqrt,
             ok = actual <= off$b + 1e-6)
}

out <- do.call(rbind, list(
  run_case("logit", 1), run_case("probit", 1),
  run_case("logit", 2), run_case("probit", 2),
  run_case("logit", 1, rwt = 0.02), run_case("probit", 2, rwt = 0.75)
))
print(out, digits = 3)
cat(sprintf("\nall offsets within the bound: %s\n", all(out$ok)))
cat(sprintf("median actual / b: %.3g; share F.3(a) smallest: %.2f; F.3(b): %.2f\n",
            stats::median(out$actual / pmin(out$b_a, out$b_b, out$b_sqrt)),
            mean(out$b_a <= pmin(out$b_b, out$b_sqrt)),
            mean(out$b_b <= pmin(out$b_a, out$b_sqrt))))

## --- Monte Carlo certificate (Proposition F.4) ----------------------------
## Scalar logit toy, gamma and beta_i scalar, H_i = 1, Lambda = 1, mu = 0.
## Ridge conditionals at c centred at the conditional modes m_i (as
## .two_block_ridge_attach builds them), drawn with .rNormalGLM_cpp under the
## Gaussian ridge prior and weights 1 - rwt, as in .rGLMM_mc_certificate.
## The exact gradient -Lambda c + sum_i P_b (E[beta_i | c] - c) is by
## quadrature. Checks the MC error against p rho / M and the coverage of the
## F.4 bound on G (target at least 1 - alpha).
fam_fn <- get(".two_block_block1_glmbfamfunc", envir = env)(
  stats::binomial("logit")
)
rnormal_glm <- get(".rNormalGLM_cpp", envir = env)
mc_toy <- function(J = 8, rwt = 0.25, c0 = 0.3, P_b = 1 / 0.8) {
  groups <- lapply(seq_len(J), function(j) {
    make_group(sample(3:40, 1), 1, "logit")
  })
  parts <- lapply(groups, function(g) {
    nlp0 <- function(b) -(loglik(b, g$y, g$Z, "logit") -
                            0.5 * P_b * (b - c0)^2)
    m <- stats::optimize(nlp0, c0 + c(-20, 20), tol = 1e-12)$minimum
    C <- drop(obs_curv(m, g$y, g$Z, "logit"))
    s <- P_b * (m - c0)
    P <- P_b + rwt * C
    mu_r <- (P_b * c0 + rwt * (C * m + s)) / P
    l_m <- loglik(m, g$y, g$Z, "logit")
    lp <- function(b) (1 - rwt) * (loglik(b, g$y, g$Z, "logit") - l_m) -
      0.5 * P * (b - mu_r)^2
    f <- function(x) vapply(x, function(b) exp(lp(b) - lp(m)), 0)
    sd <- 1 / sqrt(P)
    lo <- m - 15 * sd; hi <- m + 15 * sd
    mean_b <- stats::integrate(function(x) x * f(x), lo, hi,
                               rel.tol = 1e-11)$value /
      stats::integrate(f, lo, hi, rel.tol = 1e-11)$value
    list(g = g, P = P, mu_r = mu_r, mean_b = mean_b, C = C)
  })
  P0 <- 1 + J * P_b
  rho <- sum(vapply(parts, function(z) P_b^2 / (P_b + rwt * z$C), 0)) / P0
  g_exact <- -c0 + sum(vapply(parts, function(z) P_b * (z$mean_b - c0), 0))
  draw_g <- function(M) {
    bbar <- vapply(parts, function(z) {
      out <- rnormal_glm(
        n = M, y = as.numeric(z$g$y), x = z$g$Z, mu = z$mu_r,
        P = matrix(z$P), offset = numeric(nrow(z$g$Z)),
        wt = rep(1 - rwt, nrow(z$g$Z)), dispersion = 1,
        f2 = fam_fn$f2, f3 = fam_fn$f3, start = z$mu_r,
        family = "binomial", link = "logit", Gridtype = 2L,
        n_envopt = -1L, use_parallel = TRUE, use_opencl = FALSE,
        verbose = FALSE
      )
      mean(out$coefficients[, 1])
    }, 0)
    -c0 + sum(P_b * (bbar - c0))
  }
  list(P0 = P0, rho = rho, g_exact = g_exact, draw_g = draw_g)
}

toy <- mc_toy()
p <- 1
alpha <- 0.05
G_exact <- abs(toy$g_exact) / sqrt(toy$P0) / sqrt(1 - toy$rho)
D_of <- function(G) (G + sqrt(G^2 + 4 * p)) / (2 * sqrt(1 - toy$rho))
cat(sprintf(paste0("\nF.4 toy: rho = %.4f, exact ||g||_{P0^-1} = %.4g, ",
                   "exact G = %.4g, exact-gradient D = %.4g\n"),
            toy$rho, abs(toy$g_exact) / sqrt(toy$P0), G_exact, D_of(G_exact)))

M <- 2000L
reps <- 60L
g_hat <- vapply(seq_len(reps), function(r) toy$draw_g(M), 0)
mse <- mean((g_hat - toy$g_exact)^2) / toy$P0
G_f4 <- (abs(g_hat) / sqrt(toy$P0) + sqrt(p * toy$rho / (alpha * M))) /
  sqrt(1 - toy$rho)
cat(sprintf(paste0("  M = %d, %d reps: E||g_hat - g||^2 = %.3g vs p rho / M ",
                   "= %.3g; F.4 bound covers exact G in %.0f%% (target >= ",
                   "%.0f%%)\n"),
            M, reps, mse, p * toy$rho / M, 100 * mean(G_f4 >= G_exact),
            100 * (1 - alpha)))

for (M in c(1000L, 10000L, 100000L)) {
  gh <- toy$draw_g(M)
  G <- (abs(gh) / sqrt(toy$P0) + sqrt(p * toy$rho / (alpha * M))) /
    sqrt(1 - toy$rho)
  cat(sprintf("  M = %6d: D_F4 = %.4g (exact-gradient D %.4g)\n",
              M, D_of(G), D_of(G_exact)))
}

## Option validation of the certificate settings
env2 <- new.env(parent = asNamespace("lmebayesCore"))
sys.source("R/two_block_measurement_prior.R", envir = env2)
s <- env2$.two_block_mc_certificate_settings()
cat(sprintf("\ndefault settings: method %s, M %d, alpha %g\n",
            s$method, s$M, s$alpha))
op <- options(lmebayesCore.mc_alpha = 1.5)
bad <- tryCatch(env2$.two_block_mc_certificate_settings(),
                error = function(e) conditionMessage(e))
options(op)
cat(sprintf("alpha = 1.5 rejected: %s\n", is.character(bad)))
