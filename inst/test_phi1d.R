## Tests for phi1d_prototype.R
source("phi1d_prototype.R")

source("phi1d_test_helpers.R")

cat("== 1. per-phi quantities vs dense full system (weights + offset) ==\n")
sd1 <- sim_design(8, 4, weights = TRUE, offset = TRUE, seed = 3)
pre <- .phi1d_prepare(sd1$design, sd1$mpl, disp_prior)
for (psi in c(-2, 0, 1.3, 4)) {
  e <- .phi1d_eval(pre, psi); dr <- dense_ref(pre, sd1$design, psi)
  S <- e$Splus + pre$R0 * e$phi
  ## ell from dense is C - S/2 with C's R0 term folded into S; compare differences
  cat(sprintf("psi=%5.2f  dlogdetQ=%.1e  dS=%.1e  dtrQA=%.1e  drss=%.1e\n", psi,
              abs(.phi1d_eval(pre, psi)$C - ((pre$a + pre$N/2)*psi - (pre$b + pre$R0/2)*e$phi) + 0.5*dr$ldQ),
              abs(S - dr$S),
              abs((pre$a + pre$N/2 - (pre$b + pre$R0/2)*e$phi - e$Cp) * 2 / e$phi - dr$trQA),
              abs(e$Splus_p + pre$R0 - dr$rss)))
}
## ell differences between psi values must agree with the dense marginal
e1 <- .phi1d_eval(pre, -1); e2 <- .phi1d_eval(pre, 2)
d1 <- dense_ref(pre, sd1$design, -1); d2 <- dense_ref(pre, sd1$design, 2)
cat(sprintf("ell(2)-ell(-1): prototype %.10f  dense %.10f\n", e2$ell - e1$ell, d2$ell - d1$ell))
## ell' vs finite difference
h <- 1e-5; ps <- 0.7
fd <- (.phi1d_eval(pre, ps + h)$ell - .phi1d_eval(pre, ps - h)$ell) / (2 * h)
cat(sprintf("ell'(0.7): analytic %.8f  finite diff %.8f\n", .phi1d_eval(pre, ps)$ellp, fd))
## R0 against a direct per-group lm.wfit
R0d <- sum(sapply(split(seq_along(sd1$design$y), sd1$design$group), function(ix)
  sum(lm.wfit(sd1$design$D[ix, ], sd1$design$y[ix] - sd1$design$offset[ix],
              sd1$design$weights[ix])$residuals^2 * sd1$design$weights[ix])))
cat(sprintf("R0: prototype %.10f  lm.wfit %.10f\n", pre$R0, R0d))

cat("\n== 2. theta | phi draws vs dense posterior ==\n")
set.seed(5)
e <- .phi1d_eval(pre, 0.4, keep = TRUE); dr <- dense_ref(pre, sd1$design, 0.4)
dr_ord <- dr  # dense order: gamma (Pt), then b_1 (p), b_2 (p), ...
draws <- t(replicate(20000, { th <- .phi1d_draw_theta(pre, e); c(th$gamma, t(th$b)) }))
cat(sprintf("max |mean - dense mean| / sd: %.3f   max |cov - dense cov| / max|cov|: %.3f\n",
            max(abs(colMeans(draws) - dr$mean) / sqrt(diag(dr$cov))),
            max(abs(cov(draws) - dr$cov)) / max(abs(dr$cov))))

cat("\n== 3. envelopes: validity, acceptance, cells (both versions) ==\n")
grid_check <- function(pre, env) {
  lo <- min(env$grid) - 3; hi <- max(env$grid) + 3
  if (is.finite(pre$psi_lo)) lo <- max(lo, pre$psi_lo)
  if (is.finite(pre$psi_hi)) hi <- min(hi, pre$psi_hi)
  ps <- seq(lo, hi, length.out = 600)
  max(sapply(ps, function(t) .phi1d_eval(pre, t)$ell - phi1d_envelope_value(env, t)))
}
quad_accept <- function(pre, env) {
  ps <- seq(env$psihat - 14 * env$sd, env$psihat + 14 * env$sd, length.out = 801)
  if (is.finite(pre$psi_lo)) ps <- ps[ps >= pre$psi_lo]
  if (is.finite(pre$psi_hi)) ps <- ps[ps <= pre$psi_hi]
  l <- sapply(ps, function(t) .phi1d_eval(pre, t)$ell)
  Zl <- sum(diff(ps) * (exp(l[-1] - env$lmax) + exp(l[-length(l)] - env$lmax)) / 2)
  Zl / exp(env$log_Z - env$lmax)
}
cases <- list(c(20, 10), c(20, 3), c(50, 2), c(100, 1), c(200, 2))
for (cs in cases) {
  sdx <- sim_design(cs[1], cs[2], seed = 7)
  prx <- .phi1d_prepare(sdx$design, sdx$mpl, disp_prior)
  for (ver in c("gamma", "exponential")) {
    t0 <- proc.time()[3]
    env <- phi1d_envelope(prx, version = ver, eps = 0.05)
    cat(sprintf("%3dx%-2d N=%3d R0=%7.2f %-11s cells=%3d evals=%3d maxloss=%.3f accept=%.4f viol=%.1e (%.1fs)\n",
                cs[1], cs[2], prx$N, prx$R0, ver, env$cells, env$n_eval, env$max_loss,
                quad_accept(prx, env), grid_check(prx, env), proc.time()[3] - t0))
  }
}

cat("\n== 4. sampling: KS vs quadrature CDF; both versions agree ==\n")
ks_case <- function(J, nj, ver, n = 3000, seed = 11, gd = disp_prior) {
  sdx <- sim_design(J, nj, seed = 7)
  set.seed(seed)
  fit <- rLMMNormalGamma_phi1d(n, sdx$design, sdx$mpl, gd, version = ver)
  pre <- fit$prepared; env <- fit$envelope
  lo <- if (is.finite(pre$psi_lo)) pre$psi_lo else env$psihat - 14 * env$sd
  hi <- if (is.finite(pre$psi_hi)) pre$psi_hi else env$psihat + 14 * env$sd
  ps <- seq(lo, hi, length.out = 1501)
  l <- sapply(ps, function(t) .phi1d_eval(pre, t)$ell); wv <- exp(l - max(l))
  cdf <- c(0, cumsum(diff(ps) * (wv[-1] + wv[-length(wv)]) / 2)); cdf <- cdf / max(cdf)
  F <- approxfun(ps, cdf, rule = 2)
  ks <- suppressWarnings(ks.test(log(fit$phi), F))
  cat(sprintf("%3dx%-2d %-11s accept=%.3f  KS p=%.3f  mean sigma2=%.4f\n",
              J, nj, ver, fit$acceptance, ks$p.value, mean(fit$dispersion)))
  invisible(fit)
}
fg <- ks_case(20, 3, "gamma"); fe <- ks_case(20, 3, "exponential")
cat(sprintf("two-sample KS (gamma vs exponential draws of phi): p=%.3f\n",
            suppressWarnings(ks.test(fg$phi, fe$phi))$p.value))
ks_case(50, 2, "gamma"); ks_case(100, 1, "gamma")

cat("\n== 5. truncation: disp_lower/disp_upper ==\n")
ks_case(20, 3, "gamma", gd = list(shape = 0.01, rate = 0.01, disp_lower = 0.9, disp_upper = 1.6))
ks_case(20, 3, "exponential", gd = list(shape = 0.01, rate = 0.01, disp_lower = 0.9, disp_upper = 1.6))

cat("\n== 6. concentrated prior -> fixed-sigma2 posterior mean ==\n")
sdx <- sim_design(20, 3, seed = 7)
phi0 <- 1 / 0.8
set.seed(2)
fit <- rLMMNormalGamma_phi1d(4000, sdx$design, sdx$mpl, list(shape = 1e5, rate = 1e5 / phi0))
prx <- fit$prepared; drx <- dense_ref(prx, sdx$design, log(phi0))
cat(sprintf("sigma2 draws: mean %.4f sd %.4f (prior fixes ~0.8)\n",
            mean(fit$dispersion), sd(fit$dispersion)))
se <- sqrt(diag(drx$cov))[1:prx$P_total] / sqrt(4000)
cat("fixef mean (draws) :", round(colMeans(fit$fixef), 4), "\n")
cat("fixef mean (dense) :", round(drx$mean[1:prx$P_total], 4),
    "  (MC se", round(se, 4), ")\n")
