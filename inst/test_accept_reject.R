## Does the accept-reject step actually reject, at the predicted rate, and is it
## needed for exactness?
##   setwd("C:/Rpackages/phi1d_prototypes"); source("test_accept_reject.R")
##
## Data: mtcars, mpg ~ c_wt + c_cyl (centred), as in demo Ex_11. Prior: a
## Zellner-type stand-in for Prior_Setup(pwt = 0.01) -- mu = LS fit,
## Sigma = s2 (X'X)^-1 / 0.01 -- with shape = 2.162, rate = 7.658 and the dispersion
## truncation [3.829, 11.61] that glmbayes used in the comparison run. On a machine
## with glmbayes you can swap in the real Prior_Setup() values (see bottom).

source("nig1d_prototype.R")
src <- readLines("exact_check.R")
eval(parse(text = src[seq_len(grep("^score <- function", src) - 1)]))   # exact_moments()

mt <- mtcars; mt$c_wt <- mt$wt - mean(mt$wt); mt$c_cyl <- mt$cyl - mean(mt$cyl)
x <- model.matrix(~ c_wt + c_cyl, mt); y <- mt$mpg
fit <- lm.fit(x, y); s2 <- sum(fit$residuals^2) / (nrow(x) - ncol(x))
prior_trunc <- list(mu = fit$coefficients, Sigma = s2 * solve(crossprod(x)) / 0.01,
                    shape = 2.162, rate = 7.658, disp_lower = 3.829, disp_upper = 11.61)
prior_free  <- prior_trunc[c("mu", "Sigma", "shape", "rate")]          # no truncation

## exact CDF of psi by quadrature, and exact moments
psi_cdf <- function(pre) {
  lo <- if (is.finite(pre$psi_lo)) pre$psi_lo else -10
  hi <- if (is.finite(pre$psi_hi)) pre$psi_hi else 10
  ps <- seq(lo, hi, length.out = 20001)
  l  <- vapply(ps, function(t) .nig1d_eval(pre, t)$ell, 0); w <- exp(l - max(l))
  cdf <- c(0, cumsum(diff(ps) * (w[-1] + w[-length(w)]) / 2)); approxfun(ps, cdf / max(cdf), rule = 2)
}

run_case <- function(prior, label, n, seed, ...) {
  set.seed(seed)
  f <- rindepNormalGamma_phi1d(n, y, x, prior, progbar = FALSE, verbose = FALSE, ...)
  pre <- f$prepared; env <- f$envelope
  p_acc <- env$expected_acceptance
  ## rejections are Binomial(candidates, 1 - p_acc) given the candidate count
  bt <- binom.test(f$rejections, sum(f$iters), p = 1 - p_acc)
  F  <- psi_cdf(pre)
  ks <- suppressWarnings(ks.test(log(1 / f$dispersion), F))
  ex <- exact_moments(pre, 4001)
  z  <- c((mean(f$dispersion) - ex$mean[1]) / (ex$sd[1] / sqrt(n)),
          sapply(seq_len(ncol(x)), function(j)
            (mean(f$coefficients[, j]) - ex$mean[j + 1]) / (ex$sd[j + 1] / sqrt(n))))
  cat(sprintf("%-34s cells=%3d  expected acc=%.4f  observed acc=%.4f  rejections=%6d (expected %8.1f, binom p=%.2f)  KS p=%.3f  max|z mean|=%.2f\n",
              label, env$cells, p_acc, f$acceptance, f$rejections,
              sum(f$iters) * (1 - p_acc), bt$p.value, ks$p.value, max(abs(z))))
  invisible(f)
}

## proposals from the envelope with NO accept step: draws from the envelope itself
no_accept <- function(prior, label, n, seed, ...) {
  set.seed(seed)
  pre <- .nig1d_prepare(y, x, prior)
  env <- nig1d_envelope(pre, ...)
  k   <- sample.int(nrow(env$pieces), n, replace = TRUE, prob = env$prob)
  psi <- vapply(k, function(j) .nig1d_piece_draw(env$pieces[j, ]), 0)
  ks  <- suppressWarnings(ks.test(psi, psi_cdf(pre)))
  cat(sprintf("%-34s cells=%3d  accept step OFF: KS p=%.2g  (a valid test must reject here)\n",
              label, env$cells, ks$p.value))
}

cat("== 1. default envelope (eps = 0.05): rare rejections, counted against prediction ==\n")
run_case(prior_trunc, "truncated, default",   n = 200000, seed = 1)
run_case(prior_free,  "untruncated, default", n = 200000, seed = 2)

cat("\n== 2. deliberately coarse envelopes (no refinement, wide initial steps) ==\n")
for (h0 in c(1, 2, 3)) {
  run_case(prior_free,  sprintf("untruncated, eps=Inf, h0=%g", h0), n = 40000, seed = 10 + h0,
           eps = Inf, h0 = h0)
  run_case(prior_trunc, sprintf("truncated,   eps=Inf, h0=%g", h0), n = 40000, seed = 20 + h0,
           eps = Inf, h0 = h0)
}

cat("\n== 3. same coarse envelopes with the accept step switched off ==\n")
for (h0 in c(2, 3)) no_accept(prior_free, sprintf("untruncated, eps=Inf, h0=%g", h0),
                              n = 40000, seed = 30 + h0, eps = Inf, h0 = h0)

## With glmbayes installed, the real prior instead of the stand-in:
## ps <- glmbayes::Prior_Setup(mpg ~ c_wt + c_cyl, gaussian(), data = mt,
##                             intercept_source = "full_model", effects_source = "full_model")
## prior_free <- list(mu = ps$mu, Sigma = ps$Sigma, shape = ps$shape_ING, rate = ps$rate)
