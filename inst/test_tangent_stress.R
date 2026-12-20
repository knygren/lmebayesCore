## Stress test: acceptance and exactness as a function of the number of tangent points.
##   setwd("C:/Rpackages/phi1d_prototypes"); source("test_tangent_stress.R")
##
## For K = 1, 2, 3, 5, 9, 17, 33 equally spaced tangent points over psihat +/- 3 sd
## (no refinement, no tail extension; nig1d_envelope_fixed()), and both envelope
## versions, it reports:
##   expected acceptance  -- exact envelope area vs target area by quadrature
##   observed acceptance and rejections, with a binomial test against the expected rate
##   KS p-value of the phi draws against the exact (quadrature) CDF
##   max |z| of the posterior means (dispersion and coefficients) against exact moments
##   KS p-value with the accept step switched OFF (draws straight from the envelope),
##     shown when acceptance < 0.99: it must be tiny if the tests can detect a broken
##     accept step.
## Priors are tied to the data scale (Zellner-type, pwt = 0.01, as Prior_Setup does).

source("nig1d_prototype.R")
src <- readLines("exact_check.R")
eval(parse(text = src[seq_len(grep("^score <- function", src) - 1)]))   # exact_moments()

psi_cdf <- function(pre, lo = -12, hi = 12) {
  lo <- max(pre$psi_lo, lo); hi <- min(pre$psi_hi, hi)
  ps <- seq(lo, hi, length.out = 20001)
  l  <- vapply(ps, function(t) .nig1d_eval(pre, t)$ell, 0); w <- exp(l - max(l))
  cdf <- c(0, cumsum(diff(ps) * (w[-1] + w[-length(w)]) / 2)); approxfun(ps, cdf / max(cdf), rule = 2)
}

zellner_prior <- function(x, y, pwt = 0.01, n_prior_disp = 2) {
  fit <- lm.fit(x, y); s2 <- sum(fit$residuals^2) / max(nrow(x) - ncol(x), 1)
  list(mu = fit$coefficients, Sigma = s2 * solve(crossprod(x)) / pwt,
       shape = n_prior_disp, rate = n_prior_disp * s2)
}

models <- local({
  mt <- mtcars; mt$c_wt <- mt$wt - mean(mt$wt); mt$c_cyl <- mt$cyl - mean(mt$cyl)
  x1 <- model.matrix(~ c_wt + c_cyl, mt); y1 <- mt$mpg
  set.seed(42); n2 <- 60; p2 <- 40
  x2 <- cbind(1, matrix(rnorm(n2 * (p2 - 1)), n2)); y2 <- as.vector(x2 %*% rnorm(p2, sd = 0.5)) + rnorm(n2)
  set.seed(43); n3 <- 40; p3 <- 60
  x3 <- cbind(1, matrix(rnorm(n3 * (p3 - 1)), n3)); y3 <- as.vector(x3 %*% rnorm(p3, sd = 0.3)) + rnorm(n3)
  list(
    "mtcars (n=32, p=3)"        = list(x = x1, y = y1, prior = zellner_prior(x1, y1)),
    "simulated (n=60, p=40)"    = list(x = x2, y = y2, prior = zellner_prior(x2, y2)),
    ## p > n: no (X'X)^-1, so a ridge-type prior on the data scale
    "simulated p > n (n=40, p=60)" = list(x = x3, y = y3,
       prior = list(mu = c(mean(y3), rep(0, p3 - 1)), Sigma = diag(var(y3), p3),
                    shape = 2, rate = 2 * var(y3) / 4)))
})

stress <- function(m, label, K, version, n = 20000, seed = 1) {
  pre <- .nig1d_prepare(m$y, m$x, m$prior)
  env <- tryCatch(nig1d_envelope_fixed(pre, K, version = version), error = function(e) e)
  if (inherits(env, "error")) {
    cat(sprintf("  K=%2d %-11s  %s\n", K, version, conditionMessage(env))); return(invisible(NULL))
  }
  p_acc <- nig1d_expected_acceptance(pre, env)
  set.seed(seed)
  f <- rindepNormalGamma_phi1d(n, m$y, m$x, m$prior, version = version, envelope = env,
                               progbar = FALSE, verbose = FALSE)
  bt <- binom.test(f$rejections, sum(f$iters), p = 1 - p_acc)
  F  <- psi_cdf(pre)
  ks <- suppressWarnings(ks.test(log(1 / f$dispersion), F))$p.value
  ex <- exact_moments(pre, 4001)
  z  <- c((mean(f$dispersion) - ex$mean[1]) / (ex$sd[1] / sqrt(n)),
          sapply(seq_len(ncol(m$x)), function(j)
            (mean(f$coefficients[, j]) - ex$mean[j + 1]) / (ex$sd[j + 1] / sqrt(n))))
  ks_off <- NA_real_
  if (p_acc < 0.99) {
    set.seed(seed + 1000)
    k <- sample.int(nrow(env$pieces), n, replace = TRUE, prob = env$prob)
    ks_off <- suppressWarnings(ks.test(vapply(k, function(j) .nig1d_piece_draw(env$pieces[j, ]), 0), F))$p.value
  }
  cat(sprintf("  K=%2d %-11s  expected acc=%.4f  observed=%.4f  rejected=%6d (exp %8.1f, binom p=%.2f)  KS p=%.3f  max|z|=%.2f  KS p (accept OFF)=%s\n",
              K, version, p_acc, f$acceptance, f$rejections, sum(f$iters) * (1 - p_acc),
              bt$p.value, ks, max(abs(z)), if (is.na(ks_off)) "   -" else format(signif(ks_off, 2))))
  invisible(f)
}

for (nm in names(models)) {
  cat(sprintf("\n================ %s ================\n", nm))
  for (version in c("exponential", "gamma"))
    for (K in c(1, 2, 3, 5, 9, 17, 33)) stress(models[[nm]], nm, K, version)
}
cat("\nKS p (accept OFF) is shown only when expected acceptance < 0.99.\n")
