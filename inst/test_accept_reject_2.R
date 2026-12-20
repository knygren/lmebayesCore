## Does the accept-reject step actually reject, at the predicted rate, and is it
## needed for exactness?
##   setwd("C:/Rpackages/phi1d_prototypes"); source("test_accept_reject.R")
##
## Models and priors: Prior_Setup() on package data (ps_models.R). Each model is run
## untruncated and with a dispersion truncation of [0.5, 2] x the posterior median.

source("nig1d_prototype.R")
source("ps_models.R")
src <- readLines("exact_check.R")
eval(parse(text = src[seq_len(grep("^score <- function", src) - 1)]))   # exact_moments()
models <- ps_models()


run_case <- function(m, prior, label, n, seed, ...) {
  x <- m$x; y <- m$y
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
no_accept <- function(m, prior, label, n, seed, ...) {
  set.seed(seed)
  pre <- .nig1d_prepare(m$y, m$x, prior)
  env <- nig1d_envelope(pre, ...)
  k   <- sample.int(nrow(env$pieces), n, replace = TRUE, prob = env$prob)
  psi <- .nig1d_piece_draw_vec(env$pieces, k)
  ks  <- suppressWarnings(ks.test(psi, psi_cdf(pre)))
  cat(sprintf("%-34s cells=%3d  accept step OFF: KS p=%.2g  (a valid test must reject here)\n",
              label, env$cells, ks$p.value))
}

trunc_prior <- function(m) {        # [0.5, 2] x posterior median of sigma^2
  pre <- .nig1d_prepare(m$y, m$x, m$prior); med <- exp(-.nig1d_mode(pre, pre$eval))
  c(m$prior, list(disp_lower = 0.5 * med, disp_upper = 2 * med))
}

cat("== 1. default envelope (eps = 0.05): rare rejections, counted against prediction ==\n")
for (m in models) {
  cat(sprintf("-- %s (Prior_Setup pwt = %s)\n", m$label, format(m$pwt)))
  run_case(m, m$prior,        "   untruncated, default", n = 100000, seed = 1)
  run_case(m, trunc_prior(m), "   truncated,   default", n = 100000, seed = 2)
}

cat("\n== 2. deliberately coarse envelopes (no refinement, wide initial steps) ==\n")
for (m in models) {
  cat(sprintf("-- %s\n", m$label))
  for (h0 in c(1, 2, 3))
    run_case(m, m$prior, sprintf("   untruncated, eps=Inf, h0=%g", h0), n = 20000, seed = 10 + h0,
             eps = Inf, h0 = h0)
}
