## Exact posterior moments for the independent Normal-Gamma model, by 1-D quadrature
## over psi = log(phi), and a check of both samplers against them.
##
## Run after compare_with_glmbayes.R in the same session (uses r_dob, r_dob10, r_mt):
##   source("exact_check.R")
##
## Given phi, beta is exactly Gaussian with mean mu + B z*(phi) and covariance
## B diag(1/(1 + phi lambda)) B' (see nig1d_prototype.R). So, with posterior weights
## of psi from the exact marginal (truncated to the bounds glmbayes used),
##   E[beta]   = E_psi[ m(psi) ],   Var[beta] = E_psi[ v(psi) ] + Var_psi[ m(psi) ],
## and the dispersion moments are moments of exp(-psi). No sampling is involved.

exact_moments <- function(pre, n_grid = 20001, center = NULL, sd = NULL) {
  ## grid: the truncation bounds, else posterior mode +/- 30 sd
  if (is.null(center)) {
    center <- .nig1d_mode(pre, pre$eval)
    h <- 1e-4; c2 <- -(pre$eval(center + h)$ellp - pre$eval(center - h)$ellp) / (2 * h)
    sd <- 1 / sqrt(max(c2, 1e-12))
  }
  lo <- max(pre$psi_lo, center - 30 * sd); hi <- min(pre$psi_hi, center + 30 * sd)
  ps <- seq(lo, hi, length.out = n_grid)
  ell <- .nig1d_ell_vec(pre, ps)
  w <- exp(ell - max(ell)) * c(0.5, rep(1, n_grid - 2), 0.5); w <- w / sum(w)   # trapezoid
  phi <- exp(ps); den <- 1 + outer(phi, pre$lambda)
  zs  <- (phi * rep(pre$t, each = n_grid)) / den                   # E[z | psi]
  M   <- zs %*% t(pre$B)                                           # E[beta | psi] - mu
  m1  <- pre$mu + colSums(w * M)
  v   <- as.vector(pre$B^2 %*% colSums(w / den))                   # E[diag Var(beta | psi)]
  m2  <- v + colSums(w * sweep(M, 2, pre$mu, "+")^2)
  d1 <- sum(w * exp(-ps)); d2 <- sum(w * exp(-2 * ps))
  data.frame(param = c("dispersion", pre$coef_names),
             mean = c(d1, m1), sd = sqrt(pmax(c(d2 - d1^2, m2 - m1^2), 0)))
}

## exact CDF of psi by quadrature over the same window
psi_cdf <- function(pre, n_grid = 20001) {
  center <- .nig1d_mode(pre, pre$eval)
  h <- 1e-4; sd <- 1 / sqrt(max(-(pre$eval(center + h)$ellp - pre$eval(center - h)$ellp) / (2 * h), 1e-12))
  lo <- max(pre$psi_lo, center - 30 * sd); hi <- min(pre$psi_hi, center + 30 * sd)
  ps <- seq(lo, hi, length.out = n_grid); l <- .nig1d_ell_vec(pre, ps); w <- exp(l - max(l))
  cdf <- c(0, cumsum(diff(ps) * (w[-1] + w[-n_grid]) / 2)); approxfun(ps, cdf / max(cdf), rule = 2)
}

score <- function(draws, ex_mean, ex_sd) {
  n <- length(draws)
  c(z_mean = (mean(draws) - ex_mean) / (ex_sd / sqrt(n)),
    sd_ratio = sd(draws) / ex_sd,
    z_sd = (sd(draws) / ex_sd - 1) / sqrt(1 / (2 * n)))   # approx SE of sd ratio
}

check_fit <- function(r, label) {
  pre <- r$phi1d$prepared
  ex  <- exact_moments(pre)
  out <- do.call(rbind, lapply(seq_len(nrow(ex)), function(k) {
    g <- if (k == 1) r$glmbayes$dispersion else r$glmbayes$coefficients[, k - 1]
    f <- if (k == 1) r$phi1d$dispersion    else r$phi1d$coefficients[, k - 1]
    sg <- score(g, ex$mean[k], ex$sd[k]); sf <- score(f, ex$mean[k], ex$sd[k])
    data.frame(param = ex$param[k], exact_mean = ex$mean[k], exact_sd = ex$sd[k],
               glmb_z_mean = sg[["z_mean"]], glmb_sd_ratio = sg[["sd_ratio"]], glmb_z_sd = sg[["z_sd"]],
               phi1d_z_mean = sf[["z_mean"]], phi1d_sd_ratio = sf[["sd_ratio"]], phi1d_z_sd = sf[["z_sd"]])
  }))
  cat(sprintf("\n================ %s: samplers vs exact (quadrature) ================\n", label))
  print(format(out, digits = 4), row.names = FALSE)
  invisible(out)
}

cat("z_mean, z_sd: Monte Carlo z-scores against the exact value (|z| > 3 = disagreement).\n")
cat("sd_ratio: sampler sd / exact sd.\n")
ex_dob   <- check_fit(r_dob,   "Dobson, Prior_Setup defaults (Ex_03)")
ex_dob10 <- check_fit(r_dob10, "Dobson, full_model (Ex_10)")
ex_mt    <- check_fit(r_mt,    "mtcars, full_model (Ex_11)")
