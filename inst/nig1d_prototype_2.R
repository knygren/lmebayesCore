## =============================================================================
## nig1d_prototype.R
##
## Prototype: exact iid sampling for the plain (non-hierarchical) Gaussian
## regression with an independent Normal-Gamma prior -- the model of
## glmbayes::rindepNormalGamma_reg() -- by drawing phi = 1/sigma^2 from its
## exact one-dimensional marginal and then beta | phi from its Gaussian.
## See PHI_1D_EXACT_SAMPLER_SPEC.md (same construction, theta = beta).
##
##   y | beta, phi ~ N(x beta + offset, 1 / (phi * weights))
##   beta ~ N(mu, Sigma)        phi ~ Gamma(shape, rate)   (independent)
##   optional truncation: disp_lower <= 1/phi <= disp_upper
##
## prior_list = list(mu, Sigma, shape, rate), as in dIndependent_Normal_Gamma().
##
## One-time work: Sigma = R'R (Cholesky), eigen(R A R') = U diag(lambda) U',
## with A = x' W x. In the coordinates beta = mu + B z, B = R'U, the prior is
## N(0, I) and the likelihood precision is phi * diag(lambda), so for every phi
##   log|Q(phi)| = -log|Sigma| + sum log(1 + phi lambda)
##   z*(phi)     = phi t / (1 + phi lambda),  t = B' x' W (y - offset - x mu)
##   S(phi)      = phi R0 + sum_{lambda>0} phi t^2 / (lambda (1 + phi lambda))
##   rss(phi)    = R0     + sum_{lambda>0} t^2 / (lambda (1 + phi lambda)^2)
##   (R0 = weighted LS residual; these forms have no cancellation at large phi)
##   tr(Q^-1 A)  = sum lambda / (1 + phi lambda)
## are O(p): evaluating the target at a candidate costs O(p), and an accepted
## draw beta = mu + B z costs O(p^2). No envelope over beta is ever built.
##
## Self-contained (base R + stats).
## =============================================================================

## ---- precomputation ---------------------------------------------------------------
.nig1d_prepare <- function(y, x, prior_list, offset = NULL, weights = 1,
                           disp_lower = NULL, disp_upper = NULL) {
  x <- as.matrix(x); n_obs <- nrow(x); p <- ncol(x)
  offset  <- if (is.null(offset)) rep(0, n_obs) else rep_len(as.numeric(offset), n_obs)
  weights <- rep_len(as.numeric(weights), n_obs)
  if (any(weights < 0)) stop("weights must be non-negative.", call. = FALSE)
  mu    <- as.numeric(prior_list$mu)
  Sigma <- as.matrix(prior_list$Sigma)
  shape <- as.numeric(prior_list$shape); rate <- as.numeric(prior_list$rate)
  if (!(shape > 0 && rate > 0)) stop("need shape > 0 and rate > 0.", call. = FALSE)
  if (is.null(disp_lower)) disp_lower <- prior_list$disp_lower
  if (is.null(disp_upper)) disp_upper <- prior_list$disp_upper
  lo <- if (is.null(disp_lower)) 0 else as.numeric(disp_lower)
  hi <- if (is.null(disp_upper)) Inf else as.numeric(disp_upper)
  if (!(lo >= 0 && hi > lo)) stop("need 0 <= disp_lower < disp_upper.", call. = FALSE)

  r  <- y - offset
  r0 <- r - as.vector(x %*% mu)
  A  <- crossprod(x, weights * x)
  R  <- chol(Sigma)                                   # Sigma = R'R
  eg <- eigen(R %*% A %*% t(R), symmetric = TRUE)
  lambda <- pmax(eg$values, 0)
  lambda[lambda <= 1e-12 * max(lambda)] <- 0          # exact zeros: null directions of x
  B  <- t(R) %*% eg$vectors                           # beta = mu + B z
  tt <- as.vector(crossprod(B, crossprod(x, weights * r0)))
  q0 <- sum(weights * r0^2)
  sw <- sqrt(weights)
  R0 <- sum(qr.resid(qr(sw * x), sw * r)^2)           # weighted LS residual (rank-safe)
  if (R0 < 1e-10 * sum(weights * r^2)) R0 <- 0

  pos <- lambda > 0
  pre <- list(p = p, mu = mu, B = B, lambda = lambda, t = tt, q0 = q0, pos = pos,
              logdetSigma = 2 * sum(log(diag(R))),
              N = sum(weights > 0), R0 = R0, a = shape, b = rate,
              psi_lo = if (is.finite(hi)) -log(hi) else -Inf,
              psi_hi = if (lo > 0) -log(lo) else Inf,
              coef_names = colnames(x))
  pre$eval <- function(psi) .nig1d_eval(pre, psi)
  pre
}

## ---- per-phi evaluation: O(p) ---------------------------------------------------
.nig1d_eval <- function(pre, psi) {
  phi <- exp(psi); lam <- pre$lambda; t <- pre$t
  den  <- 1 + phi * lam
  zs   <- phi * t / den                                # posterior mean in z-coordinates
  ldQ  <- -pre$logdetSigma + sum(log(den))
  ps_  <- pre$pos
  w2   <- t[ps_]^2 / lam[ps_]
  Sp   <- sum(phi * w2 / den[ps_])                     # S_+(phi)
  Spp  <- sum(w2 / den[ps_]^2)                         # S_+'(phi) = rss - R0
  rss  <- pre$R0 + Spp
  trQA <- sum(lam / den)
  a <- pre$a; b <- pre$b; R0 <- pre$R0; N <- pre$N
  C  <- (a + N / 2) * psi - (b + R0 / 2) * phi - 0.5 * ldQ
  Cp <- (a + N / 2) - (b + R0 / 2) * phi - 0.5 * phi * trQA
  list(psi = psi, phi = phi, zs = zs, den = den,
       C = C, Cp = Cp,
       V = C + (b + R0 / 2) * phi, Vp = Cp + (b + R0 / 2) * phi,
       Splus = Sp, Splus_p = Spp,
       ell = C - 0.5 * Sp,
       ellp = (a + N / 2) - b * phi - 0.5 * phi * (trQA + rss))
}

## ---- mode and scale (spec 5.1) ---------------------------------------------------
.nig1d_mode <- function(pre, ev) {
  lo <- max(pre$psi_lo, -30); hi <- min(pre$psi_hi, 30)
  f  <- function(t) ev(t)$ellp
  flo <- f(lo); fhi <- f(hi)
  if (flo <= 0) return(lo)            # target decreasing over the whole range
  if (fhi >= 0) return(hi)            # increasing over the whole range
  ## start from the Gibbs fixed point phi = (a+N/2)/(b + E[R|phi]/2), then
  ## safeguarded Newton (secant-free: ell'' by central difference) in [lo, hi]
  x <- min(max(log((pre$a + pre$N / 2) / (pre$b + pre$R0 / 2 + 1)), lo), hi)
  for (it in 1:100) {
    fx <- f(x)
    if (fx > 0) lo <- x else hi <- x
    if (abs(fx) < 1e-10 || hi - lo < 1e-12) break
    h  <- 1e-5
    d2 <- (f(x + h) - f(x - h)) / (2 * h)
    xn <- if (is.finite(d2) && d2 < 0) x - fx / d2 else (lo + hi) / 2
    if (!(xn > lo && xn < hi)) xn <- (lo + hi) / 2
    x <- xn
  }
  x
}

## ---- envelope pieces -------------------------------------------------------------
## A piece is c(lo, hi, beta, rho, alpha): log envelope = alpha + beta*psi - rho*e^psi
## on [lo, hi] (rho = 0 for the exponential version).

.log1mexp <- function(x) ifelse(x > -0.693, log(-expm1(x)), log1p(-exp(x)))

## log of int_{lo}^{hi} exp(alpha + beta psi - rho e^psi) dpsi
.nig1d_piece_logmass <- function(pc) {
  lo <- pc[1]; hi <- pc[2]; beta <- pc[3]; rho <- pc[4]; alpha <- pc[5]
  if (!(hi > lo)) return(-Inf)
  if (rho == 0) {                                   # exponential piece
    if (is.infinite(lo)) return(alpha + beta * hi - log(beta))
    if (is.infinite(hi)) return(alpha + beta * lo - log(-beta))
    z <- beta * (hi - lo)
    lw <- if (abs(z) < 1e-12) log(hi - lo) else
          if (z > 0) z + log(-expm1(-z)) - log(beta) else log(-expm1(z)) - log(-beta)
    return(alpha + beta * lo + lw)
  }
  ## Gamma kernel: substitute x = rho e^psi -> int x^(beta-1) e^-x dx / rho^beta
  xl <- if (is.infinite(lo)) 0 else rho * exp(lo)
  xh <- if (is.infinite(hi)) Inf else rho * exp(hi)
  if (xl < beta) {                                  # lower tail is accurate
    lph <- pgamma(xh, beta, log.p = TRUE)
    lpl <- if (xl == 0) -Inf else pgamma(xl, beta, log.p = TRUE)
    ld  <- lph + .log1mexp(lpl - lph)
  } else {                                          # upper tail is accurate
    lql <- pgamma(xl, beta, lower.tail = FALSE, log.p = TRUE)
    lqh <- if (is.infinite(xh)) -Inf else pgamma(xh, beta, lower.tail = FALSE, log.p = TRUE)
    ld  <- lql + .log1mexp(lqh - lql)
  }
  alpha + lgamma(beta) - beta * log(rho) + ld
}

## one draw of psi from a piece (inverse CDF)
.nig1d_piece_draw <- function(pc) {
  lo <- pc[1]; hi <- pc[2]; beta <- pc[3]; rho <- pc[4]
  lu <- log(runif(1))
  if (rho == 0) {
    if (is.infinite(lo)) return(hi + lu / beta)
    if (is.infinite(hi)) return(lo + lu / beta)
    z <- beta * (hi - lo)
    if (abs(z) < 1e-12) return(lo + exp(lu) * (hi - lo))
    return(lo + log1p(exp(lu) * expm1(z)) / beta)
  }
  xl <- if (is.infinite(lo)) 0 else rho * exp(lo)
  xh <- if (is.infinite(hi)) Inf else rho * exp(hi)
  if (xl < beta) {
    lph <- pgamma(xh, beta, log.p = TRUE)
    lpl <- if (xl == 0) -Inf else pgamma(xl, beta, log.p = TRUE)
    ld  <- lph + .log1mexp(lpl - lph)
    lp  <- if (is.infinite(lpl)) lu + ld else max(lpl, lu + ld) + log1p(exp(-abs(lpl - (lu + ld))))
    x   <- qgamma(lp, beta, log.p = TRUE)
  } else {
    lql <- pgamma(xl, beta, lower.tail = FALSE, log.p = TRUE)
    lqh <- if (is.infinite(xh)) -Inf else pgamma(xh, beta, lower.tail = FALSE, log.p = TRUE)
    ld  <- lql + .log1mexp(lqh - lql)
    lq  <- if (is.infinite(lqh)) lu + ld else max(lqh, lu + ld) + log1p(exp(-abs(lqh - (lu + ld))))
    x   <- qgamma(lq, beta, lower.tail = FALSE, log.p = TRUE)
  }
  log(min(max(x, xl), xh) / rho)
}

## ---- envelope construction (spec sections 4-5) -----------------------------------
## Cell [u, v]: s = S_+'(e^v); tilde-B = -(S_+ - s e^psi)/2 is decreasing on the cell.
##   gamma version:       tangents of V (= C + (b + R0/2) e^psi) at u and v,
##                        kernel rate rho = b + R0/2 + s/2
##   exponential version: tangents of C~ = C - s e^psi / 2 at u and v, rho = 0
## Loss bound: (slope_u - slope_v) (v - u)/4 + (B~(u) - B~(v)).
.nig1d_cell <- function(pu, pv, version, pre) {
  u <- pu$psi; v <- pv$psi
  s <- max(pv$Splus_p, 0)
  Bu <- -0.5 * (pu$Splus - s * pu$phi)
  Bv <- -0.5 * (pv$Splus - s * pv$phi)
  if (version == "gamma") {
    fu <- pu$V; fup <- pu$Vp; fv <- pv$V; fvp <- pv$Vp
    rho <- pre$b + pre$R0 / 2 + s / 2
  } else {
    fu <- pu$C - 0.5 * s * pu$phi; fup <- pu$Cp - 0.5 * s * pu$phi
    fv <- pv$C - 0.5 * s * pv$phi; fvp <- pv$Cp - 0.5 * s * pv$phi
    rho <- 0
  }
  loss <- (fup - fvp) * (v - u) / 4 + (Bu - Bv)
  x <- if (abs(fup - fvp) < 1e-14) v else
       ((fv - fvp * v) - (fu - fup * u)) / (fup - fvp)
  x <- min(max(x, u), v)
  list(loss = loss,
       pieces = rbind(c(u, x, fup, rho, fu - fup * u + Bu),
                      c(x, v, fvp, rho, fv - fvp * v + Bu)))
}

.nig1d_left_piece <- function(p0, version, pre) {
  if (is.finite(pre$psi_lo) && p0$psi <= pre$psi_lo + 1e-12) return(NULL)
  ## chord slope of the concave S_+ through the origin: S_+(phi) >= s phi for phi <= phi_0,
  ## so B~ = -(S_+ - s phi)/2 <= 0 on (-inf, psi_0], with equality at psi_0.
  s <- if (p0$phi > 0) max(p0$Splus / p0$phi, 0) else max(p0$Splus_p, 0)
  if (version == "gamma") {
    c(pre$psi_lo, p0$psi, p0$Vp, pre$b + pre$R0 / 2 + s / 2, p0$V - p0$Vp * p0$psi)
  } else {
    f <- p0$C - 0.5 * s * p0$phi; fp <- p0$Cp - 0.5 * s * p0$phi
    if (is.infinite(pre$psi_lo) && fp <= 0) return(c(-Inf, p0$psi, NA, 0, NA))  # not integrable yet
    c(pre$psi_lo, p0$psi, fp, 0, f - fp * p0$psi)
  }
}

.nig1d_right_piece <- function(pK, version, pre) {
  if (is.finite(pre$psi_hi) && pK$psi >= pre$psi_hi - 1e-12) return(NULL)
  BK <- -0.5 * pK$Splus              # B is decreasing on all of R
  if (version == "gamma") {
    c(pK$psi, pre$psi_hi, pK$Vp, pre$b + pre$R0 / 2, pK$V - pK$Vp * pK$psi + BK)
  } else {
    if (is.infinite(pre$psi_hi) && pK$Cp >= 0) return(c(pK$psi, Inf, NA, 0, NA))  # not integrable yet
    c(pK$psi, pre$psi_hi, pK$Cp, 0, pK$C - pK$Cp * pK$psi + BK)
  }
}

#' Build the envelope for psi = log(phi).
#' @param eps   refinement threshold on the per-cell loss bound (acceptance >= exp(-eps))
#' @param h0    initial step, in units of the target's sd at the mode
#' @param drop  tails: stop extending once the tail envelope mass is below exp(-drop)
#'              relative to the mode
#' @param top   refine only cells whose envelope comes within `top` of the mode value
nig1d_envelope <- function(pre, version = c("gamma", "exponential"),
                           eps = 0.05, h0 = 1, drop = 25, top = 20,
                           max_cells = 2000L) {
  version <- match.arg(version)
  n_eval <- 0L
  ev <- function(t) { n_eval <<- n_eval + 1L; pre$eval(t) }

  psihat <- .nig1d_mode(pre, ev)
  pm   <- ev(psihat); lmax <- pm$ell
  hh   <- 1e-4
  e1 <- ev(min(psihat + hh, pre$psi_hi)); e0 <- ev(max(psihat - hh, pre$psi_lo))
  curv <- -(e1$ellp - e0$ellp) / (e1$psi - e0$psi)
  sd   <- if (is.finite(curv) && curv > 0) 1 / sqrt(curv) else 0.1

  pts <- list(pm)
  tailmass <- function(pc) if (is.null(pc)) -Inf else
    if (anyNA(pc)) Inf else .nig1d_piece_logmass(pc) - lmax
  ## right extension
  t <- psihat; step <- h0 * sd
  repeat {
    if (is.finite(pre$psi_hi) && t >= pre$psi_hi - 1e-12) break
    t <- min(t + step, pre$psi_hi); p <- ev(t); pts[[length(pts) + 1L]] <- p
    if (p$ell <= lmax - drop) step <- 2 * step
    if (tailmass(.nig1d_right_piece(p, version, pre)) <= -drop) break
    if (t > psihat + 60) stop("right tail not integrable (rate b = 0 with an interpolating model?)",
                              call. = FALSE)
  }
  ## left extension
  t <- psihat; step <- h0 * sd
  repeat {
    if (is.finite(pre$psi_lo) && t <= pre$psi_lo + 1e-12) break
    t <- max(t - step, pre$psi_lo); p <- ev(t); pts[[length(pts) + 1L]] <- p
    if (p$ell <= lmax - drop) step <- 2 * step
    if (tailmass(.nig1d_left_piece(p, version, pre)) <= -drop) break
    if (t < psihat - 60) stop("left tail did not converge.", call. = FALSE)
  }
  ## refinement: bisect cells whose loss bound exceeds eps and that carry mass
  sort_pts <- function(P) P[order(vapply(P, `[[`, 0, "psi"))]
  repeat {
    pts <- sort_pts(pts); K <- length(pts)
    if (K - 1L >= max_cells) { warning("max_cells reached; envelope valid, acceptance lower.");
                               break }
    new <- list()
    for (i in seq_len(K - 1L)) {
      cl  <- .nig1d_cell(pts[[i]], pts[[i + 1L]], version, pre)
      if (cl$loss > eps && max(pts[[i]]$ell, pts[[i + 1L]]$ell) + cl$loss > lmax - top)
        new[[length(new) + 1L]] <- ev((pts[[i]]$psi + pts[[i + 1L]]$psi) / 2)
    }
    if (!length(new)) break
    pts <- c(pts, new)
  }
  pts <- sort_pts(pts); K <- length(pts)

  pieces <- list(.nig1d_left_piece(pts[[1L]], version, pre))
  max_loss <- 0
  for (i in seq_len(K - 1L)) {
    cl <- .nig1d_cell(pts[[i]], pts[[i + 1L]], version, pre)
    if (max(pts[[i]]$ell, pts[[i + 1L]]$ell) + cl$loss > lmax - top)
      max_loss <- max(max_loss, cl$loss)
    pieces[[length(pieces) + 1L]] <- cl$pieces
  }
  pieces[[length(pieces) + 1L]] <- .nig1d_right_piece(pts[[K]], version, pre)
  pieces <- do.call(rbind, pieces)
  colnames(pieces) <- c("lo", "hi", "beta", "rho", "alpha")
  pieces <- pieces[pieces[, "hi"] > pieces[, "lo"], , drop = FALSE]
  lm <- apply(pieces, 1, .nig1d_piece_logmass)
  list(version = version, pieces = pieces, logmass = lm,
       prob = exp(lm - max(lm)) / sum(exp(lm - max(lm))),
       log_Z = max(lm) + log(sum(exp(lm - max(lm)))),
       psihat = psihat, sd = sd, lmax = lmax, grid = vapply(pts, `[[`, 0, "psi"),
       cells = K - 1L, n_eval = n_eval, max_loss = max_loss,
       accept_bound = exp(-max_loss))
}

## log envelope at psi
nig1d_envelope_value <- function(env, psi) {
  P <- env$pieces
  i <- which(P[, "lo"] <= psi & psi <= P[, "hi"])[1L]
  if (is.na(i)) return(-Inf)
  P[i, "alpha"] + P[i, "beta"] * psi - P[i, "rho"] * exp(psi)
}

## ---- expected acceptance -----------------------------------------------------------
## P(accept) = (integral of the target) / (integral of the envelope). The envelope's
## integral is exact (env$log_Z); the target's is computed by quadrature over the grid
## range +/- 3 (beyond it the target is below exp(-25) of its maximum by construction).
nig1d_expected_acceptance <- function(pre, env, n_grid = 2001L) {
  lo <- max(pre$psi_lo, min(env$grid) - 3); hi <- min(pre$psi_hi, max(env$grid) + 3)
  ps <- seq(lo, hi, length.out = n_grid)
  l  <- .nig1d_ell_vec(pre, ps)
  w  <- exp(l - env$lmax)
  Zt <- sum(diff(ps) * (w[-1] + w[-n_grid]) / 2)
  Zt / exp(env$log_Z - env$lmax)
}

## ---- fixed-grid envelope (stress testing) -------------------------------------------
## Exactly K tangent points, equally spaced over psihat +/- span * sd (K = 1: the mode
## only), no tail extension and no refinement. Same cell and tail bounds as
## nig1d_envelope(), so it is a valid envelope for any K; only its tightness varies.
nig1d_envelope_fixed <- function(pre, K, span = 3, version = c("gamma", "exponential")) {
  version <- match.arg(version)
  n_eval <- 0L; ev <- function(t) { n_eval <<- n_eval + 1L; pre$eval(t) }
  psihat <- .nig1d_mode(pre, ev); pm <- ev(psihat)
  e1 <- ev(min(psihat + 1e-4, pre$psi_hi)); e0 <- ev(max(psihat - 1e-4, pre$psi_lo))
  sd <- 1 / sqrt(max(-(e1$ellp - e0$ellp) / (e1$psi - e0$psi), 1e-12))
  g  <- if (K == 1L) psihat else psihat + sd * seq(-span, span, length.out = K)
  g  <- sort(unique(pmin(pmax(g, pre$psi_lo), pre$psi_hi)))
  pts <- lapply(g, ev); Kp <- length(pts)
  lp <- .nig1d_left_piece(pts[[1L]], version, pre)
  if (!is.null(lp) && (anyNA(lp) || (lp[4] == 0 && lp[3] <= 0)))
    stop("left tail not integrable for this grid (exponential version: slope <= 0 at the first point)", call. = FALSE)
  pieces <- list(lp)
  if (Kp > 1L) for (i in seq_len(Kp - 1L))
    pieces[[length(pieces) + 1L]] <- .nig1d_cell(pts[[i]], pts[[i + 1L]], version, pre)$pieces
  rp <- .nig1d_right_piece(pts[[Kp]], version, pre)
  if (!is.null(rp) && anyNA(rp)) stop("right tail not integrable for this grid (exponential version: C' >= 0 at the last point)", call. = FALSE)
  pieces[[length(pieces) + 1L]] <- rp
  pieces <- do.call(rbind, pieces); colnames(pieces) <- c("lo", "hi", "beta", "rho", "alpha")
  pieces <- pieces[pieces[, "hi"] > pieces[, "lo"], , drop = FALSE]
  lm <- apply(pieces, 1, .nig1d_piece_logmass)
  list(version = version, pieces = pieces, logmass = lm,
       prob = exp(lm - max(lm)) / sum(exp(lm - max(lm))),
       log_Z = max(lm) + log(sum(exp(lm - max(lm)))),
       psihat = psihat, sd = sd, lmax = pm$ell, grid = g, cells = Kp - 1L,
       n_tangent = Kp, n_eval = n_eval, max_loss = NA_real_, accept_bound = NA_real_)
}

## ---- vectorized evaluation and sampling --------------------------------------------
## log target at a vector of psi values (same formulas as .nig1d_eval, all at once)
.nig1d_ell_vec <- function(pre, psi) {
  phi <- exp(psi); lam <- pre$lambda; pos <- pre$pos
  den <- 1 + outer(phi, lam)                                   # length(psi) x p
  w2  <- pre$t[pos]^2 / lam[pos]
  Sp  <- phi * as.vector((1 / den[, pos, drop = FALSE]) %*% w2)
  ldQ <- -pre$logdetSigma + rowSums(log(den))
  (pre$a + pre$N / 2) * psi - (pre$b + pre$R0 / 2) * phi - 0.5 * ldQ - 0.5 * Sp
}

## log envelope at a vector of psi values
.nig1d_env_vec <- function(env, psi) {
  P <- env$pieces
  i <- findInterval(psi, P[, "lo"], left.open = FALSE, rightmost.closed = TRUE)
  i[i < 1L] <- 1L
  P[i, "alpha"] + P[i, "beta"] * psi - P[i, "rho"] * exp(psi)
}

## draw psi for a vector of piece indices k (inverse CDF, vectorized)
.nig1d_piece_draw_vec <- function(P, k) {
  m <- length(k); out <- numeric(m); lu <- log(runif(m))
  lo <- P[k, "lo"]; hi <- P[k, "hi"]; be <- P[k, "beta"]; rho <- P[k, "rho"]
  lse <- function(a, b) pmax(a, b) + log1p(exp(-abs(a - b)))
  ## exponential pieces
  e <- rho == 0
  if (any(e)) {
    l <- lo[e]; h <- hi[e]; bb <- be[e]; u <- lu[e]; r <- numeric(sum(e))
    a <- is.infinite(l); c <- is.infinite(h); f <- !a & !c
    r[a] <- h[a] + u[a] / bb[a]
    r[c] <- l[c] + u[c] / bb[c]
    if (any(f)) {
      z <- bb[f] * (h[f] - l[f])
      r[f] <- ifelse(abs(z) < 1e-12, l[f] + exp(u[f]) * (h[f] - l[f]),
                     l[f] + log1p(exp(u[f]) * expm1(z)) / bb[f])
    }
    out[e] <- r
  }
  ## Gamma-kernel pieces
  g <- !e
  if (any(g)) {
    bb <- be[g]; rr <- rho[g]; u <- lu[g]
    xl <- ifelse(is.infinite(lo[g]), 0, rr * exp(lo[g]))
    xh <- ifelse(is.infinite(hi[g]), Inf, rr * exp(hi[g]))
    x <- numeric(sum(g)); low <- xl < bb
    if (any(low)) {
      lph <- pgamma(xh[low], bb[low], log.p = TRUE)
      lpl <- ifelse(xl[low] == 0, -Inf, pgamma(xl[low], bb[low], log.p = TRUE))
      ld  <- lph + .log1mexp(lpl - lph)
      lp  <- ifelse(is.infinite(lpl), u[low] + ld, lse(lpl, u[low] + ld))
      x[low] <- qgamma(lp, bb[low], log.p = TRUE)
    }
    if (any(!low)) {
      hi_ <- !low
      lql <- pgamma(xl[hi_], bb[hi_], lower.tail = FALSE, log.p = TRUE)
      lqh <- ifelse(is.infinite(xh[hi_]), -Inf, pgamma(xh[hi_], bb[hi_], lower.tail = FALSE, log.p = TRUE))
      ld  <- lql + .log1mexp(lqh - lql)
      lq  <- ifelse(is.infinite(lqh), u[hi_] + ld, lse(lqh, u[hi_] + ld))
      x[hi_] <- qgamma(lq, bb[hi_], lower.tail = FALSE, log.p = TRUE)
    }
    out[g] <- log(pmin(pmax(x, xl), xh) / rr)
  }
  out
}

## ---- main entry -------------------------------------------------------------------
#' Exact iid draws for y ~ N(x beta, sigma^2 / w), beta ~ N(mu, Sigma),
#' 1/sigma^2 ~ Gamma(shape, rate). Interface modelled on
#' glmbayes::rindepNormalGamma_reg().
#' @return list(coefficients = n x p, dispersion = sigma^2 draws, iters = proposals per
#'   accepted draw, envelope, acceptance)
rindepNormalGamma_phi1d <- function(n, y, x, prior_list, offset = NULL, weights = 1,
                                    family = gaussian(),
                                    version = c("gamma", "exponential"), eps = 0.05,
                                    progbar = TRUE, verbose = TRUE, max_proposals = 100L * n + 1000L,
                                    envelope = NULL, ...) {
  ## ... is passed to nig1d_envelope() (h0, drop, top, max_cells), e.g. to build a
  ## deliberately coarse envelope when testing the accept-reject step.
  version <- match.arg(version)
  if (!identical(family$family, "gaussian") || !identical(family$link, "identity")) {
    stop("rindepNormalGamma_phi1d(): gaussian(identity) only -- beta | phi must be exactly ",
         "Gaussian for the 1-D construction.", call. = FALSE)
  }
  ## prior_list as in rindepNormalGamma_reg(): mu, Sigma, shape, rate,
  ## optional disp_lower / disp_upper (max_disp_perc is not used: no truncation
  ## is needed for the envelope here; pass disp_lower/disp_upper to truncate).
  pre <- .nig1d_prepare(y, x, prior_list, offset, weights)
  if (verbose) message(sprintf("phi1d: building envelope (n_obs = %d, p = %d) ...", pre$N, pre$p))
  t_env <- proc.time()[["elapsed"]]
  env <- if (is.null(envelope)) nig1d_envelope(pre, version = version, eps = eps, ...) else envelope
  env$expected_acceptance <- nig1d_expected_acceptance(pre, env)
  if (verbose) message(sprintf(
    "phi1d: envelope ready in %.2fs: %d cells, %d target evaluations; acceptance: guaranteed >= %.4f, expected %.4f (quadrature)",
    proc.time()[["elapsed"]] - t_env, env$cells, env$n_eval, env$accept_bound, env$expected_acceptance))

  ## Candidates are proposed and tested in batches; every step is vectorized.
  psi_acc <- numeric(0); n_prop <- 0L; iters <- integer(0); since_last <- 0L
  pb <- if (progbar) utils::txtProgressBar(min = 0, max = n, style = 3) else NULL
  p_guess <- max(env$expected_acceptance, 1e-3)
  while (length(psi_acc) < n) {
    need <- n - length(psi_acc)
    m <- min(max(ceiling(1.1 * need / p_guess) + 10L, 100L), 1e6L)
    if (n_prop + m > max_proposals) m <- max_proposals - n_prop
    if (m <= 0L) stop(sprintf(
      "phi1d: %d proposals for %d accepted draws -- acceptance far below the envelope bound; stopping.",
      n_prop, length(psi_acc)), call. = FALSE)
    k   <- sample.int(nrow(env$pieces), m, replace = TRUE, prob = env$prob)
    ps  <- .nig1d_piece_draw_vec(env$pieces, k)
    acc <- log(runif(m)) <= .nig1d_ell_vec(pre, ps) - .nig1d_env_vec(env, ps)
    acc[is.na(acc)] <- FALSE
    idx <- which(acc)
    if (length(idx) > need) idx <- idx[seq_len(need)]
    ## proposals used: up to the last accepted one if we are done, else all m
    used <- if (length(psi_acc) + length(idx) >= n) max(idx) else m
    gaps <- diff(c(0L, idx)); if (length(gaps)) gaps[1] <- gaps[1] + since_last
    since_last <- if (length(idx)) used - max(idx) else since_last + used
    iters <- c(iters, gaps); psi_acc <- c(psi_acc, ps[idx]); n_prop <- n_prop + used
    if (!is.null(pb)) utils::setTxtProgressBar(pb, length(psi_acc))
  }
  if (!is.null(pb)) close(pb)
  ## beta | phi for all accepted draws at once
  phi  <- exp(psi_acc)
  den  <- 1 + outer(phi, pre$lambda)
  zs   <- (phi * rep(pre$t, each = n)) / den
  z    <- zs + matrix(rnorm(n * pre$p), n) / sqrt(den)
  coef <- sweep(z %*% t(pre$B), 2, pre$mu, "+")
  colnames(coef) <- pre$coef_names
  disp <- exp(-psi_acc)
  rej <- sum(iters) - n
  if (verbose) message(sprintf(
    "phi1d: %d draws, %d candidates, %d rejected; acceptance %.4f (expected %.4f -> %.1f rejections expected)",
    n, sum(iters), rej, n / sum(iters), env$expected_acceptance,
    n * (1 / env$expected_acceptance - 1)))
  e_hat <- .nig1d_eval(pre, env$psihat)                 # posterior mode of phi
  list(coefficients  = coef,
       coef.mode     = pre$mu + as.vector(pre$B %*% e_hat$zs),  # E[beta | phi = mode]
       dispersion    = disp,
       family        = family,
       offset        = offset,
       Prior         = list(mean = pre$mu, Precision = chol2inv(chol(as.matrix(prior_list$Sigma)))),
       prior.weights = weights,
       y = y, x = x,
       iters         = iters,                         # proposals per accepted draw
       envelope      = env,
       acceptance    = n / sum(iters),
       rejections    = sum(iters) - n,
       expected_acceptance = env$expected_acceptance,
       prepared      = pre)
}
