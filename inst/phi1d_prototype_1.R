## =============================================================================
## phi1d_prototype.R
##
## Prototype: exact iid sampling for the Gaussian two-block mixed model with a
## single unknown data precision phi = 1/sigma^2 and known variance components.
## See PHI_1D_EXACT_SAMPLER_SPEC.md.
##
##   phi    ~ Gamma(shape, rate)                 [dGamma(), Inv_Dispersion = TRUE]
##            optionally truncated: disp_lower <= 1/phi <= disp_upper
##   gamma_k ~ N(mu_k, Sigma_k)                  [pop.prior_list[[k]]$mu / $Sigma]
##   b_jk | gamma ~ N(W[[k]][j, ] %*% gamma_k, tau2_k)
##                                               [pop.prior_list[[k]]$dispersion]
##   y_i | b, phi ~ N(D[i, ] %*% b_{g(i)} + offset_i, 1 / (phi * w_i))
##
## Inputs follow the lmebayesCore / glmbayesCore conventions:
##   design                  list(y, D, group, W, groupef.names [, offset, weights])
##   measurement_prior_list  list(group.Sigma = diag(tau2_k), pop.prior_list)
##                           (group.dispersion is not used: phi is sampled)
##   group.dispersion        a dGamma() pfamily (reads $prior_list$shape, $rate,
##                           optional $disp_lower, $disp_upper) or a plain list
##                           with the same fields.
##
## Sampler:
##   1. psi = log(phi) is drawn exactly by accept-reject from a piecewise
##      envelope built once (sections 3-6 of the spec):
##        version = "gamma"        (default) prior rate, within-group residual
##                                 term and per-cell transfer kept exact:
##                                 truncated Gamma kernels in phi;
##        version = "exponential"  piecewise exponential in psi (reference).
##   2. (gamma, b) | phi is drawn exactly from its joint Gaussian.
##
## Per-phi cost: each group's precision post_P_j(phi) = phi * G_j + P_b is
## diagonalized once (P_b = diag(1/tau2_k) is diagonal), so only the
## P_total x P_total Schur complement M(phi) is assembled and factored per phi:
## O(J * p_re * P_total^2 + P_total^3).
##
## Self-contained (base R + stats); does not call package internals.
## =============================================================================

## ---- input resolution --------------------------------------------------------

.phi1d_disp_prior <- function(group.dispersion) {
  pl <- if (inherits(group.dispersion, "pfamily")) group.dispersion$prior_list
        else group.dispersion
  if (is.null(pl$shape) || is.null(pl$rate)) {
    stop("group.dispersion must supply 'shape' and 'rate' (prior on phi = 1/sigma^2).",
         call. = FALSE)
  }
  shape <- as.numeric(pl$shape[1L]); rate <- as.numeric(pl$rate[1L])
  if (!is.finite(shape) || shape <= 0 || !is.finite(rate) || rate <= 0) {
    stop("dGamma prior needs positive finite 'shape' and 'rate' ",
         "(rate > 0 keeps the posterior proper).", call. = FALSE)
  }
  lo <- if (is.null(pl$disp_lower)) 0 else as.numeric(pl$disp_lower[1L])
  hi <- if (is.null(pl$disp_upper)) Inf else as.numeric(pl$disp_upper[1L])
  if (!(lo >= 0 && hi > lo)) stop("need 0 <= disp_lower < disp_upper.", call. = FALSE)
  ## dispersion bounds -> psi = log(phi) bounds
  list(shape = shape, rate = rate,
       psi_lo = if (is.finite(hi)) -log(hi) else -Inf,
       psi_hi = if (lo > 0) -log(lo) else Inf)
}

## Precomputation: everything that does not depend on phi.
.phi1d_prepare <- function(design, measurement_prior_list, group.dispersion,
                           offset = NULL, weights = NULL) {
  re_names     <- design$groupef.names
  group_levels <- levels(design$group)
  J            <- length(group_levels)
  p_re         <- length(re_names)
  g_chr        <- as.character(design$group)
  N_all        <- length(design$y)

  if (is.null(offset))  offset  <- if (!is.null(design$offset))  design$offset  else 0
  if (is.null(weights)) weights <- if (!is.null(design$weights)) design$weights else 1
  offset  <- rep_len(as.numeric(offset),  N_all)
  weights <- rep_len(as.numeric(weights), N_all)
  if (any(weights < 0)) stop("weights must be non-negative.", call. = FALSE)

  ## Known variance components; same consistency requirement as
  ## .lmerb_posterior_system_cholesky(): group.Sigma = diag(tau2_k).
  tau2 <- vapply(re_names, function(k)
    as.numeric(measurement_prior_list$pop.prior_list[[k]]$dispersion), numeric(1L))
  gS <- as.matrix(measurement_prior_list$group.Sigma)
  if (max(abs(gS - diag(tau2, p_re))) > 1e-8 * max(abs(gS))) {
    stop("group.Sigma must equal diag(tau2_k) from pop.prior_list (as lmerb() builds it).",
         call. = FALSE)
  }
  Pb <- 1 / tau2                                      # diagonal of P_b

  p_k     <- vapply(re_names, function(k) ncol(design$W[[k]]), integer(1L))
  P_total <- sum(p_k)
  idx     <- split(seq_len(P_total), rep(seq_len(p_re), p_k)); names(idx) <- re_names
  labels  <- unlist(lapply(re_names, function(k)
    paste(k, colnames(design$W[[k]]), sep = " | ")), use.names = FALSE)

  ## Block-2 prior (block diagonal over components)
  P_gamma <- matrix(0, P_total, P_total); mu_gamma <- numeric(P_total)
  for (k in re_names) {
    pk <- measurement_prior_list$pop.prior_list[[k]]
    P_gamma[idx[[k]], idx[[k]]] <- solve(as.matrix(pk$Sigma))
    mu_gamma[idx[[k]]]          <- as.numeric(pk$mu)
  }

  ## Per-group pieces. H_j (p_re x P_total) maps gamma_full to E[b_j | gamma].
  grp <- vector("list", J); names(grp) <- group_levels
  N <- 0; R0 <- 0; yy_tot <- 0
  sqPb <- sqrt(Pb)
  for (jj in seq_len(J)) {
    lev  <- group_levels[jj]
    rows <- which(g_chr == lev)
    w    <- weights[rows]
    Z    <- design$D[rows, , drop = FALSE]
    r    <- design$y[rows] - offset[rows]
    H <- matrix(0, p_re, P_total)
    for (ik in seq_len(p_re)) {
      k <- re_names[[ik]]
      H[ik, idx[[k]]] <- design$W[[k]][jj, ]
    }
    G   <- crossprod(Z, w * Z)
    Zty <- as.vector(crossprod(Z, w * r))
    ## within-group weighted least-squares residual (pivoted QR: rank-safe)
    sw  <- sqrt(w)
    qz  <- qr(sw * Z)
    rs  <- if (length(rows) > 0) sum(qr.resid(qz, sw * r)^2) else 0
    bls <- if (length(rows) > 0) qr.coef(qz, sw * r) else rep(0, ncol(Z))
    bls[is.na(bls)] <- 0                               # any LS solution works
    ## simultaneous diagonalization: P_b^{-1/2} G P_b^{-1/2} = U diag(mu) U'
    Tm  <- G / outer(sqPb, sqPb)
    eg  <- eigen((Tm + t(Tm)) / 2, symmetric = TRUE)
    grp[[lev]] <- list(H = H, G = G, Zty = Zty, yy = sum(w * r^2), bls = as.vector(bls),
                       U = eg$vectors, mu = pmax(eg$values, 0),
                       PbH = Pb * H)                   # P_b %*% H_j
    N  <- N + sum(w > 0); R0 <- R0 + rs; yy_tot <- yy_tot + sum(w * r^2)
  }
  if (R0 < 1e-10 * yy_tot) R0 <- 0

  ## gamma-block "prior + b-prior" part of the joint precision (phi-free)
  Qgg <- P_gamma
  for (g in grp) Qgg <- Qgg + crossprod(g$H, g$PbH)

  dp <- .phi1d_disp_prior(group.dispersion)
  list(re_names = re_names, group_levels = group_levels, J = J, p_re = p_re,
       P_total = P_total, idx = idx, labels = labels, tau2 = tau2, Pb = Pb, sqPb = sqPb,
       P_gamma = P_gamma, mu_gamma = mu_gamma, Pg_mu = as.vector(P_gamma %*% mu_gamma),
       Qgg = Qgg, grp = grp, N = N, R0 = R0,
       a = dp$shape, b = dp$rate, psi_lo = dp$psi_lo, psi_hi = dp$psi_hi)
}

## ---- per-phi evaluation (spec sections 2-3, 7) --------------------------------
## Returns ell, ell', C, C', V, V', S_+, S_+', and (keep = TRUE) the factors
## needed to draw (gamma, b) | phi.
.phi1d_eval <- function(pre, psi, keep = FALSE) {
  phi <- exp(psi)
  Pt  <- pre$P_total
  M   <- pre$Qgg
  v   <- pre$Pg_mu
  ldQ <- 0
  per <- vector("list", pre$J)
  for (jj in seq_len(pre$J)) {
    g   <- pre$grp[[jj]]
    dinv <- 1 / (1 + phi * g$mu)
    L   <- (g$U / pre$sqPb) * rep(sqrt(dinv), each = pre$p_re)  # inv_j = L L'
    inv <- tcrossprod(L)                                       # post_P_j^{-1}
    a_j <- as.vector(inv %*% (phi * g$Zty))
    E_j <- inv %*% g$PbH                                       # d b_j / d gamma
    M   <- M - crossprod(g$PbH, E_j)
    v   <- v + as.vector(crossprod(g$PbH, a_j))
    ldQ <- ldQ + sum(log(1 + phi * g$mu)) + sum(log(pre$Pb))   # log|post_P_j|
    per[[jj]] <- list(L = L, inv = inv, a = a_j, E = E_j)
  }
  M   <- (M + t(M)) / 2
  R_M <- chol(M)
  ldQ <- ldQ + 2 * sum(log(diag(R_M)))
  gbar <- backsolve(R_M, forwardsolve(t(R_M), v))
  Minv <- chol2inv(R_M)

  rss <- 0; quad_b <- 0; trQA <- 0
  for (jj in seq_len(pre$J)) {
    g <- pre$grp[[jj]]; pj <- per[[jj]]
    bbar <- pj$a + as.vector(pj$E %*% gbar)
    dl   <- bbar - g$bls                                # rss_j = R0_j + dl' G_j dl
    rss  <- rss + sum(dl * (g$G %*% dl))
    dev  <- bbar - as.vector(g$H %*% gbar)
    quad_b <- quad_b + sum(pre$Pb * dev^2)
    trQA <- trQA + sum(pj$inv * g$G) + sum(Minv * crossprod(pj$E, g$G %*% pj$E))
    per[[jj]]$bbar <- bbar
  }
  Spp  <- max(rss, 0)                                  # S_+'(phi) = rss - R0
  dg   <- gbar - pre$mu_gamma
  Sp   <- phi * Spp + sum(dg * (pre$P_gamma %*% dg)) + quad_b   # S_+(phi) = S - R0 phi
  rss  <- Spp + pre$R0

  a <- pre$a; b <- pre$b; R0 <- pre$R0; N <- pre$N
  C  <- (a + N / 2) * psi - (b + R0 / 2) * phi - 0.5 * ldQ
  Cp <- (a + N / 2) - (b + R0 / 2) * phi - 0.5 * phi * trQA
  out <- list(psi = psi, phi = phi,
              C = C, Cp = Cp,
              V = C + (b + R0 / 2) * phi, Vp = Cp + (b + R0 / 2) * phi,
              Splus = Sp, Splus_p = Spp,
              ell = C - 0.5 * Sp,
              ellp = (a + N / 2) - b * phi - 0.5 * phi * (trQA + rss))
  if (keep) { out$R_M <- R_M; out$gbar <- gbar; out$per <- per }
  out
}

## ---- mode and scale (spec 5.1) ---------------------------------------------------
.phi1d_mode <- function(pre, ev) {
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
.phi1d_piece_logmass <- function(pc) {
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
.phi1d_piece_draw <- function(pc) {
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
.phi1d_cell <- function(pu, pv, version, pre) {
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

.phi1d_left_piece <- function(p0, version, pre) {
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

.phi1d_right_piece <- function(pK, version, pre) {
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
phi1d_envelope <- function(pre, version = c("gamma", "exponential"),
                           eps = 0.05, h0 = 1, drop = 25, top = 20,
                           max_cells = 2000L) {
  version <- match.arg(version)
  n_eval <- 0L
  ev <- function(t) { n_eval <<- n_eval + 1L; .phi1d_eval(pre, t) }

  psihat <- .phi1d_mode(pre, ev)
  pm   <- ev(psihat); lmax <- pm$ell
  hh   <- 1e-4
  e1 <- ev(min(psihat + hh, pre$psi_hi)); e0 <- ev(max(psihat - hh, pre$psi_lo))
  curv <- -(e1$ellp - e0$ellp) / (e1$psi - e0$psi)
  sd   <- if (is.finite(curv) && curv > 0) 1 / sqrt(curv) else 0.1

  pts <- list(pm)
  tailmass <- function(pc) if (is.null(pc)) -Inf else
    if (anyNA(pc)) Inf else .phi1d_piece_logmass(pc) - lmax
  ## right extension
  t <- psihat; step <- h0 * sd
  repeat {
    if (is.finite(pre$psi_hi) && t >= pre$psi_hi - 1e-12) break
    t <- min(t + step, pre$psi_hi); p <- ev(t); pts[[length(pts) + 1L]] <- p
    if (p$ell <= lmax - drop) step <- 2 * step
    if (tailmass(.phi1d_right_piece(p, version, pre)) <= -drop) break
    if (t > psihat + 60) stop("right tail not integrable (rate b = 0 with an interpolating model?)",
                              call. = FALSE)
  }
  ## left extension
  t <- psihat; step <- h0 * sd
  repeat {
    if (is.finite(pre$psi_lo) && t <= pre$psi_lo + 1e-12) break
    t <- max(t - step, pre$psi_lo); p <- ev(t); pts[[length(pts) + 1L]] <- p
    if (p$ell <= lmax - drop) step <- 2 * step
    if (tailmass(.phi1d_left_piece(p, version, pre)) <= -drop) break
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
      cl  <- .phi1d_cell(pts[[i]], pts[[i + 1L]], version, pre)
      if (cl$loss > eps && max(pts[[i]]$ell, pts[[i + 1L]]$ell) + cl$loss > lmax - top)
        new[[length(new) + 1L]] <- ev((pts[[i]]$psi + pts[[i + 1L]]$psi) / 2)
    }
    if (!length(new)) break
    pts <- c(pts, new)
  }
  pts <- sort_pts(pts); K <- length(pts)

  pieces <- list(.phi1d_left_piece(pts[[1L]], version, pre))
  max_loss <- 0
  for (i in seq_len(K - 1L)) {
    cl <- .phi1d_cell(pts[[i]], pts[[i + 1L]], version, pre)
    if (max(pts[[i]]$ell, pts[[i + 1L]]$ell) + cl$loss > lmax - top)
      max_loss <- max(max_loss, cl$loss)
    pieces[[length(pieces) + 1L]] <- cl$pieces
  }
  pieces[[length(pieces) + 1L]] <- .phi1d_right_piece(pts[[K]], version, pre)
  pieces <- do.call(rbind, pieces)
  colnames(pieces) <- c("lo", "hi", "beta", "rho", "alpha")
  pieces <- pieces[pieces[, "hi"] > pieces[, "lo"], , drop = FALSE]
  lm <- apply(pieces, 1, .phi1d_piece_logmass)
  list(version = version, pieces = pieces, logmass = lm,
       prob = exp(lm - max(lm)) / sum(exp(lm - max(lm))),
       log_Z = max(lm) + log(sum(exp(lm - max(lm)))),
       psihat = psihat, sd = sd, lmax = lmax, grid = vapply(pts, `[[`, 0, "psi"),
       cells = K - 1L, n_eval = n_eval, max_loss = max_loss,
       accept_bound = exp(-max_loss))
}

## log envelope at psi
phi1d_envelope_value <- function(env, psi) {
  P <- env$pieces
  i <- which(P[, "lo"] <= psi & psi <= P[, "hi"])[1L]
  if (is.na(i)) return(-Inf)
  P[i, "alpha"] + P[i, "beta"] * psi - P[i, "rho"] * exp(psi)
}

## ---- draw (gamma, b) | phi ------------------------------------------------------
.phi1d_draw_theta <- function(pre, e) {
  z     <- rnorm(pre$P_total)
  gamma <- e$gbar + backsolve(e$R_M, z)          # N(gbar, M^{-1})
  b <- matrix(0, pre$J, pre$p_re)
  for (jj in seq_len(pre$J)) {
    pj <- e$per[[jj]]
    b[jj, ] <- pj$a + as.vector(pj$E %*% gamma) + as.vector(pj$L %*% rnorm(pre$p_re))
  }
  list(gamma = gamma, b = b)
}

## ---- main entry -------------------------------------------------------------------
#' Exact iid draws for the Gaussian mixed model with unknown sigma^2 (single phi).
#' @return list(fixef = n x P_total, b = n x J x p_re array, dispersion = sigma^2 draws,
#'              phi, envelope, acceptance, proposals)
rLMMNormalGamma_phi1d <- function(n, design, measurement_prior_list, group.dispersion,
                                  offset = NULL, weights = NULL,
                                  version = c("gamma", "exponential"),
                                  eps = 0.05, envelope = NULL,
                                  progbar = TRUE, verbose = TRUE,
                                  max_proposals = 100L * n + 1000L) {
  version <- match.arg(version)
  pre <- .phi1d_prepare(design, measurement_prior_list, group.dispersion, offset, weights)
  if (verbose) message(sprintf("phi1d: building envelope (N = %d, J = %d, P_total = %d) ...",
                               pre$N, pre$J, pre$P_total))
  t_env <- proc.time()[["elapsed"]]
  env <- if (is.null(envelope)) phi1d_envelope(pre, version = version, eps = eps) else envelope
  if (verbose) message(sprintf(
    "phi1d: envelope ready in %.2fs: %d cells, %d target evaluations, guaranteed acceptance >= %.3f",
    proc.time()[["elapsed"]] - t_env, env$cells, env$n_eval, env$accept_bound))
  pb <- if (progbar) utils::txtProgressBar(min = 0, max = n, style = 3) else NULL

  fixef <- matrix(NA_real_, n, pre$P_total, dimnames = list(NULL, pre$labels))
  b     <- array(NA_real_, c(n, pre$J, pre$p_re),
                 dimnames = list(NULL, pre$group_levels, pre$re_names))
  psi   <- numeric(n)
  tries <- 0L; i <- 0L
  while (i < n) {
    tries <- tries + 1L
    if (tries > max_proposals) stop(sprintf(
      "phi1d: %d proposals for %d accepted draws -- acceptance far below the envelope bound; stopping.",
      tries, i), call. = FALSE)
    k  <- sample.int(nrow(env$pieces), 1L, prob = env$prob)
    x  <- .phi1d_piece_draw(env$pieces[k, ])
    e  <- .phi1d_eval(pre, x, keep = TRUE)        # one factorization per proposal
    if (log(runif(1)) <= e$ell - phi1d_envelope_value(env, x)) {
      i <- i + 1L
      th <- .phi1d_draw_theta(pre, e)             # reuses the same factorization
      fixef[i, ] <- th$gamma; b[i, , ] <- th$b; psi[i] <- x
      if (!is.null(pb) && (i %% max(1L, n %/% 100L) == 0L || i == n)) utils::setTxtProgressBar(pb, i)
    }
  }
  if (!is.null(pb)) close(pb)
  if (verbose) message(sprintf("phi1d: %d draws, %d candidates, acceptance %.4f", n, tries, n / tries))
  list(fixef = fixef, b = b, phi = exp(psi), dispersion = exp(-psi),
       envelope = env, acceptance = n / tries, proposals = tries, prepared = pre)
}
