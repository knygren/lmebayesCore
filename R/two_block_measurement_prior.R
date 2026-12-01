#' Build measurement-prior list from matrix-level two-block inputs
#'
#' Converts Block~1 \code{prior_list} and Block~2 \code{pfamily_list} into the
#' \code{measurement_prior_list} structure required by
#' \code{\link{lmerb_posterior_mean}} and \code{\link{glmerb_posterior_mode}}.
#'
#' @param prior_list_block1 Block~1 prior with \code{P} or \code{Sigma} and,
#'   for Gaussian models, \code{dispersion}.
#' @param pfamily_list Named list of \code{pfamily} objects (validated).
#' @param re_names Random-effect component names.
#' @param x_hyper Named list of hyper design matrices (column names for
#'   Block~2 parameters).
#' @param family Response \code{family} object.
#' @return List with \code{group.dispersion}, \code{group.Sigma}, and
#'   \code{pop.prior_list}.
#' @noRd
.two_block_measurement_prior_list <- function(
    prior_list_block1,
    pfamily_list,
    re_names,
    x_hyper,
    family
) {
  family <- .two_block_normalize_family(family)
  is_gaussian <- identical(family$family, "gaussian")

  if (!is.null(prior_list_block1$Sigma)) {
    group.Sigma <- as.matrix(prior_list_block1$Sigma)
  } else if (!is.null(prior_list_block1$P)) {
    group.Sigma <- solve(as.matrix(prior_list_block1$P))
  } else {
    stop(
      "prior_list must contain 'P' or 'Sigma' for ICM.",
      call. = FALSE
    )
  }

  group.dispersion <- if (is_gaussian) {
    d <- prior_list_block1$dispersion
    if (is.null(d)) {
      stop(
        "prior_list must contain 'dispersion' for gaussian() ICM.",
        call. = FALSE
      )
    }
    as.numeric(d)
  } else {
    NULL
  }

  prior_list <- stats::setNames(
    vector("list", length(re_names)),
    re_names
  )

  for (k in re_names) {
    pf <- pfamily_list[[k]]
    pl <- pf$prior_list
    par_names <- colnames(x_hyper[[k]])
    if (is.null(par_names) || !length(par_names)) {
      stop(
        "x_hyper[[\"", k, "\"]] must have colnames for ICM.",
        call. = FALSE
      )
    }

    mu_k <- as.numeric(pl$mu)
    if (length(mu_k) != length(par_names)) {
      stop(
        "pfamily_list[[\"", k, "\"]]$prior_list$mu length (", length(mu_k),
        ") must match ncol(x_hyper[[\"", k, "\"]]) (", length(par_names), ").",
        call. = FALSE
      )
    }
    mu_nms <- rownames(pl$mu)
    if (!is.null(mu_nms) && all(nzchar(mu_nms))) {
      if (!setequal(mu_nms, par_names)) {
        stop(
          "Parameter names of pfamily_list[[\"", k,
          "\"]] do not match x_hyper[[\"", k, "\"]] columns.",
          call. = FALSE
        )
      }
      ord <- match(par_names, mu_nms)
      mu_k <- mu_k[ord]
      Sigma_k <- as.matrix(pl$Sigma)[ord, ord, drop = FALSE]
    } else {
      Sigma_k <- as.matrix(pl$Sigma)
    }
    names(mu_k) <- par_names
    dimnames(Sigma_k) <- list(par_names, par_names)

    d_k <- if (identical(pf$pfamily, "dNormal")) {
      pl$dispersion
    } else {
      .two_block_tau2_plug_in_from_pfamily(pf)
    }
    if (is.null(d_k) || !is.numeric(d_k) || length(d_k) != 1L ||
        !is.finite(d_k) || d_k <= 0) {
      stop(
        "pfamily_list[[\"", k, "\"]] must supply a positive plug-in tau^2 ",
        "(dNormal dispersion or ING rate/shape = 1/E[1/tau^2] from the prior spec).",
        call. = FALSE
      )
    }

    prior_list[[k]] <- list(
      mu         = mu_k,
      Sigma      = Sigma_k,
      dispersion = as.numeric(d_k)
    )
  }

  list(
    group.dispersion = group.dispersion,
    group.Sigma      = group.Sigma,
    pop.prior_list   = prior_list
  )
}

#' Iterated conditional means/modes at matrix-level two-block inputs
#'
#' @param design Design list for ICM (\code{y}, \code{D}, \code{group},
#'   \code{W}, \code{groupef.names}).
#' @param prior_list Block~1 prior list.
#' @param pfamily_list Validated Block~2 \code{pfamily_list}.
#' @param re_names Random-effect component names.
#' @param family Response family (default \code{gaussian()}).
#' @param tol,maxit ICM convergence controls.
#' @return List with \code{start}, \code{b_start}, \code{icm} and
#'   \code{residual}. For a
#'   non-Gaussian family, unless \code{lmebayesCore.offset_bound} is
#'   \code{"sqrtq"}, \code{b_start} holds the group modes at \code{start}
#'   (a final beta-step after the ICM loop, whose last step is a gamma-step)
#'   and \code{residual} the residual of the gamma-equation of the joint
#'   mode at that point, one vector per component (Corollary 4.7);
#'   otherwise \code{residual} is \code{NULL}.
#' @noRd
.two_block_icm_at_start <- function(
    design,
    prior_list,
    pfamily_list,
    re_names,
    family = gaussian(),
    tol   = 1e-10,
    maxit = 200L
) {
  family <- .two_block_normalize_family(family)
  mpl <- .two_block_measurement_prior_list(
    prior_list_block1 = prior_list,
    pfamily_list      = pfamily_list,
    re_names          = re_names,
    x_hyper           = design$W,
    family            = family
  )

  pm <- if (identical(family$family, "gaussian")) {
    lmerb_posterior_mean(
      design,
      mpl,
      tol   = tol,
      maxit = maxit
    )
  } else {
    glmerb_posterior_mode(
      design,
      family,
      mpl,
      tol   = tol,
      maxit = maxit
    )
  }

  icm <- list(
    converged  = pm$converged,
    iterations = pm$iterations,
    delta      = pm$delta
  )
  b_start <- pm$b_mean
  residual <- NULL
  if (!identical(family$family, "gaussian") &&
      !identical(.two_block_offset_bound_method(), "sqrtq")) {
    b_start <- .two_block_icm_beta_step(design, family, mpl, pm$fixef,
                                        pm$b_mean)
    residual <- .two_block_icm_residual(design, mpl, pm$fixef, b_start)
  }

  list(
    start    = pm$fixef,
    b_start  = b_start,
    icm      = icm,
    residual = residual
  )
}

#' Offset route for the ridge sweep count
#' @return \code{"sharp"} (default), \code{"sqrtq"} or \code{"compare"}, from
#'   option \code{lmebayesCore.offset_bound}.
#' @noRd
.two_block_offset_bound_method <- function() {
  m <- getOption("lmebayesCore.offset_bound", "sharp")
  if (!is.character(m) || length(m) != 1L ||
      !m %in% c("sharp", "sqrtq", "compare")) {
    stop("option lmebayesCore.offset_bound must be \"sharp\", \"sqrtq\" ",
         "or \"compare\".", call. = FALSE)
  }
  m
}

#' Settings of the Monte Carlo certificate (Proposition F.4)
#' @return List with \code{method} (from option
#'   \code{lmebayesCore.mc_certificate}: \code{"off"}, the default;
#'   \code{"compare"}, which reports the certificate; or \code{"use"}, which
#'   also runs the count from \code{min(D_F4, D_Cor4.8)}, certified as
#'   \code{TV <= tv_tol} with confidence \code{1 - alpha}),
#'   \code{M} (fixed draws per group, option \code{lmebayesCore.mc_M},
#'   default 10000, used when \code{target_pct} is \code{NULL}),
#'   \code{target_pct} (option \code{lmebayesCore.mc_target_pct}, default
#'   0.01: M is planned for this fraction above the best-case sweep count at
#'   zero gradient; the option set to \code{NA} gives \code{NULL}, since
#'   setting an option to \code{NULL} removes it), \code{M_max} (option \code{lmebayesCore.mc_M_max},
#'   default 1e6, the cap on the planned M), \code{alpha} (option
#'   \code{lmebayesCore.mc_alpha}, default 0.05), \code{newton} (option
#'   \code{lmebayesCore.mc_newton}, default \code{FALSE}: one Newton step
#'   from the ICM point, certified by a fresh batch; needs \code{method}
#'   \code{"compare"} or \code{"use"}) and \code{newton_shrink} (option
#'   \code{lmebayesCore.mc_newton_shrink}, default \code{TRUE}: the step is
#'   scaled by \code{max(0, 1 - sigma^2 / L^2)}).
#' @noRd
.two_block_mc_certificate_settings <- function() {
  m <- getOption("lmebayesCore.mc_certificate", "off")
  if (!is.character(m) || length(m) != 1L ||
      !m %in% c("off", "compare", "use")) {
    stop("option lmebayesCore.mc_certificate must be \"off\", \"compare\" ",
         "or \"use\".", call. = FALSE)
  }
  M <- getOption("lmebayesCore.mc_M", 10000L)
  if (!is.numeric(M) || length(M) != 1L || !is.finite(M) || M < 1 ||
      M != round(M)) {
    stop("option lmebayesCore.mc_M must be a positive integer.", call. = FALSE)
  }
  alpha <- getOption("lmebayesCore.mc_alpha", 0.05)
  if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) ||
      alpha <= 0 || alpha >= 1) {
    stop("option lmebayesCore.mc_alpha must be in (0, 1).", call. = FALSE)
  }
  pct <- getOption("lmebayesCore.mc_target_pct", 0.01)
  if (length(pct) == 1L && is.na(pct)) {
    pct <- NULL
  }
  if (!is.null(pct) && (!is.numeric(pct) || length(pct) != 1L ||
                        !is.finite(pct) || pct <= 0 || pct >= 1)) {
    stop("option lmebayesCore.mc_target_pct must be NA or in (0, 1).",
         call. = FALSE)
  }
  M_max <- getOption("lmebayesCore.mc_M_max", 1e6)
  if (!is.numeric(M_max) || length(M_max) != 1L || !is.finite(M_max) ||
      M_max < 1 || M_max != round(M_max)) {
    stop("option lmebayesCore.mc_M_max must be a positive integer.",
         call. = FALSE)
  }
  newton <- getOption("lmebayesCore.mc_newton", FALSE)
  if (!is.logical(newton) || length(newton) != 1L || is.na(newton)) {
    stop("option lmebayesCore.mc_newton must be TRUE or FALSE.", call. = FALSE)
  }
  if (newton && identical(m, "off")) {
    stop("option lmebayesCore.mc_newton = TRUE needs ",
         "lmebayesCore.mc_certificate = \"compare\" or \"use\".", call. = FALSE)
  }
  shrink <- getOption("lmebayesCore.mc_newton_shrink", TRUE)
  if (!is.logical(shrink) || length(shrink) != 1L || is.na(shrink)) {
    stop("option lmebayesCore.mc_newton_shrink must be TRUE or FALSE.",
         call. = FALSE)
  }
  list(method = m, M = as.integer(M), alpha = as.numeric(alpha),
       target_pct = if (is.null(pct)) NULL else as.numeric(pct),
       M_max = as.integer(M_max), newton = newton, newton_shrink = shrink)
}

#' Group modes at a fixed population point
#'
#' One beta-step of the ICM in \code{glmerb_posterior_mode}: each group's
#' conditional mode given \code{fixef}, by the same \code{rglmb} call.
#' @param design,family,mpl As in \code{glmerb_posterior_mode}.
#' @param fixef Named list of population coefficients per component.
#' @param b_mean \code{J x p_re} matrix with the row and column names to fill.
#' @return \code{b_mean} with every row replaced by the mode at \code{fixef}.
#' @noRd
.two_block_icm_beta_step <- function(design, family, mpl, fixef, b_mean) {
  group_levels <- rownames(b_mean)
  g_chr <- as.character(design$group)
  mu_all <- as.matrix(build_mu_all(design, fixef)$mu_all)
  for (jj in seq_along(group_levels)) {
    rows <- which(g_chr == group_levels[jj])
    fit_j <- glmbayesCore::rglmb(
      n       = 1L,
      y       = design$y[rows],
      x       = design$D[rows, , drop = FALSE],
      family  = family,
      pfamily = glmbayesCore::dNormal(mu = mu_all[, jj], Sigma = mpl$group.Sigma),
      verbose = FALSE
    )
    b_mean[jj, ] <- fit_j$coef.mode
  }
  b_mean
}

#' Residual of the gamma-equation of the joint mode
#'
#' \code{r_k = X_k' (b_k - X_k gamma_k) / tau2_k - Lambda_k (gamma_k - mu_k)}
#' per component, the component-wise form used by the ICM gamma-step; it is
#' 0 when \code{(fixef, b)} is the joint mode.
#' @param design,mpl As in \code{glmerb_posterior_mode}.
#' @param fixef Named list of population coefficients per component.
#' @param b \code{J x p_re} group effects, columns named by component.
#' @return Named list of residual vectors, one per component.
#' @noRd
.two_block_icm_residual <- function(design, mpl, fixef, b) {
  re_names <- names(mpl$pop.prior_list)
  stats::setNames(lapply(re_names, function(k) {
    pl <- mpl$pop.prior_list[[k]]
    X_k <- design$W[[k]]
    g_k <- as.numeric(fixef[[k]])
    as.numeric(crossprod(X_k, b[, k] - X_k %*% g_k)) / pl$dispersion -
      as.numeric(solve(pl$Sigma, g_k - pl$mu))
  }), re_names)
}

#' Validate gap tolerance for pilot chain count derivation
#' @noRd
.two_block_validate_gap_tol <- function(gap_tol) {
  if (is.null(gap_tol)) {
    return(invisible(NULL))
  }
  if (!is.numeric(gap_tol) || length(gap_tol) != 1L ||
      !is.finite(gap_tol) || gap_tol <= 0 || gap_tol >= 1) {
    stop("'gap_tol' must be NULL or a single value in (0, 1).", call. = FALSE)
  }
  invisible(as.numeric(gap_tol))
}

#' Resolve pilot chain count from family, explicit \code{n_pilot}, and \code{gap_tol}
#'
#' Gaussian models never run a pilot stage.  For non-Gaussian families,
#' an explicit non-\code{NULL} \code{n_pilot} (including \code{0L}) is used
#' as-is; when \code{n_pilot} is \code{NULL}, \code{gap_tol} derives the count
#' (or \code{0L} when \code{gap_tol} is \code{NULL}).
#' @noRd
.two_block_resolve_n_pilot <- function(family, n_pilot, gap_tol) {
  family <- .two_block_normalize_family(family)
  if (identical(family$family, "gaussian")) {
    return(0L)
  }
  if (!is.null(n_pilot)) {
    n_pilot <- as.integer(n_pilot[1L])
    if (n_pilot < 0L) {
      stop("'n_pilot' must be non-negative.", call. = FALSE)
    }
    return(n_pilot)
  }
  gap_tol <- .two_block_validate_gap_tol(gap_tol)
  if (is.null(gap_tol)) {
    return(0L)
  }
  as.integer(ceiling((stats::qnorm(0.975) / gap_tol)^2))
}
