## Internal helpers used only by rglmerb() (glmerb only).

#' @noRd
.lmebayes_validate_rwt <- function(rwt) {
  if (!is.numeric(rwt) || length(rwt) != 1L || !is.finite(rwt) ||
      rwt <= 0 || rwt > 1) {
    stop("'rwt' must be a single finite value in (0, 1].", call. = FALSE)
  }
  as.numeric(rwt)
}

#' Validate the Monte Carlo certificate arguments
#'
#' \code{newton = TRUE} implies \code{gradient = TRUE}: the Newton step is
#' taken from the gradient batch. \code{mc_target_pct} \code{NULL} or
#' \code{NA} means a fixed \code{lmebayesCore.mc_M} draws per group.
#' @return List with \code{gradient}, \code{newton}, \code{mc_alpha} and
#'   \code{mc_target_pct} (\code{NULL} for a fixed M).
#' @noRd
.lmebayes_validate_mc_args <- function(gradient = FALSE, newton = FALSE,
                                       mc_alpha = 0.05, mc_target_pct = 0.01) {
  is_flag <- function(x) is.logical(x) && length(x) == 1L && !is.na(x)
  if (!is_flag(gradient)) {
    stop("'gradient' must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is_flag(newton)) {
    stop("'newton' must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.numeric(mc_alpha) || length(mc_alpha) != 1L ||
      !is.finite(mc_alpha) || mc_alpha <= 0 || mc_alpha >= 1) {
    stop("'mc_alpha' must be a single value in (0, 1).", call. = FALSE)
  }
  if (length(mc_target_pct) == 1L && is.na(mc_target_pct)) {
    mc_target_pct <- NULL
  }
  if (!is.null(mc_target_pct) &&
      (!is.numeric(mc_target_pct) || length(mc_target_pct) != 1L ||
       !is.finite(mc_target_pct) || mc_target_pct <= 0 ||
       mc_target_pct >= 1)) {
    stop("'mc_target_pct' must be NULL, NA or a single value in (0, 1).",
         call. = FALSE)
  }
  list(gradient      = gradient || newton,
       newton        = newton,
       mc_alpha      = as.numeric(mc_alpha),
       mc_target_pct = if (is.null(mc_target_pct)) NULL else
         as.numeric(mc_target_pct))
}

#' Echo the validated certificate arguments on a fit
#' @return \code{out} with \code{gradient}, \code{newton}, \code{mc_alpha}
#'   and \code{mc_target_pct} set (the last may be \code{NULL}).
#' @noRd
.lmebayes_attach_mc_args <- function(out, mc_args) {
  out[c("gradient", "newton", "mc_alpha", "mc_target_pct")] <-
    mc_args[c("gradient", "newton", "mc_alpha", "mc_target_pct")]
  out
}

#' Shared matrix-level arguments for GLMM reg routes
#' @noRd
.lmebayes_matrix_args_glmm <- function(
    n,
    design,
    prior,
    family,
    gap_tol       = 0.0196,
    tv_tol        = 0.01,
    mode_gap_max  = 1.0,
    verbose       = FALSE,
    progbar       = FALSE,
    collect_block1 = TRUE,
    offset        = NULL,
    weights       = 1,
    offset_missing = FALSE,
    weights_missing = FALSE,
    rwt           = 0.01,
    rwt_lambda_max = NULL,
    mc_args       = .lmebayes_validate_mc_args()
) {
  block1_prior <- .lmebayes_block1_prior_list(prior, group.dispersion = NULL)

  ## The routed export has no 'group_name' formal: attach it to 'group'
  ## itself (design$group is never a bare variable here, so the export's
  ## substitute()-based fallback could not resolve it anyway).
  grp <- design$group
  attr(grp, "group_name") <- design$group_name
  ow <- .lmebayes_resolve_offset_weights(
    offset, weights, design,
    offset_missing = offset_missing,
    weights_missing = weights_missing
  )

  c(list(
    n               = n,
    y               = design$y,
    D               = design$D,
    group           = grp,
    W               = design$W,
    pfamily_list    = prior$pfamily_list,
    dispprior_list  = block1_prior,
    offset          = ow$offset,
    weights         = ow$weights,
    family          = family,
    gap_tol         = gap_tol,
    tv_tol          = tv_tol,
    mode_gap_max    = mode_gap_max,
    verbose         = verbose,
    progbar         = progbar,
    stage_verbose   = verbose,
    collect_block1  = collect_block1,
    rwt             = rwt,
    rwt_lambda_max  = rwt_lambda_max
  ), mc_args)
}

#' @noRd
.lmebayes_run_glmm_engine <- function(
    n,
    design,
    prior,
    family,
    gap_tol       = 0.0196,
    tv_tol        = 0.01,
    mode_gap_max  = 1.0,
    verbose       = FALSE,
    progbar       = FALSE,
    collect_block1 = TRUE,
    offset        = NULL,
    weights       = 1,
    offset_missing = FALSE,
    weights_missing = FALSE,
    rwt           = 0.01,
    rwt_lambda_max = NULL,
    mc_args       = .lmebayes_validate_mc_args()
) {
  route_key <- .lmebayes_reg_route_key(
    family         = family,
    disp_mode      = "none",
    any_non_normal = prior$any_non_normal
  )
  route <- .lmebayes_reg_route_fn(route_key)
  args  <- .lmebayes_matrix_args_glmm(
    n              = n,
    design         = design,
    prior          = prior,
    family         = family,
    gap_tol        = gap_tol,
    tv_tol         = tv_tol,
    mode_gap_max   = mode_gap_max,
    verbose        = verbose,
    progbar        = progbar,
    collect_block1 = collect_block1,
    offset         = offset,
    weights        = weights,
    offset_missing = offset_missing,
    weights_missing = weights_missing,
    rwt            = rwt,
    rwt_lambda_max = rwt_lambda_max,
    mc_args        = mc_args
  )
  out <- do.call(route$export_fn, args)
  disp_none <- list(mode = "none")
  .lmebayes_attach_group_dispersion(out, disp_none)
}

#' @noRd
.lmebayes_print_ranef_mode_reference <- function(
    ranef_mode,
    re_names,
    group_levels,
    verbose
) {
  invisible(NULL)
}
