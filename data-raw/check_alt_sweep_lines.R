## Check of the alternative sweep-count lines in plot_var_convergence /
## plot_mean_convergence (both copies: lmebayesCore for rglmerb, glmbayesCore
## for glmerb), on synthetic sweep histories: lines inside the run, beyond
## it, and a history without sweep_alt. Also checks .two_block_alt_sweeps
## against the formulas.
##
## Sources the current R files into environments whose parents are the
## installed namespaces (no compile). Run from the lmebayesCore root; PNGs go
## to the directory in ALT_PLOT_DIR (default: alt_sweep_plots under the
## user's temp directory).

env_lme <- new.env(parent = asNamespace("lmebayesCore"))
sys.source("R/plot_convergence.R", envir = env_lme)
sys.source("R/rGLMM_reg.R", envir = env_lme)
env_glm <- new.env(parent = asNamespace("glmbayesCore"))
sys.source("../glmbayesCore/R/plot_convergence.R", envir = env_glm)

## --- .two_block_alt_sweeps -------------------------------------------------
P0 <- diag(c(30, 20, 15, 22, 25, 24, 13))
ridge <- list(lambda_star = 0.9369, P0 = P0, re_names = c("a", "b"),
              m_convergence = 109L, D = 28.27)
start <- list(a = c(x1 = -1.157, x2 = -0.338, x3 = 0.189, x4 = -0.390),
              b = c(y1 = -0.017, y2 = 0.296, y3 = 0.424))
post_mean <- list(a = c(-1.172, -0.343, 0.185, -0.400),
                  b = c(-0.022, 0.298, 0.426))
alt <- env_lme$.two_block_alt_sweeps(ridge, start, post_mean, tv_tol = 0.01)
d <- unlist(start) - unlist(post_mean)
z <- 2 * qnorm(0.505)
k_ref <- function(D) max(1L, ceiling(log(D / z) / log(1 / 0.9369)))
D_adm <- sqrt(7 / (1 - 0.9369))
D_ctr <- sqrt(sum(d * (P0 %*% d)) + D_adm^2)
cat(sprintf("m_adm %d (ref %d), m_ctr %d (ref %d), dist %.4f, D_adm %.4f, D_ctr %.4f\n",
            alt$m_admissible, k_ref(D_adm) + 1L, alt$m_center, k_ref(D_ctr) + 1L,
            alt$dist_center, alt$D_admissible, alt$D_center))
cat(sprintf("legacy k unchanged: %d\n",
            env_lme$.rGLMM_k_prop56(0.93, 3, 120, 0.01)$k))

## --- synthetic sweep histories --------------------------------------------
make_hist <- function(n_sw, sweep_alt = NULL) {
  coefs <- list(a = c("x1", "x2"), b = c("y1"))
  rows <- list()
  for (k in names(coefs)) for (nm in coefs[[k]]) {
    mu <- stats::rnorm(1)
    rows[[length(rows) + 1L]] <- data.frame(
      re_component = k, covariate = nm, sweep = 0:n_sw,
      mean = mu + c(0.5, 0.5 * 0.93^(1:n_sw)) + stats::rnorm(n_sw + 1, 0, 0.01),
      sd = c(NA, 1 - 0.9 * 0.93^(2 * (1:n_sw))) + c(0, stats::rnorm(n_sw, 0, 0.01)),
      stringsAsFactors = FALSE
    )
  }
  h <- structure(
    list(stage = "main", n_sweeps = as.integer(n_sw), re_names = names(coefs),
         fixef_mode = NULL, table = do.call(rbind, rows), cov_by_sweep = NULL,
         coef_index = NULL,
         disp_table = data.frame(re_component = character(), covariate = character(),
                                 sweep = integer(), mean = numeric(), sd = numeric())),
    class = c("two_block_sweep_history", "list")
  )
  h$sweep_alt <- sweep_alt
  h
}

post_far <- list(a = post_mean$a + c(1.5, 0, 0, 0), b = post_mean$b)
alt_apart <- env_lme$.two_block_alt_sweeps(ridge, start, post_far, tv_tol = 0.01)
cat(sprintf("apart: m_adm %d, m_ctr %d (ref %d)\n", alt_apart$m_admissible,
            alt_apart$m_center, k_ref(alt_apart$D_center) + 1L))

cases <- list(
  inside = make_hist(110, alt),
  apart  = make_hist(110, alt_apart),
  beyond = make_hist(50, alt),
  absent = make_hist(110, NULL)
)

out_dir <- Sys.getenv("ALT_PLOT_DIR",
                      file.path(dirname(tempdir()), "alt_sweep_plots"))
dir.create(out_dir, showWarnings = FALSE)
files <- character()
for (pkg in c("lme", "glm")) {
  env <- if (pkg == "lme") env_lme else env_glm
  for (cs in names(cases)) {
    h <- cases[[cs]]
    a <- env$.convergence_alt_vlines(h)
    cat(sprintf("[%s %s] drawn: %s\n", pkg, cs,
                if (is.null(a)) "none (no sweep_alt)" else
                  paste(names(a$vline), a$vline, collapse = ", ")))
    for (eng in c("base", "ggplot")) {
      for (fn in c("plot_var_convergence.default", "plot_mean_convergence.default")) {
        f <- file.path(out_dir, sprintf("alt_%s_%s_%s_%s.png", pkg, cs, eng,
                                        sub("\\.default$", "", fn)))
        grDevices::png(f, width = 1000, height = 750, res = 110)
        invisible(utils::capture.output(
          env[[fn]](h, engine = eng, n_chains = 4000)
        ))
        grDevices::dev.off()
        files <- c(files, f)
      }
    }
  }
}
cat(sprintf("\n%d plots written to %s\n", length(files), out_dir))
