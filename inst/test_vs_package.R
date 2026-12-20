source("phi1d_prototype.R")
source("phi1d_test_helpers.R")
## Compare against the package's own Schur system at sigma^2 = 1/phi.
## Path to lmebayesCore/R/lmebayes_posterior_icm.R (or set LMEBAYESCORE_ICM).
pkg_file <- Sys.getenv("LMEBAYESCORE_ICM",
                       "C:/Rpackages/lmebayesCore/R/lmebayes_posterior_icm.R")
env_pkg <- new.env()
sys.source(pkg_file, envir = env_pkg)
sdx <- sim_design(15, 4, tau2 = c(0.7, 1.8), seed = 21)   # no weights / offset: package system ignores them
pre <- .phi1d_prepare(sdx$design, sdx$mpl, list(shape = 0.01, rate = 0.01))
for (psi in c(-1, 0.3, 2)) {
  mpl <- sdx$mpl; mpl$group.dispersion <- exp(-psi)
  sysP <- env_pkg$.lmerb_posterior_normal_system(sdx$design, mpl)
  e <- .phi1d_eval(pre, psi, keep = TRUE)
  M_proto <- crossprod(e$R_M)
  ## package post_P_j vs prototype inverse
  dP <- max(sapply(seq_len(pre$J), function(j)
    max(abs(solve(sysP$post_P_j_list[[j]]) - e$per[[j]]$inv))))
  cat(sprintf("psi=%5.2f  max|M_pkg - M_proto|=%.1e  max|gbar_pkg - gbar_proto|=%.1e  max|post_P_j^-1 diff|=%.1e\n",
              psi, max(abs(sysP$M - M_proto)), max(abs(solve(sysP$M, sysP$v) - e$gbar)), dP))
}
