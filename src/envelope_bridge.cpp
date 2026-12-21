// Bridge the block ING sampler to envelope kernels that stay in glmbayesCore.
// Also supplies the two linear-bound helpers the block file calls directly.

#include "RcppArmadillo.h"
#include "Envelopefuncs.h"
#include "famfuncs.h"
#include "simfuncs.h"
#include "package_ns.h"

using namespace Rcpp;

namespace {

Rcpp::Function glmbayes_core_fn(const char* name) {
  Rcpp::Environment ns = Rcpp::Environment::namespace_env(GLMBAYES_R_NS);
  return ns[name];
}

SEXP nullable_double(const Rcpp::Nullable<double>& x) {
  if (x.isNull()) {
    return R_NilValue;
  }
  return Rcpp::wrap(Rcpp::as<double>(x));
}

}  // namespace

namespace glmbayes {
namespace env {

List EnvelopeBuild(
    NumericVector bStar,
    NumericMatrix A,
    NumericVector y,
    NumericMatrix x,
    NumericMatrix mu,
    NumericMatrix P,
    NumericVector alpha,
    NumericVector wt,
    std::string family,
    std::string link,
    int Gridtype,
    int n,
    int n_envopt,
    bool sortgrid,
    bool use_opencl,
    bool verbose
) {
  Rcpp::Function fn = glmbayes_core_fn("EnvelopeBuild_cpp_export");
  return fn(
    bStar, A, y, x, mu, P, alpha, wt,
    family, link, Gridtype, n, n_envopt,
    sortgrid, use_opencl, verbose
  );
}

List EnvelopeDispersionBuild(
    List Env,
    double Shape,
    double Rate,
    NumericMatrix P,
    NumericVector y,
    NumericMatrix x,
    NumericVector alpha,
    int n_obs,
    double RSS_post,
    double RSS_ML,
    NumericMatrix mu,
    NumericVector wt,
    double max_disp_perc,
    Nullable<double> disp_lower,
    Nullable<double> disp_upper,
    bool verbose,
    bool use_parallel
) {
  Rcpp::Function fn = glmbayes_core_fn("EnvelopeDispersionBuild_cpp_export");
  return fn(
    Env, Shape, Rate, P, y, x, alpha, n_obs, RSS_post, RSS_ML,
    mu, wt, max_disp_perc,
    nullable_double(disp_lower), nullable_double(disp_upper),
    verbose, use_parallel
  );
}

}  // namespace env

namespace sim {

Rcpp::List glmb_Standardize_Model(
    NumericVector y,
    NumericMatrix x,
    NumericMatrix P,
    NumericMatrix bstar,
    NumericMatrix A1
) {
  Rcpp::Function fn = glmbayes_core_fn("glmb_Standardize_Model_cpp_export");
  return fn(y, x, P, bstar, A1);
}

}  // namespace sim
}  // namespace glmbayes

NumericVector EnvBuildLinBound_cpp(
    NumericMatrix thetabars,
    NumericMatrix cbars,
    NumericVector y,
    NumericMatrix x,
    NumericMatrix P,
    NumericVector alpha,
    double dispstar
) {
  arma::mat thetabarsA = as<arma::mat>(thetabars);
  arma::mat cbarsA = as<arma::mat>(cbars);
  arma::vec yA = as<arma::vec>(y);
  arma::mat xA = as<arma::mat>(x);
  arma::mat PA = as<arma::mat>(P);
  arma::vec alphaA = as<arma::vec>(alpha);

  int gs = cbarsA.n_rows;

  arma::mat XtX = xA.t() * xA;
  arma::vec rhs = xA.t() * (yA - alphaA);
  arma::mat M = XtX + dispstar * PA;
  arma::mat Minv = arma::inv(M);
  arma::mat H1 = -Minv * PA * Minv;

  arma::mat V = -thetabarsA * PA + cbarsA;
  arma::mat Minv_cbars = cbarsA * Minv.t();
  arma::vec term1 = arma::sum(V % Minv_cbars, 1);

  arma::mat rhs_mat = arma::repmat(rhs, 1, gs);
  arma::mat H1_rhs = (H1 * (rhs_mat + dispstar * cbarsA.t())).t();
  arma::vec term2 = arma::sum(V % H1_rhs, 1);

  arma::vec result = term1 + term2;

  NumericVector out(gs);
  std::copy(result.begin(), result.end(), out.begin());
  return out;
}

NumericVector thetabar_const_cpp(
    NumericMatrix P,
    NumericMatrix cbars,
    NumericMatrix thetabars
) {
  arma::mat PA = as<arma::mat>(P);
  arma::mat cbarsA = as<arma::mat>(cbars);
  arma::mat thetabarsA = as<arma::mat>(thetabars);

  int gs = cbarsA.n_rows;
  arma::vec thetaconst(gs);

  for (int j = 0; j < gs; ++j) {
    arma::vec theta_temp = thetabarsA.row(j).t();
    arma::vec cbars_temp = cbarsA.row(j).t();
    thetaconst[j] = -0.5 * arma::as_scalar(theta_temp.t() * PA * theta_temp)
      + arma::as_scalar(cbars_temp.t() * theta_temp);
  }

  NumericVector out(gs);
  std::copy(thetaconst.begin(), thetaconst.end(), out.begin());
  return out;
}

double rss_face_at_disp(
    double dispersion,
    Rcpp::List cache,
    Rcpp::NumericVector cbars_j,
    Rcpp::NumericVector y,
    Rcpp::NumericMatrix x,
    Rcpp::NumericVector alpha,
    Rcpp::NumericVector wt
) {
  int l1 = cbars_j.size();
  Rcpp::NumericMatrix cbars_small(1, l1);
  for (int k = 0; k < l1; ++k) {
    cbars_small(0, k) = cbars_j[k];
  }

  arma::mat theta_row = glmbayes::fam::Inv_f3_with_disp(
    cache, dispersion, Rcpp::transpose(cbars_small)
  );
  arma::vec beta = theta_row.t();

  arma::vec y2(y.begin(), y.size(), false);
  arma::vec a2(alpha.begin(), alpha.size(), false);
  arma::mat X(x.begin(), x.nrow(), x.ncol(), false);
  arma::vec w(wt.begin(), wt.size(), false);

  arma::vec resid = (y2 - a2 - X * beta) % arma::sqrt(w);
  return arma::as_scalar(resid.t() * resid);
}

double UB2(
    double dispersion,
    Rcpp::List cache,
    Rcpp::NumericVector cbars_j,
    Rcpp::NumericVector y,
    Rcpp::NumericMatrix x,
    Rcpp::NumericVector alpha,
    Rcpp::NumericVector wt,
    double rss_min_global
) {
  double rss_val = rss_face_at_disp(
    dispersion, cache, cbars_j, y, x, alpha, wt
  );
  return (0.5 / dispersion) * (rss_val - rss_min_global);
}
