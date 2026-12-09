// [[Rcpp::depends(RcppArmadillo)]]
#include "mmpp_common.h"

// R-facing builders for the rate matrix Q and the detection-rate matrix L.
// Both are thin wrappers around the same builders used by the likelihood,
// gradient, and prediction engines (build_QMultiFlat / build_L_flat in
// mmpp_common.h), so get_Q(), make_sim_par(), etc. always describe exactly the
// model that is being fitted.

// [[Rcpp::export]]
arma::sp_mat build_Q_sparse(
    const arma::umat& from_to,
    const arma::vec& Xb_q_r,
    const arma::vec& Xb_q_m,
    int ns,
    int link_r = 1, double a_r = 1.0, double l_r = 0.0, double u_r = 0.0,
    int link_m = 1, double a_m = 1.0,
    int struc = 1, bool norm = true, double clip = 0.0)
{
  mmpp::QMultiFlat Q;
  mmpp::build_QMultiFlat(Q, from_to, Xb_q_r, Xb_q_m, ns, 1,
                         link_r, a_r, l_r, u_r, link_m, a_m,
                         struc, norm, clip, false);
  const arma::uword E = Q.E;
  arma::umat loc(2, E + (arma::uword)ns);
  arma::vec val(E + (arma::uword)ns);
  arma::uword k = 0;
  for (int i = 0; i < ns; ++i) {
    for (arma::uword s = Q.rp[i]; s < Q.rp[i + 1]; ++s, ++k) {
      loc(0, k) = (arma::uword)i;
      loc(1, k) = Q.ci[s];
      val(k) = Q.v[s];
    }
  }
  for (int i = 0; i < ns; ++i, ++k) {
    loc(0, k) = (arma::uword)i;
    loc(1, k) = (arma::uword)i;
    val(k) = -Q.qdiag[i];
  }
  return arma::sp_mat(true, loc, val, (arma::uword)ns, (arma::uword)ns, true, true);
}

// [[Rcpp::export]]
Rcpp::NumericMatrix build_L_mat(
    const Rcpp::IntegerVector& period_l,
    const Rcpp::IntegerVector& cell_l,
    const arma::vec& fix_l,
    const arma::vec& Xb_l,
    int ns, int np_l,
    int link_l = 1, double a_l = 1.0, double l_l = 0.0, double u_l = 0.0)
{
  std::vector<double> L;
  mmpp::build_L_flat(L, period_l, cell_l, fix_l, Xb_l, ns, np_l,
                     link_l, a_l, l_l, u_l);
  Rcpp::NumericMatrix out(ns, np_l);
  std::copy(L.begin(), L.end(), out.begin());
  return out;
}
