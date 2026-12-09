// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::interfaces(r, cpp)]]

#include <RcppArmadillo.h>
#include <cmath>

using namespace Rcpp;
using namespace arma;

// Prototype for fast engine in mmpp_n2ll.cpp
Rcpp::List mmpp_n2ll_arma(
    const Rcpp::IntegerVector& id,
    const Rcpp::IntegerVector& period,
    const arma::vec& dt,
    const Rcpp::IntegerVector& cell,
    int ns, int np,
    const arma::vec& Xb_l,
    const arma::vec& fix_l,
    const Rcpp::IntegerVector& period_l,
    const Rcpp::IntegerVector& cell_l,
    int np_l,
    const arma::umat& from_to,
    const arma::vec& Xb_q_r,
    const arma::vec& Xb_q_m,
    int np_q,
    double eq_prec,
    int link_l, double a_l, double l_l, double u_l,
    int link_r, double a_r, double l_r, double u_r,
    int link_m, double a_m,
    int struc, bool norm, double clip,
    int nthreads, double prune, double drop);

// Backward-compatible entry point (also called by mmpp_nimble_wrapper.cpp).
// Delegates directly to the fast support-tracking / step-adaptive engine.
// [[Rcpp::export]]
Rcpp::List mmpp_arma(const arma::vec& id, const arma::vec& period,
                     const arma::vec& dt, const arma::vec& cell,
                     const int& ns, const int& np,
                     const arma::vec& Xb_l,
                     const arma::vec& fix_l,
                     const arma::vec& period_l, const arma::vec& cell_l,
                     const arma::umat& from_to,
                     const arma::vec& Xb_q_r, const arma::vec& Xb_q_m,
                     const double& eq_prec = 1.0e-8,
                     const int& link_l = 1,
                     const int& link_r = 1,
                     const int& link_m = 1,
                     const int& struc = 1,
                     const double& a_l = 1.0,
                     const double& a_r = 1.0,
                     const double& a_m = 1.0,
                     const bool& norm = true)
{
  const arma::uword N = cell.n_elem;
  Rcpp::IntegerVector id_i(N), period_i(N), cell_i(N);
  for (arma::uword i = 0; i < N; ++i) {
    id_i[i] = (int)std::llround(id[i]);
    period_i[i] = R_finite(period[i]) ? (int)std::llround(period[i]) : 0;
    cell_i[i] = R_finite(cell[i]) ? (int)std::llround(cell[i]) : NA_INTEGER;
  }

  const arma::uword nl = period_l.n_elem;
  Rcpp::IntegerVector period_l_i(nl), cell_l_i(nl);
  for (arma::uword i = 0; i < nl; ++i) {
    period_l_i[i] = (int)std::llround(period_l[i]);
    cell_l_i[i] = (int)std::llround(cell_l[i]);
  }

  const int np_q = ((int)Xb_q_r.n_elem == ns * np && np > 1) ||
                   (Xb_q_m.n_elem == from_to.n_cols * (arma::uword)np && np > 1)
                       ? np
                       : 1;

  // fit_mmpp() collapses period-constant lambda designs to a single period
  // (period_l all 0, np_l = 1) even when np > 1. Infer np_l from period_l so
  // that data_list objects from fit_mmpp() can be passed straight through.
  int np_l = 1;
  for (arma::uword i = 0; i < nl; ++i) {
    if (period_l_i[i] != 0) { np_l = np; break; }
  }

  Rcpp::List res = mmpp_n2ll_arma(
      id_i, period_i, dt, cell_i, ns, np,
      Xb_l, fix_l, period_l_i, cell_l_i, np_l,
      from_to, Xb_q_r, Xb_q_m, np_q,
      eq_prec,
      link_l, a_l, 0.0, 0.0,
      link_r, a_r, 0.0, 0.0,
      link_m, a_m,
      struc, norm, 0.0,
      1, 0.0, 0.0);

  arma::vec per_id = Rcpp::as<arma::vec>(res["n2ll"]);
  double n2ll = arma::accu(per_id);
  return Rcpp::List::create(Rcpp::Named("n2ll") = n2ll);
}
