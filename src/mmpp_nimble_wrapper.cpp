// Plain-C entry point for NIMBLE (nimbleExternalCall); declared in
// inst/include/moveMMPP_nimble.h. Calls the same engine as mmpp_ll().
#include "mmpp_common.h"
#include "../inst/include/moveMMPP_nimble.h"

Rcpp::List mmpp_n2ll_arma(
    const Rcpp::IntegerVector& id, const Rcpp::IntegerVector& period,
    const arma::vec& dt, const Rcpp::IntegerVector& cell,
    int ns, int np,
    const arma::vec& Xb_l, const arma::vec& fix_l,
    const Rcpp::IntegerVector& period_l, const Rcpp::IntegerVector& cell_l, int np_l,
    const arma::umat& from_to, const arma::vec& Xb_q_r, const arma::vec& Xb_q_m, int np_q,
    double eq_prec,
    int link_l, double a_l, double l_l, double u_l,
    int link_r, double a_r, double l_r, double u_r,
    int link_m, double a_m,
    int struc, bool norm, double clip,
    int nthreads, double drop, double max_unif);

namespace {
// Same default as fit_mmpp(max_unif = 1e6). Exceeding it raises an error, caught below, so the
// log-likelihood is -Inf and an MCMC proposal with an absurd movement rate is simply rejected
// instead of stalling the sampler.
const double kNimbleMaxUnif = 1e6;
inline int as_int(double x) { return R_finite(x) ? (int)std::llround(x) : NA_INTEGER; }
}

extern "C" double c_mmpp_loglik(
    double* id_ptr, int n_id,
    double* period_ptr, int n_period,
    double* dt_ptr, int n_dt,
    double* cell_ptr, int n_cell,
    int ns, int np,
    double* Xb_l_ptr, int n_Xb_l,
    double* fix_l_ptr, int n_fix_l,
    double* period_l_ptr, int n_period_l,
    double* cell_l_ptr, int n_cell_l,
    double* from_to_ptr, int n_from_to_rows, int n_from_to_cols,
    double* Xb_q_r_ptr, int n_Xb_q_r,
    double* Xb_q_m_ptr, int n_Xb_q_m,
    double eq_prec,
    int link_l, int link_r, int link_m, int struc,
    double a_l, double a_r, double a_m, int norm_int,
    double l_l, double u_l, double l_r, double u_r, double clip,
    int nthreads, double drop,
    int log_p)
{
  try {
    Rcpp::IntegerVector id(n_id), period(n_period), cell(n_cell);
    for (int i = 0; i < n_id; ++i) id[i] = as_int(id_ptr[i]);
    for (int i = 0; i < n_period; ++i) period[i] = R_finite(period_ptr[i]) ? as_int(period_ptr[i]) : 0;
    for (int i = 0; i < n_cell; ++i) cell[i] = as_int(cell_ptr[i]);  // < 0 or NaN = no detection

    Rcpp::IntegerVector period_l(n_period_l), cell_l(n_cell_l);
    int np_l = 1;
    for (int i = 0; i < n_period_l; ++i) {
      period_l[i] = as_int(period_l_ptr[i]);
      if (period_l[i] != 0) np_l = np;  // period-collapsed lambda designs have period_l == 0
    }
    for (int i = 0; i < n_cell_l; ++i) cell_l[i] = as_int(cell_l_ptr[i]);

    const arma::vec dt(dt_ptr, n_dt, false, true);
    const arma::vec Xb_l(Xb_l_ptr, n_Xb_l, false, true);
    const arma::vec fix_l(fix_l_ptr, n_fix_l, false, true);
    const arma::vec Xb_q_r(Xb_q_r_ptr, n_Xb_q_r, false, true);
    const arma::vec Xb_q_m(Xb_q_m_ptr, n_Xb_q_m, false, true);
    const arma::mat ft(from_to_ptr, n_from_to_rows, n_from_to_cols, false, true);
    const arma::umat from_to = arma::conv_to<arma::umat>::from(ft);

    const int np_q = (np > 1 && (n_Xb_q_r == ns * np || n_Xb_q_m == n_from_to_cols * np)) ? np : 1;

    Rcpp::List res = mmpp_n2ll_arma(
        id, period, dt, cell, ns, np,
        Xb_l, fix_l, period_l, cell_l, np_l,
        from_to, Xb_q_r, Xb_q_m, np_q,
        eq_prec,
        link_l, a_l, l_l, u_l,
        link_r, a_r, l_r, u_r,
        link_m, a_m,
        struc, norm_int != 0, clip,
        nthreads < 1 ? 1 : nthreads, drop, kNimbleMaxUnif);
    const double ll = -0.5 * arma::accu(Rcpp::as<arma::vec>(res["n2ll"]));
    return log_p ? ll : std::exp(ll);
  } catch (...) {
    return log_p ? R_NegInf : 0.0;
  }
}

// Make c_mmpp_loglik available to other compiled code (e.g. NIMBLE) through
// R_GetCCallable("moveMMPP", "c_mmpp_loglik"); see inst/include/moveMMPP_nimble_shim.c.
// [[Rcpp::init]]
void moveMMPP_register_ccallables(DllInfo* dll) {
  R_RegisterCCallable("moveMMPP", "c_mmpp_loglik", (DL_FUNC) &c_mmpp_loglik);
}
