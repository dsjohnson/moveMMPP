// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <expQ2.h>
#include <algorithm>
#include <cmath>

using namespace Rcpp;
using namespace expQ2;
using namespace arma;

// [[Rcpp::export]]
arma::mat phi_exp_lnG(const arma::mat& phi, const arma::sp_mat& lnG, const double& prec = 1.0e-8) {
  arma::mat out = expQ2::sv_exp_Q(phi, lnG, prec, false, true);
  return out;
}

// [[Rcpp::export]]
arma::vec logit(const arma::vec& x, const double& L = 0.0, const double& U = 0.0) {
  if (L < 0.0) stop("'L' must be >= 0 for logistic constraint.");
  if ((U <= 0.0) || (U <= L)) stop("'U' must be > 0 and > L for logistic constraint.");
  arma::vec out(x.n_elem);
  for (arma::uword i = 0; i < x.n_elem; ++i) {
    const double xi = x(i);
    const double s = (xi >= 0.0) ? 1.0 / (1.0 + std::exp(-xi))
                                 : std::exp(xi) / (1.0 + std::exp(xi));
    out(i) = L + (U - L) * s;
  }
  return out;
}

double soft_plus1(const double& x, const double& a = 1.0) {
  return std::max(0.0, x) + std::log1p(std::exp(-std::abs(a * x))) / a;
}

// [[Rcpp::export]]
arma::vec soft_plus(const arma::vec& x, const double& a = 1.0) {
  if (a < 1.0) stop("'a' must be >= 1 for soft-plus link function.");
  arma::vec out(x.n_elem);
  for (arma::uword i = 0; i < x.n_elem; ++i) {
    out(i) = std::max(0.0, x(i)) + std::log1p(std::exp(-std::abs(a * x(i)))) / a;
  }
  return out;
}

// [[Rcpp::export]]
arma::sp_mat clip_Q(const arma::sp_mat& Q, double clip) {
  const arma::uword n = Q.n_rows;
  arma::sp_mat Cm(n, n);
  arma::vec qvals = -1.0 * arma::vec(Q.diag());
  arma::vec scale(n, arma::fill::ones);
  for (arma::uword i = 0; i < n; ++i) {
    if (qvals(i) > clip) scale(i) = clip / qvals(i);
  }
  Cm.diag() = scale;
  return Cm * Q;
}

// [[Rcpp::export]]
arma::sp_mat load_Q_mult(const arma::umat& from_to, const arma::vec& Xb_q_r, const arma::vec& Xb_q_m,
                         const int& ns, const int& link_r = 1, const int& link_m = 1,
                         const double& a_r = 1.0, const double& a_m = 1.0,
                         const bool& norm = true,
                         const double& l_r = 0.0, const double& u_r = 0.0,
                         const double& clip = 0.0) {
  arma::sp_mat Qr(ns, ns);
  arma::sp_mat Q(ns, ns);
  arma::vec Qm_vals;
  if (link_r == 1) {
    Qr.diag() = soft_plus(Xb_q_r, a_r);
  } else if (link_r == 3) {
    Qr.diag() = logit(Xb_q_r, l_r, u_r);
  } else {
    Qr.diag() = trunc_exp(Xb_q_r);
  }
  if (link_m == 1) {
    Qm_vals = soft_plus(Xb_q_m, a_m);
  } else if (link_m == 3 || link_m == 4) {
    // logistic: 1 / (1 + exp(-x))
    Qm_vals.set_size(Xb_q_m.n_elem);
    for (arma::uword e = 0; e < Xb_q_m.n_elem; ++e) {
      const double x = Xb_q_m(e);
      Qm_vals(e) = (x >= 0.0) ? 1.0 / (1.0 + std::exp(-x))
                              : std::exp(x) / (1.0 + std::exp(x));
    }
  } else {
    Qm_vals = trunc_exp(Xb_q_m);
  }

  arma::sp_mat Qm(from_to, Qm_vals, ns, ns);
  if (norm) {
    Qm = arma::normalise(Qm, 1, 1);
    Qm.diag().ones();
    Qm.diag() *= -1.0;
    Q = Qr * Qm;
  } else {
    Q = Qr * Qm;
    arma::sp_mat qii = sum(Q, 1);
    Q.diag() -= 1.0 * qii;
  }

  if (clip > 0.0 && link_r != 3) Q = clip_Q(Q, clip);
  return Q;
}

// [[Rcpp::export]]
arma::sp_mat load_Q_add(const arma::umat& from_to, const arma::vec& Xb_q_r, const arma::vec& Xb_q_m,
                        const int& ns, const int& link_r = 1, const int& link_m = 1,
                        const double& a_r = 1.0, const double& a_m = 1.0,
                        const double& l_r = 0.0, const double& u_r = 0.0,
                        const double& clip = 0.0) {
  arma::vec aij(from_to.n_cols, fill::ones);
  arma::sp_mat A(from_to, aij, ns, ns);
  arma::sp_mat Dfill(ns, ns);
  arma::vec Z_vals;
  if (link_r == 1) {
    Dfill.diag() = soft_plus(Xb_q_r, a_r);
  } else if (link_r == 3) {
    Dfill.diag() = logit(Xb_q_r, l_r, u_r);
  } else {
    Dfill.diag() = trunc_exp(Xb_q_r);
  }
  if (link_m == 1) {
    Z_vals = soft_plus(Xb_q_m, a_m);
  } else {
    Z_vals = trunc_exp(Xb_q_m);
  }
  arma::sp_mat D = Dfill * A;
  arma::sp_mat Z(from_to, Z_vals, ns, ns);
  arma::sp_mat Q = D + Z;
  Q.diag() -= sum(Q, 1);
  if (clip > 0.0) Q = clip_Q(Q, clip);
  return Q;
}

// [[Rcpp::export]]
arma::mat load_L(
    const arma::vec& period_l,
    const arma::vec& cell_l,
    const arma::vec& fix_l,
    const arma::vec& Xb_l,
    const int& ns, const int& np,
    const int& link_l = 1,
    const double& a_l = 1.0,
    const double& l_l = 0.0,
    const double& u_l = 0.0
) {
  arma::mat L_mat(ns, np, arma::fill::zeros);
  const arma::uword n = period_l.n_elem;

  for (arma::uword i = 0; i < n; ++i) {
    const arma::uword ci = (arma::uword)cell_l(i);
    const arma::uword pi = (arma::uword)period_l(i);
    if (!R_finite(fix_l(i))) {
      if (link_l == 1) {
        L_mat(ci, pi) = soft_plus1(Xb_l(i), a_l);
      } else if (link_l == 3) {
        const double x = Xb_l(i);
        const double s = (x >= 0.0) ? 1.0 / (1.0 + std::exp(-x))
                                    : std::exp(x) / (1.0 + std::exp(x));
        L_mat(ci, pi) = l_l + (u_l - l_l) * s;
      } else {
        L_mat(ci, pi) = trunc_exp(Xb_l(i));
      }
    } else {
      L_mat(ci, pi) = fix_l(i);
    }
  }
  return L_mat;
}
