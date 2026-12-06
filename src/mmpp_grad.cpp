// [[Rcpp::depends(RcppArmadillo)]]
#include "mmpp_common.h"
#include <deque>
#ifdef _OPENMP
#include <omp.h>
#endif

// ===========================================================================
// Exact MMPP -2 log-likelihood AND analytic gradient in one forward pass.
//
// Parameters are ordered:
//   [0 .. kl - 1]           : beta_l    (detection rates lambda)
//   [kl .. kl + kr - 1]     : beta_q_r  (residency / base movement rates)
//   [kl + kr .. np_par - 1] : beta_q_m  (directional movement preferences)
//
// Forward-mode tangent propagation of uniformization with fixed local rate alpha_step:
//   G = Q - L,   P = I + G / alpha_step
//   Off-diagonal (i -> j, j != i): P_ij = Q_ij / alpha_step
//     dP_ij / d(beta_l) = 0
//     dP_ij / d(beta_q) = dQ_ij / alpha_step
//   Diagonal (i -> i): P_ii = 1 - (qdiag_i + lambda_i) / alpha_step
//     dP_ii / d(beta_l) = -dlambda_i / alpha_step
//     dP_ii / d(beta_q) =  dQ_ii / alpha_step
//
// At every sighting (cell >= 0):
//   u = v[c] * lambda[c]
//   d log u / d theta = dv[c] / v[c] + (dlambda[c] / lambda[c] for beta_l)
//   and phi resets to e_c with ZERO derivatives, so inter-sighting blocks are
//   completely independent and run in parallel with OpenMP.
// ===========================================================================

namespace {

using namespace mmpp;

struct QMultiGrad {
  arma::uword ns = 0;
  arma::uword E = 0;
  int np_q = 1;
  int npq = 0; // kr + km
  std::vector<arma::uword> rp, ci; // off-diagonal CSR (ns+1, E)
  std::vector<double> v;           // np_q * E
  std::vector<double> dv;          // np_q * E * npq (row-major per edge)
  std::vector<double> qdiag;       // np_q * ns (-Q_ii >= 0)
  std::vector<double> dqdiag;      // np_q * ns * npq (dQ_ii / dtheta_q, signed!)
};

void build_QMultiGrad(
    QMultiGrad& Q,
    const arma::umat& from_to,
    const arma::vec& Xb_q_r, const arma::vec& Xb_q_m,
    const arma::mat& X_q_r, const arma::mat& X_q_m,
    int ns, int np_q,
    int link_r, double a_r, double l_r, double u_r,
    int link_m, double a_m,
    int struc, bool norm, double clip)
{
  const arma::uword E = from_to.n_cols;
  const int kr = (int)X_q_r.n_cols;
  const int km = (int)X_q_m.n_cols;
  const int npq = kr + km;

  const bool r_tv = ((int)Xb_q_r.n_elem == ns * np_q && np_q > 1);
  const bool m_tv = ((int)Xb_q_m.n_elem == (int)E * np_q && np_q > 1);
  if (!r_tv && (int)Xb_q_r.n_elem != ns)
    Rcpp::stop("length(Xb_q_r) must equal ns or ns * np_q");
  if (!m_tv && Xb_q_m.n_elem != E)
    Rcpp::stop("length(Xb_q_m) must equal ncol(from_to) or ncol(from_to) * np_q");
  if ((int)X_q_r.n_rows != (r_tv ? ns * np_q : ns))
    Rcpp::stop("nrow(X_q_r) does not match Xb_q_r");
  if (km > 0 && (int)X_q_m.n_rows != (m_tv ? (int)E * np_q : (int)E))
    Rcpp::stop("nrow(X_q_m) does not match Xb_q_m");

  const int eff_link_m = (struc == 3) ? 4 : link_m;
  const bool eff_norm = (struc == 1) ? norm : false;
  const bool do_clip = (clip > 0.0) && !(struc != 2 && link_r == 3);

  Q.ns = (arma::uword)ns;
  Q.E = E;
  Q.np_q = np_q;
  Q.npq = npq;

  std::vector<arma::uword> cnt(ns, 0);
  for (arma::uword e = 0; e < E; ++e) {
    const arma::uword i = from_to(0, e);
    const arma::uword j = from_to(1, e);
    if (i >= (arma::uword)ns || j >= (arma::uword)ns)
      Rcpp::stop("from_to index out of range");
    if (i == j) Rcpp::stop("from_to contains self transitions");
    cnt[i]++;
  }
  Q.rp.assign(ns + 1, 0);
  for (int i = 0; i < ns; ++i) Q.rp[i + 1] = Q.rp[i] + cnt[i];
  Q.ci.assign(E, 0);
  std::vector<arma::uword> pos(Q.rp.begin(), Q.rp.begin() + ns);
  std::vector<arma::uword> edge_slot(E, 0);
  for (arma::uword e = 0; e < E; ++e) {
    const arma::uword i = from_to(0, e);
    const arma::uword j = from_to(1, e);
    const arma::uword s = pos[i]++;
    Q.ci[s] = j;
    edge_slot[e] = s;
  }

  Q.v.assign((std::size_t)np_q * E, 0.0);
  Q.dv.assign((std::size_t)np_q * E * (std::size_t)npq, 0.0);
  Q.qdiag.assign((std::size_t)np_q * ns, 0.0);
  Q.dqdiag.assign((std::size_t)np_q * ns * (std::size_t)npq, 0.0);

  std::vector<double> r_vec(ns), dr_vec(ns), m_vec(E), dm_vec(E);
  std::vector<double> Sm(eff_norm ? ns : 0, 0.0);
  std::vector<double> Sdm(eff_norm ? (std::size_t)ns * (std::size_t)std::max(km, 1) : 0, 0.0);
  std::vector<double> dqi(std::max(npq, 1), 0.0);

  for (int p = 0; p < np_q; ++p) {
    const std::size_t r_off = r_tv ? (std::size_t)p * ns : 0;
    const std::size_t m_off = m_tv ? (std::size_t)p * E : 0;
    if (p == 0 || r_tv) {
      for (int i = 0; i < ns; ++i) {
        link_val_deriv(link_r, Xb_q_r[r_off + i], a_r, l_r, u_r, r_vec[i], dr_vec[i]);
      }
    }
    if (p == 0 || m_tv) {
      for (arma::uword e = 0; e < E; ++e) {
        link_val_deriv(eff_link_m, Xb_q_m[m_off + e], a_m, 0.0, 0.0, m_vec[e], dm_vec[e]);
      }
      if (eff_norm) {
        std::fill(Sm.begin(), Sm.end(), 0.0);
        std::fill(Sdm.begin(), Sdm.end(), 0.0);
        for (arma::uword e = 0; e < E; ++e) {
          const arma::uword i = from_to(0, e);
          Sm[i] += std::abs(m_vec[e]);
          for (int k = 0; k < km; ++k) {
            Sdm[i * (std::size_t)km + k] += dm_vec[e] * X_q_m(m_off + e, k);
          }
        }
      }
    }

    double* vp = Q.v.data() + (std::size_t)p * E;
    double* dvp = npq ? (Q.dv.data() + (std::size_t)p * E * npq) : nullptr;
    double* dp = Q.qdiag.data() + (std::size_t)p * ns;
    double* ddp = npq ? (Q.dqdiag.data() + (std::size_t)p * ns * npq) : nullptr;
    std::fill(dp, dp + ns, 0.0);
    if (npq) std::fill(ddp, ddp + (std::size_t)ns * npq, 0.0);

    for (arma::uword e = 0; e < E; ++e) {
      const arma::uword i = from_to(0, e);
      const arma::uword s = edge_slot[e];
      double* de = npq ? (dvp + s * (std::size_t)npq) : nullptr;
      double* di = npq ? (ddp + i * (std::size_t)npq) : nullptr;

      if (struc == 2) {
        // Additive: Q_ij = r_i + m_ij
        vp[s] = r_vec[i] + m_vec[e];
        for (int k = 0; k < kr; ++k) de[k] = dr_vec[i] * X_q_r(r_off + i, k);
        for (int k = 0; k < km; ++k) de[kr + k] = dm_vec[e] * X_q_m(m_off + e, k);
      } else {
        // Multiplicative / logistic
        const double mt = eff_norm ? (Sm[i] > 0.0 ? m_vec[e] / Sm[i] : 0.0) : m_vec[e];
        vp[s] = r_vec[i] * mt;
        for (int k = 0; k < kr; ++k) de[k] = dr_vec[i] * X_q_r(r_off + i, k) * mt;
        for (int k = 0; k < km; ++k) {
          const double dmt = eff_norm
              ? (Sm[i] > 0.0
                     ? (dm_vec[e] * X_q_m(m_off + e, k) * Sm[i] -
                        m_vec[e] * Sdm[i * (std::size_t)km + k]) /
                           (Sm[i] * Sm[i])
                     : 0.0)
              : dm_vec[e] * X_q_m(m_off + e, k);
          de[kr + k] = r_vec[i] * dmt;
        }
      }
      dp[i] += vp[s];
      for (int k = 0; k < npq; ++k) di[k] -= de[k];
    }

    if (eff_norm) {
      for (int i = 0; i < ns; ++i) {
        dp[i] = r_vec[i];
        if (npq) {
          double* di = ddp + (std::size_t)i * npq;
          for (int k = 0; k < kr; ++k) di[k] = -dr_vec[i] * X_q_r(r_off + i, k);
          for (int k = kr; k < npq; ++k) di[k] = 0.0;
        }
      }
    }

    if (do_clip) {
      for (int i = 0; i < ns; ++i) {
        const double qi = dp[i];
        if (!(qi > clip)) continue;
        const double f = clip / qi;
        double* di = npq ? (ddp + (std::size_t)i * npq) : nullptr;
        for (int k = 0; k < npq; ++k) dqi[k] = -di[k]; // d(q_i) = -d(Q_ii)
        // Clipped diagonal is constant -clip, so d(-clip)/dtheta = 0!
        dp[i] = clip;
        for (int k = 0; k < npq; ++k) di[k] = 0.0;
        for (arma::uword s = Q.rp[i]; s < Q.rp[i + 1]; ++s) {
          double* de = npq ? (dvp + s * (std::size_t)npq) : nullptr;
          for (int k = 0; k < npq; ++k) {
            de[k] = f * (de[k] - vp[s] * dqi[k] / qi);
          }
          vp[s] *= f;
        }
      }
    }
  }
}

// Build flat L_mat (ns x np_l) and row-major dL ((np_l * ns) x kl)
void build_L_grad(
    std::vector<double>& L_mat,
    std::vector<double>& dL,
    const Rcpp::IntegerVector& period_l,
    const Rcpp::IntegerVector& cell_l,
    const arma::vec& fix_l,
    const arma::vec& Xb_l,
    const arma::mat& X_l,
    int ns, int np_l,
    int link_l, double a_l, double l_l, double u_l)
{
  const std::size_t n = (std::size_t)period_l.size();
  const int kl = (int)X_l.n_cols;
  if ((std::size_t)cell_l.size() != n || fix_l.n_elem != n || Xb_l.n_elem != n || X_l.n_rows != n)
    Rcpp::stop("period_l, cell_l, fix_l, Xb_l, and nrow(X_l) must match");

  L_mat.assign((std::size_t)ns * np_l, 0.0);
  dL.assign((std::size_t)ns * np_l * (std::size_t)kl, 0.0);
  const int* pl_ptr = period_l.begin();
  const int* cl_ptr = cell_l.begin();

  for (std::size_t r = 0; r < n; ++r) {
    const int p = pl_ptr[r];
    const int c = cl_ptr[r];
    if (p == NA_INTEGER || c == NA_INTEGER || p < 0 || p >= np_l || c < 0 || c >= ns) continue;
    const std::size_t slot = (std::size_t)p * ns + c;
    if (R_finite(fix_l[r])) {
      L_mat[slot] = fix_l[r];
      // derivative is 0 (already zero-initialized)
    } else {
      double f = 0.0, df = 0.0;
      link_val_deriv(link_l, Xb_l[r], a_l, l_l, u_l, f, df);
      L_mat[slot] = f;
      double* dlp = dL.data() + slot * (std::size_t)kl;
      for (int k = 0; k < kl; ++k) dlp[k] = df * X_l(r, k);
    }
  }
}

struct WorkG {
  int S;
  std::vector<double> vc, vn, res;
  std::vector<unsigned int> mark_n, mark_r;
  std::vector<arma::uword> act, nact, ract;
  std::vector<arma::uword> sav_i;
  std::vector<double> sav_v;
  std::vector<double> target_res; // length S
  std::vector<double> Dk, thr_d;  // length np_par
  unsigned int stamp_n = 0, stamp_r = 0;
  WorkG(arma::uword ns, int S_)
      : S(S_),
        vc(ns * (std::size_t)S_, 0.0),
        vn(ns * (std::size_t)S_, 0.0),
        res(ns * (std::size_t)S_, 0.0),
        mark_n(ns, 0),
        mark_r(ns, 0),
        target_res(S_, 0.0),
        Dk(std::max(S_ - 1, 1), 0.0),
        thr_d(std::max(S_ - 1, 1), 0.0) {
    act.reserve(1024);
    nact.reserve(1024);
    ract.reserve(1024);
  }
};

struct CkptG {
  arma::uword step;
  std::vector<arma::uword> idx;
  std::vector<double> val;
  double ll;
  std::vector<double> g;
  double e, amp;
};

inline bool any_nz(const double* x, int S) {
  for (int c = 0; c < S; ++c) if (x[c] != 0.0) return true;
  return false;
}

inline void zero_cell(std::vector<double>& x, arma::uword j, int S) {
  double* p = &x[j * (std::size_t)S];
  for (int c = 0; c < S; ++c) p[c] = 0.0;
}

// Drop cell j only if value < thr AND for every derivative k with Dk[k] > 0, |x[1+k]| < thr_d[k].
// Computing Dk dynamically per mat-vec ensures scale-invariant dropping even when starting from
// a sighting e_c where all initial derivatives are 0.
inline bool negligible_g(const double* x, int np_par, double thr,
                         const double* Dk, const double* thr_d) {
  if (x[0] >= thr) return false;
  for (int k = 0; k < np_par; ++k) {
    if (Dk[k] > 0.0 && std::abs(x[1 + k]) >= thr_d[k]) return false;
  }
  return true;
}

template <int KL, int NPQ>
double propagate_t(
    WorkG& ws,
    const QMultiGrad& Q, int pq,
    const double* dL_p, int kl_rt,
    const double* gdiag_p,
    double alpha_step, double alpha_0_p,
    double t, double tol, double drop,
    int target_cell, Ctl& ctl, double log_tol_ext,
    double& alpha_req)
{
  const int kl = (KL >= 0) ? KL : kl_rt;
  const int npq = (NPQ >= 0) ? NPQ : Q.npq;
  const int np_par = kl + npq;
  const int S = 1 + np_par;

  alpha_req = 0.0;
  double dropped = 0.0;
  if (target_cell >= 0) {
    std::fill(ws.target_res.begin(), ws.target_res.end(), 0.0);
  } else {
    ws.ract.clear();
    ++ws.stamp_r;
  }

  if (t <= 0.0 || alpha_step <= 0.0) {
    if (target_cell >= 0) {
      const double* x = &ws.vc[(std::size_t)target_cell * S];
      for (int c = 0; c < S; ++c) ws.target_res[c] = x[c];
      for (arma::uword i : ws.act) zero_cell(ws.vc, i, S);
    } else {
      for (arma::uword i : ws.act) {
        double* r = &ws.res[i * (std::size_t)S];
        double* x = &ws.vc[i * (std::size_t)S];
        for (int c = 0; c < S; ++c) {
          r[c] = x[c];
          x[c] = 0.0;
        }
        ws.mark_r[i] = ws.stamp_r;
        ws.ract.push_back(i);
      }
    }
    ws.act.clear();
    return 0.0;
  }

  const arma::uword* Qrp = Q.rp.data();
  const arma::uword* Qci = Q.ci.data();
  const double* Qv = Q.v.data() + (std::size_t)pq * Q.E;
  const double* Qdv = npq ? (Q.dv.data() + (std::size_t)pq * Q.E * npq) : nullptr;
  const double* Qdqdiag = npq ? (Q.dqdiag.data() + (std::size_t)pq * Q.ns * npq) : nullptr;
  const double inv_a = 1.0 / alpha_step;
  const double alpha = alpha_step * t;
  int m_lower, m;
  if (log_tol_ext < 0.0) {
    m_lower = 0;
    m = poisson_m_upper(alpha, log_tol_ext);
  } else {
    poisson_window(alpha, tol, m_lower, m);
  }
  const double la = std::log(alpha);
  const bool check_viol = (alpha_step < alpha_0_p);
  double pn = 0.0;

  for (int n = 0; n <= m; ++n) {
    if (n >= m_lower) {
      if (n == m_lower || ((n - m_lower) & 127) == 0) {
        pn = std::exp(n * la - alpha - std::lgamma(n + 1.0));
      } else {
        pn *= alpha / (double)n;
      }
      if (target_cell >= 0) {
        const double* x = &ws.vc[(std::size_t)target_cell * S];
        double* tr = ws.target_res.data();
        for (int c = 0; c < S; ++c) tr[c] += pn * x[c];
      } else {
        for (arma::uword i : ws.act) {
          double* r = &ws.res[i * (std::size_t)S];
          if (ws.mark_r[i] != ws.stamp_r) {
            ws.mark_r[i] = ws.stamp_r;
            ws.ract.push_back(i);
            for (int c = 0; c < S; ++c) r[c] = 0.0;
          }
          const double* x = &ws.vc[i * (std::size_t)S];
          for (int c = 0; c < S; ++c) r[c] += pn * x[c];
        }
      }
    }

    if (n < m) {
      ++ws.stamp_n;
      ws.nact.clear();
      const double* vc = ws.vc.data();
      double* vn = ws.vn.data();
      unsigned int* mn = ws.mark_n.data();
      const unsigned int stn = ws.stamp_n;

      for (arma::uword i : ws.act) {
        const double* x = &vc[i * (std::size_t)S];
        const double x0 = x[0];
        const double x0_a = x0 * inv_a;

        // Diagonal (i -> i): P_ii = 1 - gdiag_p[i] / alpha_step
        // dP_ii/dbeta_l = -dL[i, k] / alpha_step, dP_ii/dbeta_q = dqdiag[i, k] / alpha_step
        {
          double* y = &vn[i * (std::size_t)S];
          if (mn[i] != stn) {
            mn[i] = stn;
            ws.nact.push_back(i);
            for (int c = 0; c < S; ++c) y[c] = 0.0;
          }
          const double pv = 1.0 - gdiag_p[i] * inv_a;
          const double* dl_i = kl ? (dL_p + i * (std::size_t)kl) : nullptr;
          const double* dq_i = npq ? (Qdqdiag + i * (std::size_t)npq) : nullptr;
          y[0] += x0 * pv;
          for (int k = 0; k < kl; ++k) y[1 + k] += x[1 + k] * pv - x0_a * dl_i[k];
          for (int k = 0; k < npq; ++k) y[1 + kl + k] += x[1 + kl + k] * pv + x0_a * dq_i[k];
        }

        // Off-diagonals (i -> j): P_ij = Q_ij / alpha_step, dP_ij/dbeta_l = 0
        for (arma::uword e = Qrp[i]; e < Qrp[i + 1]; ++e) {
          const arma::uword j = Qci[e];
          double* y = &vn[j * (std::size_t)S];
          if (mn[j] != stn) {
            mn[j] = stn;
            ws.nact.push_back(j);
            for (int c = 0; c < S; ++c) y[c] = 0.0;
          }
          const double pv = Qv[e] * inv_a;
          const double* dq_e = npq ? (Qdv + e * (std::size_t)npq) : nullptr;
          y[0] += x0 * pv;
          for (int k = 0; k < kl; ++k) y[1 + k] += x[1 + k] * pv;
          for (int k = 0; k < npq; ++k) y[1 + kl + k] += x[1 + kl + k] * pv + x0_a * dq_e[k];
        }
      }

      for (arma::uword i : ws.act) zero_cell(ws.vc, i, S);
      std::swap(ws.vc, ws.vn);
      std::swap(ws.act, ws.nact);

      double max_viol = 0.0;
      if (drop > 0.0 && !ws.act.empty()) {
        const double thr = drop / ((double)std::max(m, 1) * (double)ws.act.size());
        double* Dk = ws.Dk.data();
        double* thr_d = ws.thr_d.data();
        for (int k = 0; k < np_par; ++k) Dk[k] = 0.0;
        for (arma::uword j : ws.act) {
          const double* x = &ws.vc[j * (std::size_t)S];
          for (int k = 0; k < np_par; ++k) Dk[k] += std::abs(x[1 + k]);
        }
        for (int k = 0; k < np_par; ++k) thr_d[k] = thr * Dk[k];
        std::size_t w = 0;
        for (std::size_t q = 0; q < ws.act.size(); ++q) {
          const arma::uword j = ws.act[q];
          if (negligible_g(&ws.vc[j * (std::size_t)S], np_par, thr, Dk, thr_d)) {
            dropped += ws.vc[j * (std::size_t)S];
            zero_cell(ws.vc, j, S);
          } else {
            ws.act[w++] = j;
            if (check_viol && gdiag_p[j] > alpha_step)
              max_viol = std::max(max_viol, gdiag_p[j]);
          }
        }
        ws.act.resize(w);
      } else if (check_viol) {
        for (arma::uword j : ws.act) {
          if (gdiag_p[j] > alpha_step) max_viol = std::max(max_viol, gdiag_p[j]);
        }
      }

      if (max_viol > 0.0) {
        for (arma::uword i : ws.act) zero_cell(ws.vc, i, S);
        if (target_cell < 0) {
          for (arma::uword j : ws.ract) zero_cell(ws.res, j, S);
          ws.ract.clear();
        }
        ws.act.clear();
        alpha_req = max_viol;
        return 0.0;
      }

      if ((n & 63) == 63 && ctl.stop()) break;
    }
  }

  for (arma::uword i : ws.act) zero_cell(ws.vc, i, S);
  ws.act.clear();
  return dropped;
}

double propagate_g(
    WorkG& ws,
    const QMultiGrad& Q, int pq,
    const double* dL_p, int kl,
    const double* gdiag_p,
    double alpha_step, double alpha_0_p,
    double t, double tol, double drop,
    int target_cell, Ctl& ctl, double log_tol_ext,
    double& alpha_req)
{
  const int npq = Q.npq;
#define MMPP_PG(A, B) \
  if (kl == A && npq == B) \
    return propagate_t<A, B>(ws, Q, pq, dL_p, kl, gdiag_p, alpha_step, alpha_0_p, \
                             t, tol, drop, target_cell, ctl, log_tol_ext, alpha_req);
  MMPP_PG(1, 1) MMPP_PG(1, 2) MMPP_PG(1, 3) MMPP_PG(1, 4) MMPP_PG(1, 5)
  MMPP_PG(2, 1) MMPP_PG(2, 2) MMPP_PG(2, 3) MMPP_PG(2, 4) MMPP_PG(2, 5)
  MMPP_PG(3, 1) MMPP_PG(3, 2) MMPP_PG(3, 3) MMPP_PG(3, 4) MMPP_PG(3, 5)
  MMPP_PG(4, 1) MMPP_PG(4, 2) MMPP_PG(4, 3) MMPP_PG(4, 4)
#undef MMPP_PG
  return propagate_t<-1, -1>(ws, Q, pq, dL_p, kl, gdiag_p, alpha_step, alpha_0_p,
                             t, tol, drop, target_cell, ctl, log_tol_ext, alpha_req);
}

inline void normalise_g(WorkG& ws, int np_par, double u, const std::vector<double>& du,
                        double& ll, double* g) {
  const int S = ws.S;
  ll += std::log(u);
  for (int k = 0; k < np_par; ++k) g[k] += du[k] / u;
  for (arma::uword j : ws.act) {
    double* x = &ws.vc[j * (std::size_t)S];
    x[0] /= u;
    for (int k = 0; k < np_par; ++k) x[1 + k] = x[1 + k] / u - x[0] * du[k] / u;
  }
}

double eval_block_g(
    const Block& blk,
    const int* period,
    const double* dt,
    const int* cell,
    const QMultiGrad& Q,
    const std::vector<double>& L_mat,
    const std::vector<double>& dL, int np_l, int kl,
    const std::vector<double>& gdiag, const std::vector<double>& alpha_0, int np_g,
    int np_par, double tol, double prune, double drop,
    Ctl& ctl, std::vector<int>& zobs, WorkG& ws, double* g)
{
  const arma::uword ns = Q.ns;
  const int S = ws.S;
  double ll = 0.0;
  std::vector<double> du(np_par, 0.0);

  // Start at exact point mass e_{cell[blk.start]} with zero derivatives
  ws.act.clear();
  const arma::uword c0 = (arma::uword)cell[blk.start];
  zero_cell(ws.vc, c0, S);
  ws.vc[c0 * (std::size_t)S] = 1.0;
  ws.act.push_back(c0);

  std::deque<CkptG> hist;
  arma::uword exact_until = 0;

  for (arma::uword i = blk.start + 1; i <= blk.end; ++i) {
    if (*ctl.abort || (((i - blk.start) & 7) == 0 && ctl.stop())) break;

    const int p = period[i];
    const int pq = (Q.np_q == 1) ? 0 : p;
    const int pl = (np_l == 1) ? 0 : p;
    const int pg = (np_g == 1) ? 0 : p;
    const double* gdiag_p = gdiag.data() + (std::size_t)pg * ns;
    const double alpha_0_p = alpha_0[pg];
    const double* lam_p = L_mat.data() + (std::size_t)pl * ns;
    const double* dL_p = kl ? (dL.data() + (std::size_t)pl * ns * kl) : nullptr;

    const int ci = cell[i];
    const bool is_obs = (ci != NA_INTEGER && ci >= 0);
    const int target_cell = is_obs ? ci : -1;

    if (is_obs && !(lam_p[ci] > 0.0)) {
      for (arma::uword j : ws.act) zero_cell(ws.vc, j, S);
      ws.act.clear();
      zobs.push_back((int)i + 1);
      return R_PosInf;
    }

    const double ll_before = ll;
    std::vector<double> g_before;
    if (drop > 0.0) g_before.assign(g, g + np_par);

    double dcur = (i <= exact_until) ? 0.0 : drop;
    double ltol = 0.0;
    double last_dropped = 0.0;
    const double wmax = is_obs ? lam_p[ci] : 1.0;

    ws.sav_i.assign(ws.act.begin(), ws.act.end());
    ws.sav_v.clear();
    double a_max_act = 0.0;
    for (arma::uword j : ws.act) {
      const double* ptr = &ws.vc[j * (std::size_t)S];
      ws.sav_v.insert(ws.sav_v.end(), ptr, ptr + S);
      if (gdiag_p[j] > a_max_act) a_max_act = gdiag_p[j];
    }
    double alpha_step = (a_max_act > 0.0 && 1.5 * a_max_act < alpha_0_p)
                            ? (1.5 * a_max_act)
                            : alpha_0_p;
    const double trunc_fac = 4.0;
    double u = 0.0;

    for (;;) {
      double alpha_req = 0.0;
      const double dropped = propagate_g(ws, Q, pq, dL_p, kl, gdiag_p,
                                         alpha_step, alpha_0_p, dt[i], tol, dcur,
                                         target_cell, ctl, ltol, alpha_req);
      if (alpha_req > 0.0 && !*ctl.abort) {
        ws.act.assign(ws.sav_i.begin(), ws.sav_i.end());
        for (std::size_t q = 0; q < ws.sav_i.size(); ++q) {
          for (int c = 0; c < S; ++c) ws.vc[ws.sav_i[q] * (std::size_t)S + c] = ws.sav_v[q * S + c];
        }
        const double next_a = std::max(2.0 * alpha_step, 1.5 * alpha_req);
        alpha_step = (next_a < 0.85 * alpha_0_p) ? next_a : alpha_0_p;
        continue;
      }

      last_dropped = (dcur > 0.0) ? dropped : 0.0;
      u = 0.0;
      std::fill(du.begin(), du.end(), 0.0);
      ws.act.clear();

      if (is_obs) {
        u = ws.target_res[0] * lam_p[ci];
      } else {
        for (arma::uword j : ws.ract) {
          const double* r = &ws.res[j * (std::size_t)S];
          if (any_nz(r, S)) {
            double* x = &ws.vc[j * (std::size_t)S];
            for (int c = 0; c < S; ++c) x[c] = r[c];
            ws.act.push_back(j);
            u += r[0];
            for (int k = 0; k < np_par; ++k) du[k] += r[1 + k];
          }
        }
      }

      const bool redo_drop = (dcur > 0.0 && dropped > 0.0 && !(dropped * wmax <= kDropRelTol * u));
      const double cur_tol = (ltol < 0.0) ? std::exp(ltol) : tol;
      const bool redo_trunc = (dt[i] > 0.0 && alpha_step > 0.0 && ltol > kTruncMinLogTol &&
                               !(trunc_fac * cur_tol * wmax <= kTruncRelTol * u));
      if ((redo_drop || redo_trunc) && !*ctl.abort) {
        for (arma::uword j : ws.act) zero_cell(ws.vc, j, S);
        if (!is_obs) {
          for (arma::uword j : ws.ract) zero_cell(ws.res, j, S);
        }
        ws.act.assign(ws.sav_i.begin(), ws.sav_i.end());
        for (std::size_t q = 0; q < ws.sav_i.size(); ++q) {
          for (int c = 0; c < S; ++c) ws.vc[ws.sav_i[q] * (std::size_t)S + c] = ws.sav_v[q * S + c];
        }
        if (redo_drop) dcur = 0.0;
        if (redo_trunc) {
          const double target = (u > 0.0)
                                    ? std::log(kTruncRelTol * u / (10.0 * trunc_fac * wmax))
                                    : std::log(cur_tol) - 46.0;
          ltol = std::max(kTruncMinLogTol, std::min(target, std::log(cur_tol) - 2.3));
        }
        continue;
      }
      break;
    }

    if (drop > 0.0 && !hist.empty() && !*ctl.abort) {
      double carry = 0.0, f = 1.0;
      int jstar = -1;
      for (int h = (int)hist.size() - 1; h >= 0; --h) {
        if (hist[h].e > 0.0) {
          carry += hist[h].e * f;
          jstar = h;
        }
        f *= hist[h].amp;
      }
      if (jstar >= 0 && !(carry * wmax <= kCarryRelTol * u)) {
        for (arma::uword j : ws.act) zero_cell(ws.vc, j, S);
        if (!is_obs) {
          for (arma::uword j : ws.ract) zero_cell(ws.res, j, S);
        }
        const CkptG& c = hist[jstar];
        ws.act.assign(c.idx.begin(), c.idx.end());
        for (std::size_t q = 0; q < c.idx.size(); ++q) {
          for (int cc = 0; cc < S; ++cc) ws.vc[c.idx[q] * (std::size_t)S + cc] = c.val[q * S + cc];
        }
        ll = c.ll;
        for (int k = 0; k < np_par; ++k) g[k] = c.g[k];
        exact_until = i;
        i = c.step - 1;
        hist.erase(hist.begin() + jstar, hist.end());
        continue;
      }
    }

    if (!(u > 0.0)) {
      for (arma::uword j : ws.act) zero_cell(ws.vc, j, S);
      ws.act.clear();
      if (!is_obs) {
        for (arma::uword j : ws.ract) zero_cell(ws.res, j, S);
        ws.ract.clear();
      }
      zobs.push_back((int)i + 1);
      return R_PosInf;
    }

    if (is_obs) {
      // u = v_c * lam_c -> d log(u) = dv_c / v_c + dlam_c / lam_c
      const double vc_obs = ws.target_res[0];
      const double lam_c = lam_p[ci];
      ll += std::log(u);
      for (int k = 0; k < np_par; ++k) g[k] += ws.target_res[1 + k] / vc_obs;
      if (kl > 0) {
        const double* dl_c = dL_p + (std::size_t)ci * kl;
        for (int k = 0; k < kl; ++k) g[k] += dl_c[k] / lam_c;
      }
      hist.clear();
      break;
    }

    // Quadrature step
    for (arma::uword j : ws.ract) zero_cell(ws.res, j, S);
    if (drop > 0.0) {
      CkptG c;
      c.step = i;
      c.idx.swap(ws.sav_i);
      c.val.swap(ws.sav_v);
      c.ll = ll_before;
      c.g = g_before;
      c.e = last_dropped * wmax / u;
      c.amp = 2.0 * wmax / u;
      hist.push_back(std::move(c));
      if ((int)hist.size() > kLookback) hist.pop_front();
    }

    normalise_g(ws, np_par, u, du, ll, g);
    if (prune > 0.0) {
      double mx = 0.0;
      for (arma::uword j : ws.act) {
        if (ws.vc[j * (std::size_t)S] > mx) mx = ws.vc[j * (std::size_t)S];
      }
      const double thr = prune * mx;
      double kept = 0.0;
      std::vector<double> dk(np_par, 0.0);
      ws.nact.clear();
      for (arma::uword j : ws.act) {
        if (ws.vc[j * (std::size_t)S] >= thr) {
          ws.nact.push_back(j);
          kept += ws.vc[j * (std::size_t)S];
          for (int k = 0; k < np_par; ++k) dk[k] += ws.vc[j * (std::size_t)S + 1 + k];
        } else {
          zero_cell(ws.vc, j, S);
        }
      }
      std::swap(ws.act, ws.nact);
      double dummy = 0.0;
      std::vector<double> gz(np_par, 0.0);
      normalise_g(ws, np_par, kept, dk, dummy, gz.data());
    }
  }

  for (arma::uword j : ws.act) zero_cell(ws.vc, j, S);
  ws.act.clear();
  for (int k = 0; k < np_par; ++k) g[k] *= -2.0;
  return -2.0 * ll;
}

} // namespace

//' Fast MMPP -2 log-likelihood and exact analytic gradient (internal)
//' @keywords internal
// [[Rcpp::export]]
Rcpp::List mmpp_n2ll_grad_arma(
    const Rcpp::IntegerVector& id,
    const Rcpp::IntegerVector& period,
    const arma::vec& dt,
    const Rcpp::IntegerVector& cell,
    int ns, int np,
    const arma::vec& Xb_l,
    const arma::mat& X_l,
    const arma::vec& fix_l,
    const Rcpp::IntegerVector& period_l,
    const Rcpp::IntegerVector& cell_l,
    int np_l,
    const arma::umat& from_to,
    const arma::vec& Xb_q_r,
    const arma::vec& Xb_q_m,
    const arma::mat& X_q_r,
    const arma::mat& X_q_m,
    int np_q,
    double eq_prec = 1.0e-8,
    int link_l = 1, double a_l = 1.0, double l_l = 0.0, double u_l = 0.0,
    int link_r = 1, double a_r = 1.0, double l_r = 0.0, double u_r = 0.0,
    int link_m = 1, double a_m = 1.0,
    int struc = 1, bool norm = true, double clip = 0.0,
    int nthreads = 1, double prune = 0.0, double drop = 0.0)
{
  const arma::uword N = dt.n_elem;
  if ((arma::uword)id.size() != N || (arma::uword)period.size() != N || (arma::uword)cell.size() != N)
    Rcpp::stop("id, period, dt, and cell must have the same length");
  if (ns <= 0 || np <= 0) Rcpp::stop("ns and np must be positive");
  if (np_l != 1 && np_l != np) Rcpp::stop("np_l must be 1 or np");
  if (np_q != 1 && np_q != np) Rcpp::stop("np_q must be 1 or np");

  const int* id_ptr = id.begin();
  const int* period_ptr = period.begin();
  const int* cell_ptr = cell.begin();
  const double* dt_ptr = dt.memptr();

  for (arma::uword i = 1; i < N; ++i) {
    if (id_ptr[i] == id_ptr[i - 1]) {
      if (period_ptr[i] == NA_INTEGER || period_ptr[i] < 0 || period_ptr[i] >= np)
        Rcpp::stop("period index out of range [0, np)");
    }
  }

  const int kl = (int)X_l.n_cols;
  const int kr = (int)X_q_r.n_cols;
  const int km = (int)X_q_m.n_cols;
  const int np_par = kl + kr + km;
  const int S = 1 + np_par;

  QMultiGrad Q;
  build_QMultiGrad(Q, from_to, Xb_q_r, Xb_q_m, X_q_r, X_q_m, ns, np_q,
                   link_r, a_r, l_r, u_r, link_m, a_m, struc, norm, clip);

  std::vector<double> L_mat, dL;
  build_L_grad(L_mat, dL, period_l, cell_l, fix_l, Xb_l, X_l, ns, np_l,
               link_l, a_l, l_l, u_l);

  const int np_g = (np_q == 1 && np_l == 1) ? 1 : np;
  std::vector<double> gdiag((std::size_t)np_g * ns, 0.0);
  std::vector<double> alpha_0(np_g, 0.0);
  double max_alpha = 0.0;
  for (int p = 0; p < np_g; ++p) {
    const int pq = (np_q == 1) ? 0 : p;
    const int pl = (np_l == 1) ? 0 : p;
    const double* qd = Q.qdiag.data() + (std::size_t)pq * ns;
    const double* lm = L_mat.data() + (std::size_t)pl * ns;
    double* gd = gdiag.data() + (std::size_t)p * ns;
    double am = 0.0;
    for (int j = 0; j < ns; ++j) {
      const double g = qd[j] + lm[j];
      gd[j] = g;
      if (g > am) am = g;
    }
    alpha_0[p] = am;
    if (am > max_alpha) max_alpha = am;
  }

  std::vector<Block> blocks;
  arma::uword n_ids = 0;
  build_blocks(id, cell, ns, blocks, n_ids);
  const arma::uword B = blocks.size();

  std::vector<double> block_n2ll(B, 0.0);
  std::vector<double> block_grad((std::size_t)B * (std::size_t)std::max(np_par, 1), 0.0);
  std::vector<std::vector<int>> zo(B);

  int nt = 1;
#ifdef _OPENMP
  nt = std::max(1, nthreads);
  nt = std::min(nt, omp_get_thread_limit());
  nt = std::min(nt, (int)std::max<arma::uword>(1, B));
#else
  (void)nthreads;
#endif

  std::vector<WorkG> wss;
  wss.reserve(nt);
  for (int t = 0; t < nt; ++t) wss.emplace_back((arma::uword)ns, S);
  int failed = 0;
  volatile int abort = 0;
  long long next_blk = 0;
  const long long B_ll = (long long)B;

#ifdef _OPENMP
  #pragma omp parallel num_threads(nt)
#endif
  {
    int tid = 0;
#ifdef _OPENMP
    tid = omp_get_thread_num();
#endif
    Ctl ctl{&abort, tid == 0};
    for (;;) {
      long long bl;
#ifdef _OPENMP
      #pragma omp atomic capture
#endif
      bl = next_blk++;
      if (bl >= B_ll) break;
      if (abort) break;
      const arma::uword b = (arma::uword)bl;
      double* gb = block_grad.data() + (std::size_t)b * (std::size_t)std::max(np_par, 1);
      try {
        block_n2ll[b] = eval_block_g(blocks[b], period_ptr, dt_ptr, cell_ptr, Q, L_mat, dL, np_l, kl,
                                     gdiag, alpha_0, np_g, np_par, eq_prec, prune, drop,
                                     ctl, zo[b], wss[tid], gb);
        if (!std::isfinite(block_n2ll[b])) {
          for (int k = 0; k < np_par; ++k) gb[k] = 0.0;
        }
      } catch (...) {
#ifdef _OPENMP
        #pragma omp atomic write
#endif
        failed = 1;
        block_n2ll[b] = R_NaN;
      }
    }
  }

  if (abort) throw Rcpp::internal::InterruptedException();
  if (failed) Rcpp::stop("mmpp_n2ll_grad_arma: out of memory (or other C++ error) in a worker thread.");

  // Deterministic per-individual reduction
  arma::vec out(n_ids, arma::fill::zeros);
  arma::mat G(np_par, n_ids, arma::fill::zeros);
  double* Gp = G.memptr();
  std::vector<int> zall;
  for (arma::uword b = 0; b < B; ++b) {
    const arma::uword id_slot = blocks[b].id_idx;
    out[id_slot] += block_n2ll[b];
    const double* gb = block_grad.data() + (std::size_t)b * (std::size_t)std::max(np_par, 1);
    if (std::isfinite(out[id_slot])) {
      for (int k = 0; k < np_par; ++k) Gp[id_slot * (std::size_t)np_par + k] += gb[k];
    } else {
      for (int k = 0; k < np_par; ++k) Gp[id_slot * (std::size_t)np_par + k] = 0.0;
    }
    if (!zo[b].empty()) zall.insert(zall.end(), zo[b].begin(), zo[b].end());
  }

  return Rcpp::List::create(
      Rcpp::Named("n2ll") = out,
      Rcpp::Named("grad") = G,
      Rcpp::Named("zero_obs") = Rcpp::wrap(zall),
      Rcpp::Named("alpha_0") = max_alpha);
}
