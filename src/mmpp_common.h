#ifndef MOVEMMPP_MMPP_COMMON_H
#define MOVEMMPP_MMPP_COMMON_H

// Shared utilities for MMPP likelihood (mmpp_n2ll.cpp), exact analytic gradient
// (mmpp_grad.cpp), and sparse forward-backward prediction (mmpp_predict.cpp).

#include <RcppArmadillo.h>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

// Safe user-interrupt check inside OpenMP regions: only thread 0 polls R inside
// R_ToplevelExec so R never longjmps out of C++ / OpenMP code.
namespace mmpp {

inline void chk_int_fn(void*) { R_CheckUserInterrupt(); }
inline bool user_interrupt() { return R_ToplevelExec(chk_int_fn, NULL) == FALSE; }

struct Ctl {
  volatile int* abort;
  bool main;
  // Cap on the uniformization series length (alpha * dt = expected number of jumps in a step).
  // The cost of a step is linear in it, so absurd parameter values (e.g. poor starting values)
  // could otherwise make one evaluation run for hours. max_at <= 0 disables the cap.
  double max_at = 0.0;
  volatile int* over = nullptr;
  double* over_at = nullptr;
  inline bool stop() {
    if (main && !*abort && user_interrupt()) *abort = 1;
    return *abort != 0;
  }
  // Returns true (and aborts all threads) if alpha exceeds the cap.
  inline bool cap(double alpha) {
    if (max_at > 0.0 && over != nullptr && alpha > max_at) {
      if (!*over) *over_at = alpha;
      *over = 1;
      *abort = 1;
      return true;
    }
    return false;
  }
};

// Relative-accuracy thresholds shared by likelihood, gradient, and prediction so all
// three describe the exact same numerical approximation.
const double kTruncRelTol = 1e-6;
const double kTruncMinLogTol = -690.0; // ~ log(1e-300)
const double kDropRelTol = 1e-6;
const int kLookback = 4;
const double kCarryRelTol = 1e-4;

// Poisson truncation window [m_lower, m] for rate alpha at tolerance tol.
// Starts at mode = floor(alpha) and expands outward with exact geometric tail
// bounds on both sides (per-tail tolerance tw = max(0.25 * tol, 1e-15)):
//   right tail sum_{n>m} p_n <= p_{m+1} / (1 - alpha / (m + 2))
//   left tail  sum_{n<L} p_n <= p_{L-1} / (1 - (L - 1) / alpha)
// Needs only 1 lgamma + 1 exp call regardless of alpha.
inline void poisson_window(double alpha, double tol, int& m_lower, int& m) {
  if (!(alpha > 0.0)) {
    m_lower = 0;
    m = 0;
    return;
  }
  const double tw = std::max(0.25 * tol, 1e-15);
  const int mode = (int)std::floor(alpha);
  const double la = std::log(alpha);
  const double p_mode = std::exp(mode * la - alpha - std::lgamma(mode + 1.0));

  // Right tail: m >= mode
  m = mode;
  double p_cur = p_mode;
  while (m < 10000000) {
    const double p_next = p_cur * (alpha / (double)(m + 1));
    const double r = alpha / (double)(m + 2);
    if (p_next <= tw * (1.0 - r)) break;
    p_cur = p_next;
    ++m;
  }

  // Left tail: m_lower <= mode
  m_lower = 0;
  if (mode > 0) {
    p_cur = p_mode;
    for (int L = mode; L > 0; --L) {
      const double p_prev = p_cur * ((double)L / alpha);
      const double r = (double)(L - 1) / alpha;
      if (r < 1.0 && p_prev <= tw * (1.0 - r)) {
        m_lower = L;
        break;
      }
      p_cur = p_prev;
    }
  }
}

// Upper truncation point for an arbitrary log tail tolerance (e.g. log(1e-250)).
inline int poisson_m_upper(double alpha, double log_tol) {
  if (!(alpha > 0.0)) return 0;
  const double la = std::log(alpha);
  int m = (int)std::floor(alpha);
  for (;; ++m) {
    const double lp = (m + 1) * la - alpha - std::lgamma(m + 2.0);
    const double lb = lp - std::log1p(-alpha / (double)(m + 2));
    if (lb < log_tol || m > 10000000) return m;
  }
}

// Numerically stable link value and derivative:
//   link = 1: soft_plus(x, a) = max(0, x) + log1p(exp(-|a*x|)) / a
//   link = 2: log -> trunc_exp(x)
//   link = 3: logit -> L + (U - L) * logistic(x)
//   link = 4: logistic -> 1 / (1 + exp(-x))
inline void link_val(int link, double x, double a, double L, double U, double& f) {
  if (link == 1) {
    f = std::max(0.0, x) + std::log1p(std::exp(-std::abs(a * x))) / a;
  } else if (link == 2) {
    f = arma::trunc_exp(x);
  } else if (link == 3) {
    const double s = (x >= 0.0) ? 1.0 / (1.0 + std::exp(-x))
                                : std::exp(x) / (1.0 + std::exp(x));
    f = L + (U - L) * s;
  } else {
    f = (x >= 0.0) ? 1.0 / (1.0 + std::exp(-x))
                   : std::exp(x) / (1.0 + std::exp(x));
  }
}

inline void link_val_deriv(int link, double x, double a, double L, double U,
                           double& f, double& df) {
  if (link == 1) {
    const double ax = a * x;
    f = std::max(0.0, x) + std::log1p(std::exp(-std::abs(ax))) / a;
    df = (ax >= 0.0) ? 1.0 / (1.0 + std::exp(-ax))
                     : std::exp(ax) / (1.0 + std::exp(ax));
  } else if (link == 2) {
    f = arma::trunc_exp(x);
    df = f;
  } else if (link == 3) {
    const double s = (x >= 0.0) ? 1.0 / (1.0 + std::exp(-x))
                                : std::exp(x) / (1.0 + std::exp(x));
    f = L + (U - L) * s;
    df = (U - L) * s * (1.0 - s);
  } else {
    const double s = (x >= 0.0) ? 1.0 / (1.0 + std::exp(-x))
                                : std::exp(x) / (1.0 + std::exp(x));
    f = s;
    df = s * (1.0 - s);
  }
}

// Flat CSR storage of off-diagonal Q across np_q periods (shared spatial graph),
// plus diagonal exit rates qdiag[pq * ns + i] = -Q_{ii}^{(pq)} >= 0.
// Optionally also builds backward CSR (Q^T) for the dense gather fast path.
struct QMultiFlat {
  arma::uword ns = 0;
  arma::uword E = 0;
  int np_q = 1;
  std::vector<arma::uword> rp, ci;        // forward CSR (ns+1, E)
  std::vector<double> v;                  // np_q * E (period-major)
  std::vector<double> qdiag;              // np_q * ns (period-major, >= 0)
  // Optional backward CSR (Q^T) for dense gather / backward prediction
  std::vector<arma::uword> brp, bci;      // backward CSR (ns+1, E)
  std::vector<double> bv;                 // np_q * E (period-major)
};

// Build QMultiFlat directly from edge list and linear predictors without forming
// any intermediate arma::sp_mat.
//   struc = 1: "mult" (norm = true -> Hewitt normalized, norm = false -> unnormalized)
//   struc = 2: "add"  (Q_ij = r_i + m_ij)
//   struc = 3: "logistic" (same as mult with link_m = 4 and norm = false)
//   Xb_q_r length: ns (static) or ns * np_q (period-major)
//   Xb_q_m length: E  (static) or E  * np_q (period-major)
inline void build_QMultiFlat(
    QMultiFlat& Q,
    const arma::umat& from_to,
    const arma::vec& Xb_q_r,
    const arma::vec& Xb_q_m,
    int ns, int np_q,
    int link_r, double a_r, double l_r, double u_r,
    int link_m, double a_m,
    int struc, bool norm, double clip,
    bool build_bwd = false)
{
  const arma::uword E = from_to.n_cols;
  if (from_to.n_rows != 2) Rcpp::stop("from_to must have 2 rows");
  if (np_q < 1) Rcpp::stop("np_q must be >= 1");

  const bool r_tv = ((int)Xb_q_r.n_elem == ns * np_q && np_q > 1);
  const bool m_tv = ((int)Xb_q_m.n_elem == (int)E * np_q && np_q > 1);
  if (!r_tv && (int)Xb_q_r.n_elem != ns)
    Rcpp::stop("length(Xb_q_r) must equal ns or ns * np_q");
  if (!m_tv && Xb_q_m.n_elem != E)
    Rcpp::stop("length(Xb_q_m) must equal ncol(from_to) or ncol(from_to) * np_q");

  const int eff_link_m = (struc == 3) ? 4 : link_m;
  const bool eff_norm = (struc == 1) ? norm : false;
  const bool do_clip = (clip > 0.0) && !(struc != 2 && link_r == 3);

  Q.ns = (arma::uword)ns;
  Q.E = E;
  Q.np_q = np_q;

  // Build shared forward (and optional backward) CSR sparsity structure
  std::vector<arma::uword> cnt(ns, 0), bcnt(build_bwd ? ns : 0, 0);
  for (arma::uword e = 0; e < E; ++e) {
    const arma::uword i = from_to(0, e);
    const arma::uword j = from_to(1, e);
    if (i >= (arma::uword)ns || j >= (arma::uword)ns)
      Rcpp::stop("from_to index out of range");
    if (i == j) Rcpp::stop("from_to contains self transitions");
    cnt[i]++;
    if (build_bwd) bcnt[j]++;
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

  std::vector<arma::uword> bedge_slot;
  if (build_bwd) {
    Q.brp.assign(ns + 1, 0);
    for (int i = 0; i < ns; ++i) Q.brp[i + 1] = Q.brp[i] + bcnt[i];
    Q.bci.assign(E, 0);
    std::vector<arma::uword> bpos(Q.brp.begin(), Q.brp.begin() + ns);
    bedge_slot.assign(E, 0);
    for (arma::uword e = 0; e < E; ++e) {
      const arma::uword i = from_to(0, e);
      const arma::uword j = from_to(1, e);
      const arma::uword s = bpos[j]++;
      Q.bci[s] = i;
      bedge_slot[e] = s;
    }
  }

  Q.v.assign((std::size_t)np_q * E, 0.0);
  Q.qdiag.assign((std::size_t)np_q * ns, 0.0);
  if (build_bwd) Q.bv.assign((std::size_t)np_q * E, 0.0);

  std::vector<double> r_vec(ns), m_vec(E), Sm(eff_norm ? ns : 0, 0.0);

  for (int p = 0; p < np_q; ++p) {
    const std::size_t r_off = r_tv ? (std::size_t)p * ns : 0;
    const std::size_t m_off = m_tv ? (std::size_t)p * E : 0;
    if (p == 0 || r_tv) {
      for (int i = 0; i < ns; ++i) {
        link_val(link_r, Xb_q_r[r_off + i], a_r, l_r, u_r, r_vec[i]);
      }
    }
    if (p == 0 || m_tv) {
      for (arma::uword e = 0; e < E; ++e) {
        link_val(eff_link_m, Xb_q_m[m_off + e], a_m, 0.0, 0.0, m_vec[e]);
      }
      if (eff_norm) {
        std::fill(Sm.begin(), Sm.end(), 0.0);
        for (arma::uword e = 0; e < E; ++e) Sm[from_to(0, e)] += std::abs(m_vec[e]);
      }
    }

    double* vp = Q.v.data() + (std::size_t)p * E;
    double* dp = Q.qdiag.data() + (std::size_t)p * ns;
    std::fill(dp, dp + ns, 0.0);

    for (arma::uword e = 0; e < E; ++e) {
      const arma::uword i = from_to(0, e);
      double qval = 0.0;
      if (struc == 2) {
        qval = r_vec[i] + m_vec[e];
      } else {
        const double mt = eff_norm ? (Sm[i] > 0.0 ? m_vec[e] / Sm[i] : 0.0) : m_vec[e];
        qval = r_vec[i] * mt;
      }
      vp[edge_slot[e]] = qval;
      dp[i] += qval;
    }

    if (eff_norm) {
      // Matches load_Q_mult(norm = TRUE): diag(Qm) = -1 so Q_ii = -r_i even for isolated cells
      for (int i = 0; i < ns; ++i) dp[i] = r_vec[i];
    }

    if (do_clip) {
      for (int i = 0; i < ns; ++i) {
        if (dp[i] > clip) {
          const double fac = clip / dp[i];
          for (arma::uword s = Q.rp[i]; s < Q.rp[i + 1]; ++s) vp[s] *= fac;
          dp[i] = clip;
        }
      }
    }

    if (build_bwd) {
      double* bvp = Q.bv.data() + (std::size_t)p * E;
      for (arma::uword e = 0; e < E; ++e) {
        bvp[bedge_slot[e]] = vp[edge_slot[e]];
      }
    }
  }
}

// Flat storage of detection rates L_mat (ns x np_l, column-major: L[pl * ns + i]).
inline void build_L_flat(
    std::vector<double>& L_mat,
    const Rcpp::IntegerVector& period_l,
    const Rcpp::IntegerVector& cell_l,
    const arma::vec& fix_l,
    const arma::vec& Xb_l,
    int ns, int np_l,
    int link_l, double a_l, double l_l, double u_l)
{
  const std::size_t n = (std::size_t)period_l.size();
  if ((std::size_t)cell_l.size() != n || fix_l.n_elem != n || Xb_l.n_elem != n)
    Rcpp::stop("period_l, cell_l, fix_l, and Xb_l must have the same length");
  L_mat.assign((std::size_t)ns * np_l, 0.0);
  const int* pl_ptr = period_l.begin();
  const int* cl_ptr = cell_l.begin();
  for (std::size_t k = 0; k < n; ++k) {
    const int p = pl_ptr[k];
    const int c = cl_ptr[k];
    if (p == NA_INTEGER || c == NA_INTEGER || p < 0 || p >= np_l || c < 0 || c >= ns) continue;
    double val = 0.0;
    if (R_finite(fix_l[k])) {
      val = fix_l[k];
    } else {
      link_val(link_l, Xb_l[k], a_l, l_l, u_l, val);
    }
    L_mat[(std::size_t)p * ns + c] = val;
  }
}

// Independent inter-sighting blocks for OpenMP parallelism.
// Each sighting (finite cell >= 0) resets the filtered distribution to the exact
// point mass e_cell with zero derivatives, so blocks [start, end] (inclusive) are
// completely independent both across and within individuals.
struct Block {
  arma::uword start;   // 0-based index of starting sighting (cell[start] >= 0)
  arma::uword end;     // 0-based index of ending row (sighting or end of individual)
  arma::uword id_idx;  // 0-based individual index in 0..n_ids-1
};

inline void build_blocks(
    const Rcpp::IntegerVector& id,
    const Rcpp::IntegerVector& cell, // < 0 or NA_INTEGER means NA / quadrature point
    int ns,
    std::vector<Block>& blocks,
    arma::uword& n_ids)
{
  const arma::uword N = (arma::uword)id.size();
  if ((arma::uword)cell.size() != N) Rcpp::stop("length(id) must equal length(cell)");
  const int* id_ptr = id.begin();
  const int* cell_ptr = cell.begin();
  blocks.clear();
  n_ids = 0;
  if (N == 0) return;

  arma::uword i = 0;
  while (i < N) {
    const int cur_id = id_ptr[i];
    const arma::uword seg_i0 = i;
    while (i < N && id_ptr[i] == cur_id) ++i;
    const arma::uword seg_i1 = i; // exclusive
    const arma::uword id_slot = n_ids++;

    if (seg_i1 - seg_i0 <= 1) continue; // 1-row individual contributes 0 to ll

    const int c0 = cell_ptr[seg_i0];
    if (c0 == NA_INTEGER || c0 < 0 || c0 >= ns)
      Rcpp::stop("First observation of each individual must have a valid cell index");

    arma::uword b_start = seg_i0;
    for (arma::uword j = seg_i0 + 1; j < seg_i1; ++j) {
      const int cj = cell_ptr[j];
      const bool is_obs = (cj != NA_INTEGER && cj >= 0);
      if (is_obs && cj >= ns) Rcpp::stop("cell index out of range [0, ns)");
      if (is_obs || j + 1 == seg_i1) {
        blocks.push_back(Block{b_start, j, id_slot});
        b_start = j;
      }
    }
  }
}

} // namespace mmpp

#endif // MOVEMMPP_MMPP_COMMON_H
