// [[Rcpp::depends(RcppArmadillo)]]
#include "mmpp_common.h"
#include <deque>
#ifdef _OPENMP
#include <omp.h>
#endif

// ===========================================================================
// Fast MMPP -2 log-likelihood with:
//   1. Flat CSR storage of Q (shared spatial graph across periods if time-varying)
//      and flat L_mat (ns x np_l), never forming sparse (Q - L) * dt per step.
//   2. Exact active-set support tracking: every sighting resets phi to a single
//      cell e_c, so propagation only visits reachable cells.
//   3. Target-cell scalar accumulation on sighting steps (no full-vector res writes).
//   4. Step-adaptive local uniformization: starts with local exit rate
//      alpha_step = 1.5 * max_{j in act} (q_j + lambda_j) and bumps on violation.
//   5. Dense gather fast path via Q^T when drop == 0 and active set >= ns/2.
//   6. Optional mass dropping (drop > 0) with per-step relative-accuracy safeguard,
//      Poisson tail extension, and lookback checkpointing across NA quad steps.
//   7. OpenMP parallelism over independent inter-sighting blocks with deterministic
//      per-individual reduction (no schedule(dynamic) for macOS libomp compatibility).
// ===========================================================================

namespace {

using namespace mmpp;

struct Workspace {
  std::vector<double> vc, vn, res;
  std::vector<unsigned int> mark_n, mark_r;
  std::vector<arma::uword> act, nact, ract;
  std::vector<arma::uword> sav_i;
  std::vector<double> sav_v;
  unsigned int stamp_n = 0, stamp_r = 0;
  explicit Workspace(arma::uword ns)
      : vc(ns, 0.0), vn(ns, 0.0), res(ns, 0.0), mark_n(ns, 0), mark_r(ns, 0) {
    act.reserve(1024);
    nact.reserve(1024);
    ract.reserve(1024);
  }
};

struct Ckpt {
  arma::uword step;
  std::vector<arma::uword> idx;
  std::vector<double> val;
  double ll;
  double e, amp;
};

// Dense gather continuation from term n_start..m (used when drop == 0,
// alpha_step == alpha_0_p, and active set reaches >= ns/2).
void propagate_dense_from(
    Workspace& ws,
    const arma::uword* brp, const arma::uword* bci, const double* bv_p,
    const double* gdiag_p, double inv_a, double alpha, double la,
    int n_start, int m_lower, int m,
    int target_cell, double& target_res,
    Ctl& ctl)
{
  const arma::uword ns = ws.vc.size();
  double* vc = ws.vc.data();
  double* vn = ws.vn.data();
  double* res = ws.res.data();
  double pn = 0.0;

  for (int n = n_start; n <= m; ++n) {
    if (n >= m_lower) {
      if (n == n_start || n == m_lower || ((n - m_lower) & 127) == 0) {
        pn = std::exp(n * la - alpha - std::lgamma(n + 1.0));
      } else {
        pn *= alpha / (double)n;
      }
      if (target_cell >= 0) {
        target_res += pn * vc[target_cell];
      } else {
        for (arma::uword i = 0; i < ns; ++i) res[i] += pn * vc[i];
      }
    }
    if (n < m) {
      for (arma::uword j = 0; j < ns; ++j) {
        double acc = 0.0;
        for (arma::uword k = brp[j]; k < brp[j + 1]; ++k) acc += vc[bci[k]] * bv_p[k];
        vn[j] = vc[j] + (acc - vc[j] * gdiag_p[j]) * inv_a;
      }
      std::swap(ws.vc, ws.vn);
      vc = ws.vc.data();
      vn = ws.vn.data();
      if ((n & 63) == 63 && ctl.stop()) break;
    }
  }
  std::fill(ws.vc.begin(), ws.vc.end(), 0.0);
  std::fill(ws.vn.begin(), ws.vn.end(), 0.0);
  ws.act.clear();
  if (target_cell < 0) {
    ws.ract.clear();
    unsigned int* mr = ws.mark_r.data();
    const unsigned int str = ws.stamp_r;
    for (arma::uword i = 0; i < ns; ++i) {
      if (res[i] > 0.0) {
        mr[i] = str;
        ws.ract.push_back(i);
      }
    }
  }
}

// Propagate phi (ws.vc on ws.act) -> phi * exp((Q - L) * t).
// If target_cell >= 0 (sighting step), accumulates only res[target_cell] into target_res.
// If target_cell < 0 (quadrature step), accumulates full vector into ws.res on ws.ract.
// On exit ws.vc / ws.act are cleared. On local rate violation, clears ws and sets alpha_req > 0.
double propagate(
    Workspace& ws,
    const QMultiFlat& Q, int pq,
    const double* gdiag_p,
    double alpha_step, double alpha_0_p,
    double t, double tol, double drop,
    int target_cell, double& target_res,
    Ctl& ctl, double log_tol_ext,
    double& alpha_req)
{
  alpha_req = 0.0;
  target_res = 0.0;
  double dropped = 0.0;
  if (target_cell < 0) {
    ws.ract.clear();
    ++ws.stamp_r;
  }

  if (t <= 0.0 || alpha_step <= 0.0) {
    if (target_cell >= 0) {
      target_res = ws.vc[target_cell];
      for (arma::uword i : ws.act) ws.vc[i] = 0.0;
    } else {
      for (arma::uword i : ws.act) {
        ws.res[i] = ws.vc[i];
        ws.mark_r[i] = ws.stamp_r;
        ws.ract.push_back(i);
        ws.vc[i] = 0.0;
      }
    }
    ws.act.clear();
    return 0.0;
  }

  const arma::uword ns = Q.ns;
  const arma::uword* Qrp = Q.rp.data();
  const arma::uword* Qci = Q.ci.data();
  const double* Qv = Q.v.data() + (std::size_t)pq * Q.E;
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
  const bool can_dense = (drop == 0.0 && !Q.brp.empty() && alpha_step >= alpha_0_p);
  const bool check_viol = (alpha_step < alpha_0_p);
  double pn = 0.0;

  for (int n = 0; n <= m; ++n) {
    if (can_dense && ws.act.size() * 2 >= ns) {
      const double* bv_p = Q.bv.data() + (std::size_t)pq * Q.E;
      propagate_dense_from(ws, Q.brp.data(), Q.bci.data(), bv_p, gdiag_p,
                           inv_a, alpha, la, n, m_lower, m, target_cell, target_res, ctl);
      return 0.0;
    }

    if (n >= m_lower) {
      if (n == m_lower || ((n - m_lower) & 127) == 0) {
        pn = std::exp(n * la - alpha - std::lgamma(n + 1.0));
      } else {
        pn *= alpha / (double)n;
      }
      if (target_cell >= 0) {
        target_res += pn * ws.vc[target_cell];
      } else {
        for (arma::uword i : ws.act) {
          if (ws.mark_r[i] != ws.stamp_r) {
            ws.mark_r[i] = ws.stamp_r;
            ws.res[i] = 0.0;
            ws.ract.push_back(i);
          }
          ws.res[i] += pn * ws.vc[i];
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
        const double vi = vc[i];
        const double vi_a = vi * inv_a;
        const double diag_val = vi - vi_a * gdiag_p[i];
        if (diag_val != 0.0) {
          if (mn[i] != stn) {
            mn[i] = stn;
            vn[i] = 0.0;
            ws.nact.push_back(i);
          }
          vn[i] += diag_val;
        }
        for (arma::uword k = Qrp[i]; k < Qrp[i + 1]; ++k) {
          const arma::uword j = Qci[k];
          if (mn[j] != stn) {
            mn[j] = stn;
            vn[j] = 0.0;
            ws.nact.push_back(j);
          }
          vn[j] += vi_a * Qv[k];
        }
      }

      for (arma::uword i : ws.act) ws.vc[i] = 0.0;
      std::swap(ws.vc, ws.vn);
      std::swap(ws.act, ws.nact);

      double max_viol = 0.0;
      if (drop > 0.0 && !ws.act.empty()) {
        const double thr = drop / ((double)std::max(m, 1) * (double)ws.act.size());
        std::size_t w = 0;
        for (std::size_t q = 0; q < ws.act.size(); ++q) {
          const arma::uword j = ws.act[q];
          if (ws.vc[j] < thr) {
            dropped += ws.vc[j];
            ws.vc[j] = 0.0;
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
        for (arma::uword i : ws.act) ws.vc[i] = 0.0;
        if (target_cell < 0) {
          for (arma::uword j : ws.ract) ws.res[j] = 0.0;
          ws.ract.clear();
        }
        ws.act.clear();
        alpha_req = max_viol;
        target_res = 0.0;
        return 0.0;
      }

      if ((n & 63) == 63 && ctl.stop()) break;
    }
  }

  for (arma::uword i : ws.act) ws.vc[i] = 0.0;
  ws.act.clear();
  return dropped;
}

// Evaluate one independent inter-sighting block [b.start, b.end] (inclusive).
// Starts from exact point mass e_{cell[b.start]} and returns -2 * ll for the block.
double eval_block(
    const Block& blk,
    const int* period,
    const double* dt,
    const int* cell,
    const QMultiFlat& Q,
    const std::vector<double>& L_mat, int np_l,
    const std::vector<double>& gdiag, const std::vector<double>& alpha_0, int np_g,
    double tol, double prune, double drop,
    Ctl& ctl, std::vector<int>& zobs, Workspace& ws)
{
  const arma::uword ns = Q.ns;
  double ll = 0.0;

  // Start at exact point mass e_{cell[blk.start]}
  ws.act.clear();
  const arma::uword c0 = (arma::uword)cell[blk.start];
  ws.vc[c0] = 1.0;
  ws.act.push_back(c0);

  std::deque<Ckpt> hist;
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

    const int ci = cell[i];
    const bool is_obs = (ci != NA_INTEGER && ci >= 0);
    const int target_cell = is_obs ? ci : -1;

    // Impossible sighting if detection rate at observed cell is <= 0
    if (is_obs && !(lam_p[ci] > 0.0)) {
      for (arma::uword j : ws.act) ws.vc[j] = 0.0;
      ws.act.clear();
      zobs.push_back((int)i + 1);
      return R_PosInf;
    }

    const double ll_before = ll;
    double dcur = (i <= exact_until) ? 0.0 : drop;
    double ltol = 0.0;
    double last_dropped = 0.0;
    const double wmax = is_obs ? lam_p[ci] : 1.0;

    ws.sav_i.assign(ws.act.begin(), ws.act.end());
    ws.sav_v.clear();
    double a_max_act = 0.0;
    for (arma::uword j : ws.act) {
      ws.sav_v.push_back(ws.vc[j]);
      if (gdiag_p[j] > a_max_act) a_max_act = gdiag_p[j];
    }
    double alpha_step = (a_max_act > 0.0 && 1.5 * a_max_act < alpha_0_p)
                            ? (1.5 * a_max_act)
                            : alpha_0_p;
    const double trunc_fac = 4.0;
    double u = 0.0;
    double target_res = 0.0;

    for (;;) {
      double alpha_req = 0.0;
      const double dropped = propagate(ws, Q, pq, gdiag_p, alpha_step, alpha_0_p,
                                       dt[i], tol, dcur, target_cell, target_res,
                                       ctl, ltol, alpha_req);
      if (alpha_req > 0.0 && !*ctl.abort) {
        ws.act.assign(ws.sav_i.begin(), ws.sav_i.end());
        for (std::size_t q = 0; q < ws.sav_i.size(); ++q) ws.vc[ws.sav_i[q]] = ws.sav_v[q];
        const double next_a = std::max(2.0 * alpha_step, 1.5 * alpha_req);
        alpha_step = (next_a < 0.85 * alpha_0_p) ? next_a : alpha_0_p;
        continue;
      }

      last_dropped = (dcur > 0.0) ? dropped : 0.0;
      u = 0.0;
      ws.act.clear();
      if (is_obs) {
        u = target_res * lam_p[ci];
      } else {
        for (arma::uword j : ws.ract) {
          const double val = ws.res[j];
          if (val > 0.0) {
            ws.vc[j] = val;
            ws.act.push_back(j);
            u += val;
          }
        }
      }

      const bool redo_drop = (dcur > 0.0 && dropped > 0.0 && !(dropped * wmax <= kDropRelTol * u));
      const double cur_tol = (ltol < 0.0) ? std::exp(ltol) : tol;
      const bool redo_trunc = (dt[i] > 0.0 && alpha_step > 0.0 && ltol > kTruncMinLogTol &&
                               !(trunc_fac * cur_tol * wmax <= kTruncRelTol * u));
      if ((redo_drop || redo_trunc) && !*ctl.abort) {
        for (arma::uword j : ws.act) ws.vc[j] = 0.0;
        if (!is_obs) {
          for (arma::uword j : ws.ract) ws.res[j] = 0.0;
        }
        ws.act.assign(ws.sav_i.begin(), ws.sav_i.end());
        for (std::size_t q = 0; q < ws.sav_i.size(); ++q) ws.vc[ws.sav_i[q]] = ws.sav_v[q];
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

    // Carried-error lookback across preceding NA quadrature steps in this block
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
        for (arma::uword j : ws.act) ws.vc[j] = 0.0;
        if (!is_obs) {
          for (arma::uword j : ws.ract) ws.res[j] = 0.0;
        }
        const Ckpt& c = hist[jstar];
        ws.act.assign(c.idx.begin(), c.idx.end());
        for (std::size_t q = 0; q < c.idx.size(); ++q) ws.vc[c.idx[q]] = c.val[q];
        ll = c.ll;
        exact_until = i;
        i = c.step - 1;
        hist.erase(hist.begin() + jstar, hist.end());
        continue;
      }
    }

    if (!(u > 0.0)) {
      for (arma::uword j : ws.act) ws.vc[j] = 0.0;
      ws.act.clear();
      if (!is_obs) {
        for (arma::uword j : ws.ract) ws.res[j] = 0.0;
        ws.ract.clear();
      }
      zobs.push_back((int)i + 1);
      return R_PosInf;
    }

    ll += std::log(u);

    if (is_obs) {
      // Sighting ends the block (phi would reset to e_ci with zero carried error)
      hist.clear();
      break;
    }

    // Quadrature step: clear res, normalize phi, optionally prune, save checkpoint
    for (arma::uword j : ws.ract) ws.res[j] = 0.0;
    if (drop > 0.0) {
      Ckpt c;
      c.step = i;
      c.idx.swap(ws.sav_i);
      c.val.swap(ws.sav_v);
      c.ll = ll_before;
      c.e = last_dropped * wmax / u;
      c.amp = 2.0 * wmax / u;
      hist.push_back(std::move(c));
      if ((int)hist.size() > kLookback) hist.pop_front();
    }

    double mx = 0.0;
    for (arma::uword j : ws.act) {
      ws.vc[j] /= u;
      if (ws.vc[j] > mx) mx = ws.vc[j];
    }
    if (prune > 0.0) {
      const double thr = prune * mx;
      double kept = 0.0;
      ws.nact.clear();
      for (arma::uword j : ws.act) {
        if (ws.vc[j] >= thr) {
          ws.nact.push_back(j);
          kept += ws.vc[j];
        } else {
          ws.vc[j] = 0.0;
        }
      }
      std::swap(ws.act, ws.nact);
      for (arma::uword j : ws.act) ws.vc[j] /= kept;
    }
  }

  for (arma::uword j : ws.act) ws.vc[j] = 0.0;
  ws.act.clear();
  return -2.0 * ll;
}

} // namespace

//' Fast MMPP -2 log-likelihood (internal)
//' @keywords internal
// [[Rcpp::export]]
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

  // Validate period indices on active transition rows
  for (arma::uword i = 1; i < N; ++i) {
    if (id_ptr[i] == id_ptr[i - 1]) {
      if (period_ptr[i] == NA_INTEGER || period_ptr[i] < 0 || period_ptr[i] >= np)
        Rcpp::stop("period index out of range [0, np)");
    }
  }

  // Build Q (plus backward Q^T when drop == 0 for the dense gather fast path)
  QMultiFlat Q;
  build_QMultiFlat(Q, from_to, Xb_q_r, Xb_q_m, ns, np_q,
                   link_r, a_r, l_r, u_r, link_m, a_m,
                   struc, norm, clip, /*build_bwd=*/(drop == 0.0));

  // Build flat L_mat (ns x np_l)
  std::vector<double> L_mat;
  build_L_flat(L_mat, period_l, cell_l, fix_l, Xb_l, ns, np_l, link_l, a_l, l_l, u_l);

  // Precompute diagonal exit rates gdiag[pg * ns + j] = qdiag[pq * ns + j] + L[pl * ns + j]
  // and per-period global maximum exit rate alpha_0[pg]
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

  // Partition into independent inter-sighting blocks
  std::vector<Block> blocks;
  arma::uword n_ids = 0;
  build_blocks(id, cell, ns, blocks, n_ids);
  const arma::uword B = blocks.size();

  std::vector<double> block_n2ll(B, 0.0);
  std::vector<std::vector<int>> zo(B);

  int nt = 1;
#ifdef _OPENMP
  nt = std::max(1, nthreads);
  nt = std::min(nt, omp_get_thread_limit());
  nt = std::min(nt, (int)std::max<arma::uword>(1, B));
#else
  (void)nthreads;
#endif

  std::vector<Workspace> wss;
  wss.reserve(nt);
  for (int t = 0; t < nt; ++t) wss.emplace_back((arma::uword)ns);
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
      try {
        block_n2ll[b] = eval_block(blocks[b], period_ptr, dt_ptr, cell_ptr, Q, L_mat, np_l,
                                   gdiag, alpha_0, np_g, eq_prec, prune, drop,
                                   ctl, zo[b], wss[tid]);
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
  if (failed) Rcpp::stop("mmpp_n2ll_arma: out of memory (or other C++ error) in a worker thread.");

  // Deterministic fixed-order reduction per individual
  arma::vec out(n_ids, arma::fill::zeros);
  std::vector<int> zall;
  for (arma::uword b = 0; b < B; ++b) {
    out[blocks[b].id_idx] += block_n2ll[b];
    if (!zo[b].empty()) zall.insert(zall.end(), zo[b].begin(), zo[b].end());
  }

  return Rcpp::List::create(
      Rcpp::Named("n2ll") = out,
      Rcpp::Named("zero_obs") = Rcpp::wrap(zall),
      Rcpp::Named("alpha_0") = max_alpha);
}
