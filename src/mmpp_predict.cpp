// [[Rcpp::depends(RcppArmadillo)]]
#include "mmpp_common.h"
#ifdef _OPENMP
#include <omp.h>
#endif

// ===========================================================================
// Sparse forward-backward smoothed state probabilities for MMPP path
// reconstruction (supports static and time-varying lambda and Q).
//
// Between any two sightings c0 (at t_a) and c1 (at t_b), every intermediate
// auxiliary/quadrature row k has smoothed distribution:
//   gamma_k proportional to alpha_k % beta_k
// where:
//   alpha_0 = e_{c0},  alpha_k = normalize(alpha_{k-1} exp((Q_k - L_k) dt_k))
//   beta_n  = e_{c1} (if end is a sighting) or 1 (if trailing prediction times)
//   beta_{k-1} = exp((Q_k - L_k) dt_k) beta_k / scale_k
//              = (beta_k^T exp((Q_k^T - L_k) dt_k))^T / scale_k
//
// All inter-sighting blocks are independent and smoothed in parallel with OpenMP.
// Filtered vectors are stored sparsely and smoothed probabilities >= trunc_tol are
// returned as sparse triplets (i, j, x).
// ===========================================================================

namespace {

using namespace mmpp;

struct WorkspaceP {
  std::vector<double> vc, vn, res;
  std::vector<unsigned int> mark_n, mark_r;
  std::vector<arma::uword> act, nact, ract;
  std::vector<arma::uword> sav_i;
  std::vector<double> sav_v;
  unsigned int stamp_n = 0, stamp_r = 0;
  explicit WorkspaceP(arma::uword ns)
      : vc(ns, 0.0), vn(ns, 0.0), res(ns, 0.0), mark_n(ns, 0), mark_r(ns, 0) {
    act.reserve(1024);
    nact.reserve(1024);
    ract.reserve(1024);
  }
};

struct Filt {
  std::vector<std::size_t> ptr;
  std::vector<std::uint32_t> idx;
  std::vector<double> val;
};

struct BlkOut {
  std::vector<int> i, j;
  std::vector<double> x;
  int zero_obs = 0;
};

// Propagate x (ws.vc on ws.act) -> x * exp((M - L) * t) where M = Q (fwd) or Q^T (bwd).
double propagate_p(
    WorkspaceP& ws,
    const arma::uword* rp, const arma::uword* ci, const double* v_p,
    const double* gdiag_p,
    double alpha_step, double alpha_0_p,
    double t, double tol, double drop,
    Ctl& ctl, double log_tol_ext, double& alpha_req)
{
  alpha_req = 0.0;
  double dropped = 0.0;
  ws.ract.clear();
  ++ws.stamp_r;

  if (t <= 0.0 || alpha_step <= 0.0) {
    for (arma::uword i : ws.act) {
      ws.res[i] = ws.vc[i];
      ws.mark_r[i] = ws.stamp_r;
      ws.ract.push_back(i);
      ws.vc[i] = 0.0;
    }
    ws.act.clear();
    return 0.0;
  }

  const double inv_a = 1.0 / alpha_step;
  const double alpha = alpha_step * t;
  int m_lower, m;
  if (log_tol_ext < 0.0) {
    m_lower = 0;
    m = poisson_m_upper(alpha, log_tol_ext);
  } else {
    poisson_window(alpha, tol, m_lower, m);
  }
  if (ctl.cap(alpha)) { m_lower = 0; m = 0; }  // over max_unif: abandon (result discarded)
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
      for (arma::uword i : ws.act) {
        if (ws.mark_r[i] != ws.stamp_r) {
          ws.mark_r[i] = ws.stamp_r;
          ws.res[i] = 0.0;
          ws.ract.push_back(i);
        }
        ws.res[i] += pn * ws.vc[i];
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
        for (arma::uword k = rp[i]; k < rp[i + 1]; ++k) {
          const arma::uword j = ci[k];
          if (mn[j] != stn) {
            mn[j] = stn;
            vn[j] = 0.0;
            ws.nact.push_back(j);
          }
          vn[j] += vi_a * v_p[k];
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
        for (arma::uword j : ws.ract) ws.res[j] = 0.0;
        ws.act.clear();
        ws.ract.clear();
        alpha_req = max_viol;
        return 0.0;
      }
      if ((n & 63) == 63 && ctl.stop()) break;
    }
  }
  for (arma::uword i : ws.act) ws.vc[i] = 0.0;
  ws.act.clear();
  return dropped;
}

void smooth_row(const Filt& F, arma::uword k, int grow, const WorkspaceP& ws,
                double trunc_tol, BlkOut& bo, std::vector<double>& tmp) {
  const std::size_t a0 = F.ptr[k], a1 = F.ptr[k + 1];
  tmp.resize(a1 - a0);
  double s = 0.0;
  for (std::size_t q = a0; q < a1; ++q) {
    const arma::uword j = F.idx[q];
    const double b = (ws.mark_r[j] == ws.stamp_r) ? ws.res[j] : 0.0;
    const double ab = F.val[q] * b;
    tmp[q - a0] = ab;
    s += ab;
  }
  if (!(s > 0.0)) return;
  double s2 = 0.0;
  for (std::size_t q = 0; q < tmp.size(); ++q) {
    tmp[q] /= s;
    if (tmp[q] < trunc_tol) tmp[q] = 0.0;
    s2 += tmp[q];
  }
  if (!(s2 > 0.0)) return;
  for (std::size_t q = 0; q < tmp.size(); ++q) {
    if (tmp[q] > 0.0) {
      bo.i.push_back(grow);
      bo.j.push_back((int)F.idx[a0 + q]);
      bo.x.push_back(tmp[q] / s2);
    }
  }
}

void smooth_block(
    const Block& blk,
    const int* period,
    const double* dt,
    const int* cell,
    const QMultiFlat& Q,
    const std::vector<double>& L_mat, int np_l,
    const std::vector<double>& gdiag, const std::vector<double>& alpha_0, int np_g,
    double tol, double drop, double trunc_tol,
    Ctl& ctl, WorkspaceP& ws, BlkOut& bo)
{
  const arma::uword ns = Q.ns;
  const arma::uword n_steps = blk.end - blk.start; // >= 1
  const int c_end = cell[blk.end];
  const bool end_is_obs = (c_end != NA_INTEGER && c_end >= 0);

  // If no intermediate NA rows (adjacent sightings), nothing to smooth in the interior
  if (n_steps == 1 && end_is_obs) return;

  Filt F;
  F.ptr.assign(n_steps + 2, 0);
  std::vector<double> scale(n_steps + 1, 1.0);
  std::vector<double> ltol_step(n_steps + 1, 0.0);
  std::vector<double> alpha_fwd(n_steps + 1, 0.0);

  // Step 0: exact point mass at cell[blk.start]
  const arma::uword c0 = (arma::uword)cell[blk.start];
  F.idx.push_back((std::uint32_t)c0);
  F.val.push_back(1.0);
  F.ptr[1] = 1;

  // Forward pass over k = 1 .. n_steps
  for (arma::uword k = 1; k <= n_steps; ++k) {
    if (*ctl.abort || ((k & 7) == 0 && ctl.stop())) return;
    const arma::uword i = blk.start + k;
    const int p = period[i];
    const int pq = (Q.np_q == 1) ? 0 : p;
    const int pl = (np_l == 1) ? 0 : p;
    const int pg = (np_g == 1) ? 0 : p;
    const double* gdiag_p = gdiag.data() + (std::size_t)pg * ns;
    const double alpha_0_p = alpha_0[pg];
    const double* lam_p = L_mat.data() + (std::size_t)pl * ns;
    const double* qv_p = Q.v.data() + (std::size_t)pq * Q.E;
    const int ci = cell[i];
    const bool is_obs = (ci != NA_INTEGER && ci >= 0);

    if (is_obs && !(lam_p[ci] > 0.0)) {
      bo.zero_obs = (int)i + 1;
      return;
    }

    const double wmax = is_obs ? lam_p[ci] : 1.0;
    double dcur = drop, ltol = 0.0, u = 0.0;
    double a_max_act = 0.0;
    for (std::size_t q = F.ptr[k - 1]; q < F.ptr[k]; ++q) {
      if (gdiag_p[F.idx[q]] > a_max_act) a_max_act = gdiag_p[F.idx[q]];
    }
    double alpha_step = (a_max_act > 0.0 && 1.5 * a_max_act < alpha_0_p)
                            ? (1.5 * a_max_act)
                            : alpha_0_p;
    const double trunc_fac = 4.0;

    for (;;) {
      ws.act.clear();
      for (std::size_t q = F.ptr[k - 1]; q < F.ptr[k]; ++q) {
        const arma::uword j = F.idx[q];
        ws.vc[j] = F.val[q];
        ws.act.push_back(j);
      }
      double alpha_req = 0.0;
      const double dropped = propagate_p(ws, Q.rp.data(), Q.ci.data(), qv_p, gdiag_p,
                                         alpha_step, alpha_0_p, dt[i], tol, dcur,
                                         ctl, ltol, alpha_req);
      if (alpha_req > 0.0 && !*ctl.abort) {
        const double next_a = std::max(2.0 * alpha_step, 1.5 * alpha_req);
        alpha_step = (next_a < 0.85 * alpha_0_p) ? next_a : alpha_0_p;
        continue;
      }

      u = 0.0;
      if (is_obs) {
        u = (ws.mark_r[ci] == ws.stamp_r) ? (ws.res[ci] * lam_p[ci]) : 0.0;
      } else {
        for (arma::uword j : ws.ract) u += ws.res[j];
      }

      const bool redo_drop = (dcur > 0.0 && dropped > 0.0 && !(dropped * wmax <= kDropRelTol * u));
      const double cur_tol = (ltol < 0.0) ? std::exp(ltol) : tol;
      const bool redo_trunc = (dt[i] > 0.0 && alpha_step > 0.0 && ltol > kTruncMinLogTol &&
                               !(trunc_fac * cur_tol * wmax <= kTruncRelTol * u));
      if ((redo_drop || redo_trunc) && !*ctl.abort) {
        for (arma::uword j : ws.ract) ws.res[j] = 0.0;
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

    if (*ctl.abort) {
      for (arma::uword j : ws.ract) ws.res[j] = 0.0;
      return;
    }
    if (!(u > 0.0)) {
      for (arma::uword j : ws.ract) ws.res[j] = 0.0;
      bo.zero_obs = (int)i + 1;
      return;
    }
    scale[k] = u;
    ltol_step[k] = ltol;
    alpha_fwd[k] = alpha_step;

    if (is_obs) {
      for (arma::uword j : ws.ract) ws.res[j] = 0.0;
      F.idx.push_back((std::uint32_t)ci);
      F.val.push_back(1.0);
    } else {
      for (arma::uword j : ws.ract) {
        const double val = ws.res[j];
        ws.res[j] = 0.0;
        if (val > 0.0) {
          F.idx.push_back((std::uint32_t)j);
          F.val.push_back(val / u);
        }
      }
    }
    F.ptr[k + 1] = F.idx.size();
  }

  // Backward pass over k = n_steps down to 2 (smoothing rows blk.start + 1 .. blk.end - 1,
  // plus blk.end itself if !end_is_obs)
  std::vector<double> tmp;
  ++ws.stamp_r;
  ws.ract.clear();
  if (end_is_obs) {
    // At sighting end: emission * 1 = lam[c_end] * e_{c_end} (scalar cancels in normalization)
    ws.res[c_end] = 1.0;
    ws.mark_r[c_end] = ws.stamp_r;
    ws.ract.push_back((arma::uword)c_end);
  } else {
    // Trailing NA row: beta = 1 over all cells; smoothed row at blk.end equals alpha_{n_steps}
    for (arma::uword j = 0; j < ns; ++j) {
      ws.res[j] = 1.0;
      ws.mark_r[j] = ws.stamp_r;
      ws.ract.push_back(j);
    }
    smooth_row(F, n_steps, (int)blk.end, ws, trunc_tol, bo, tmp);
  }

  for (arma::uword k = n_steps; k >= 2; --k) {
    if (*ctl.abort || ((k & 7) == 0 && ctl.stop())) {
      for (arma::uword j : ws.ract) ws.res[j] = 0.0;
      return;
    }
    const arma::uword i = blk.start + k;
    const int p = period[i];
    const int pq = (Q.np_q == 1) ? 0 : p;
    const int pg = (np_g == 1) ? 0 : p;
    const double* gdiag_p = gdiag.data() + (std::size_t)pg * ns;
    const double alpha_0_p = alpha_0[pg];
    const double* bv_p = Q.bv.data() + (std::size_t)pq * Q.E;

    // Move current beta (ws.res on ws.ract) into ws.vc / ws.act
    ws.act.clear();
    ws.sav_i.clear();
    ws.sav_v.clear();
    double a_max_b = 0.0;
    for (arma::uword j : ws.ract) {
      const double val = ws.res[j];
      ws.res[j] = 0.0;
      if (val > 0.0) {
        ws.vc[j] = val;
        ws.act.push_back(j);
        ws.sav_i.push_back(j);
        ws.sav_v.push_back(val);
        if (gdiag_p[j] > a_max_b) a_max_b = gdiag_p[j];
      }
    }

    double alpha_b = std::max(alpha_fwd[k], 1.5 * a_max_b);
    alpha_b = (alpha_b > 0.0 && alpha_b < 0.85 * alpha_0_p) ? alpha_b : alpha_0_p;

    for (;;) {
      double alpha_req = 0.0;
      propagate_p(ws, Q.brp.data(), Q.bci.data(), bv_p, gdiag_p,
                  alpha_b, alpha_0_p, dt[i], tol, 0.0,
                  ctl, ltol_step[k], alpha_req);
      if (alpha_req > 0.0 && !*ctl.abort) {
        ws.act.assign(ws.sav_i.begin(), ws.sav_i.end());
        for (std::size_t q = 0; q < ws.sav_i.size(); ++q) ws.vc[ws.sav_i[q]] = ws.sav_v[q];
        const double next_a = std::max(2.0 * alpha_b, 1.5 * alpha_req);
        alpha_b = (next_a < 0.85 * alpha_0_p) ? next_a : alpha_0_p;
        continue;
      }
      break;
    }

    if (*ctl.abort) {
      for (arma::uword j : ws.ract) ws.res[j] = 0.0;
      return;
    }
    const double sc = scale[k];
    for (arma::uword j : ws.ract) ws.res[j] /= sc;
    smooth_row(F, k - 1, (int)(i - 1), ws, trunc_tol, bo, tmp);
  }

  for (arma::uword j : ws.ract) ws.res[j] = 0.0;
  ws.ract.clear();
}

} // namespace

//' Sparse forward-backward MMPP state smoothing (internal)
//' @keywords internal
// [[Rcpp::export]]
Rcpp::List mmpp_predict_joint_arma(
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
    double trunc_tol = 1.0e-8,
    int link_l = 1, double a_l = 1.0, double l_l = 0.0, double u_l = 0.0,
    int link_r = 1, double a_r = 1.0, double l_r = 0.0, double u_r = 0.0,
    int link_m = 1, double a_m = 1.0,
    int struc = 1, bool norm = true, double clip = 0.0,
    int nthreads = 1, double drop = 0.0,
    double max_unif = 0.0)
{
  const arma::uword N = dt.n_elem;
  if ((arma::uword)id.size() != N || (arma::uword)period.size() != N || (arma::uword)cell.size() != N)
    Rcpp::stop("id, period, dt, and cell must have the same length");

  const int* period_ptr = period.begin();
  const int* cell_ptr = cell.begin();
  const double* dt_ptr = dt.memptr();

  QMultiFlat Q;
  build_QMultiFlat(Q, from_to, Xb_q_r, Xb_q_m, ns, np_q,
                   link_r, a_r, l_r, u_r, link_m, a_m,
                   struc, norm, clip, /*build_bwd=*/true);

  std::vector<double> L_mat;
  build_L_flat(L_mat, period_l, cell_l, fix_l, Xb_l, ns, np_l, link_l, a_l, l_l, u_l);

  const int np_g = (np_q == 1 && np_l == 1) ? 1 : np;
  std::vector<double> gdiag((std::size_t)np_g * ns, 0.0);
  std::vector<double> alpha_0(np_g, 0.0);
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
  }

  std::vector<Block> blocks;
  arma::uword n_ids = 0;
  build_blocks(id, cell, ns, blocks, n_ids);
  const arma::uword B = blocks.size();
  std::vector<BlkOut> bos(B);

  int nt = 1;
#ifdef _OPENMP
  nt = std::max(1, nthreads);
  nt = std::min(nt, omp_get_thread_limit());
  nt = std::min(nt, (int)std::max<arma::uword>(1, B));
#else
  (void)nthreads;
#endif

  std::vector<WorkspaceP> wss;
  wss.reserve(nt);
  for (int t = 0; t < nt; ++t) wss.emplace_back((arma::uword)ns);
  int failed = 0;
  volatile int abort = 0;
  volatile int over = 0;
  double over_at = 0.0;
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
    Ctl ctl{&abort, tid == 0, max_unif, &over, &over_at};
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
        smooth_block(blocks[b], period_ptr, dt_ptr, cell_ptr, Q, L_mat, np_l,
                     gdiag, alpha_0, np_g, eq_prec, drop, trunc_tol,
                     ctl, wss[tid], bos[b]);
      } catch (...) {
#ifdef _OPENMP
        #pragma omp atomic write
#endif
        failed = 1;
      }
    }
  }

  if (over)
    Rcpp::stop("mmpp_unif_cap: a time step needs about %.3g uniformization terms "
               "(exit rate x dt), more than max_unif = %.3g. The parameter values imply far "
               "faster movement than the data support; use smaller rate parameters or raise max_unif.",
               over_at, max_unif);
  if (abort) throw Rcpp::internal::InterruptedException();
  if (failed) Rcpp::stop("mmpp_predict_joint_arma: out of memory (or other C++ error) in a worker thread.");

  // Combine sighting rows (exact point mass 1.0 at observed cell) and smoothed interior rows
  std::size_t nnz = 0;
  for (arma::uword r = 0; r < N; ++r) {
    if (cell_ptr[r] != NA_INTEGER && cell_ptr[r] >= 0) ++nnz;
  }
  std::vector<int> zall;
  for (arma::uword b = 0; b < B; ++b) {
    if (bos[b].zero_obs > 0) zall.push_back(bos[b].zero_obs);
    else nnz += bos[b].x.size();
  }

  Rcpp::IntegerVector out_i(nnz), out_j(nnz);
  Rcpp::NumericVector out_x(nnz);
  std::size_t pos = 0;
  for (arma::uword r = 0; r < N; ++r) {
    if (cell_ptr[r] != NA_INTEGER && cell_ptr[r] >= 0) {
      out_i[pos] = (int)r;
      out_j[pos] = cell_ptr[r];
      out_x[pos] = 1.0;
      ++pos;
    }
  }
  for (arma::uword b = 0; b < B; ++b) {
    if (bos[b].zero_obs > 0) continue;
    const std::size_t m = bos[b].x.size();
    for (std::size_t q = 0; q < m; ++q) {
      out_i[pos] = bos[b].i[q];
      out_j[pos] = bos[b].j[q];
      out_x[pos] = bos[b].x[q];
      ++pos;
    }
  }

  return Rcpp::List::create(
      Rcpp::Named("i") = out_i,
      Rcpp::Named("j") = out_j,
      Rcpp::Named("x") = out_x,
      Rcpp::Named("zero_obs") = Rcpp::wrap(zall));
}
