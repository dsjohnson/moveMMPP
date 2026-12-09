/* NIMBLE shim for moveMMPP's plain-C likelihood.
 *
 * nimbleExternalCall() links an object file (.o) into the code it generates; it
 * cannot link against an installed package's shared library. This file is that
 * object file: it looks up c_mmpp_loglik, which moveMMPP registers with
 * R_RegisterCCallable() when it is loaded, and forwards the call.
 *
 * Build:  R CMD COMPILE moveMMPP_nimble_shim.c   (with moveMMPP_nimble.h in the same dir)
 * moveMMPP must be loaded (library(moveMMPP)) before the compiled NIMBLE code runs.
 */
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>
#include "moveMMPP_nimble.h"

typedef double (*mmpp_loglik_fn)(
    double*,
    int,
    double*,
    int,
    double*,
    int,
    double*,
    int,
    int,
    int,
    double*,
    int,
    double*,
    int,
    double*,
    int,
    double*,
    int,
    double*,
    int,
    int,
    double*,
    int,
    double*,
    int,
    double,
    int,
    int,
    int,
    int,
    double,
    double,
    double,
    int,
    double, double, double, double, double,
    int, double,
    int);

double moveMMPP_nimble_loglik(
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
      int log_p
  )
{
  static mmpp_loglik_fn fn = NULL;
  if (fn == NULL) fn = (mmpp_loglik_fn) R_GetCCallable("moveMMPP", "c_mmpp_loglik");
  return fn(id_ptr, n_id, period_ptr, n_period, dt_ptr, n_dt, cell_ptr, n_cell, ns, np, Xb_l_ptr, n_Xb_l, fix_l_ptr, n_fix_l, period_l_ptr, n_period_l, cell_l_ptr, n_cell_l, from_to_ptr, n_from_to_rows, n_from_to_cols, Xb_q_r_ptr, n_Xb_q_r, Xb_q_m_ptr, n_Xb_q_m, eq_prec, link_l, link_r, link_m, struc, a_l, a_r, a_m, norm_int,
            l_l, u_l, l_r, u_r, clip, nthreads, drop, log_p);
}
