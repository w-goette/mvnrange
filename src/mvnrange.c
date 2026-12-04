/* Compiled kernels for mvnrange. Plain C against R's C API and Rmath only,
 * so the package needs no C++ toolchain and gains no run-time or link-time
 * dependencies. */

#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <Rmath.h>
#include <R_ext/Rdynload.h>

/* Conditional-on-factors CDF, survival function and density of the range for
 * independent N(M[i, j], s[j]^2) margins, integrated over factor nodes i
 * (weights W) and, for the index k attaining the minimum, an inner x rule
 * x = M[i, k] + s[k] * z with nodes z = zin[koff[k] .. koff[k + 1] - 1] and
 * weights win[.] (which include the N(0, 1) density):
 *
 *   F(c) = sum_k sum_i sum_g W[i] win[g] prod_{j != k} D_j(x, c),
 *   D_j(x, c) = Phi((x + c - M[i,j]) / s[j]) - Phi((x - M[i,j]) / s[j]).
 *
 * Each margin k has its own inner rule so that it can resolve features of
 * width s[j] / s[k] in z (heterogeneous conditional SDs).
 *
 * The density is the exact c-derivative of the same quadrature,
 *   f(c) = sum ... prod_{j != k} D_j * sum_{j != k} phi(zh_j) / (s_j D_j),
 * so a CDF and density evaluated together are mutually consistent (useful for
 * Newton steps in quantile inversion).
 *
 * All outputs are divided by the quadrature's total mass
 * Q = sum_k sum_i sum_g W[i] win[g] prod_{j != k} S_j (exactly 1 in theory),
 * which removes the common truncation error and makes F + (1 - F) = 1.
 *
 * The survival function 1 - F(c) is computed directly, without cancellation:
 * with S_j = P(X_j > x) and T_j = P(X_j > x + c) (so S_j = D_j + T_j),
 *   prod S_j - prod D_j = A, A_m = S_m A_{m-1} + T_m prod_{j < m} D_j,
 * a recursion over positive terms only. Summed over k this is exactly
 * sum_k P(X_k = min) - F(c) = 1 - F(c) under the same quadrature.
 *
 * CDF/density entries stop as soon as their running weight drops to `tol`
 * or below, which cannot change the sum at double precision. Survival
 * entries stop only when their upper bound w0 * prod S underflows, so tiny
 * upper-tail probabilities keep their relative accuracy. Differences of
 * normal CDFs use the upper tail when the lower limit is positive, which
 * avoids cancellation. The lower-limit terms do not depend on c, so they are
 * computed at most once per (k, g, i) entry and shared by every c value.
 *
 * M: N x p (column-major); ord: (p - 1) x p integer, column k holds the
 * 1-based order in which margins j != k are visited.
 * mode: bit 1 = CDF, bit 2 = density, bit 4 = survival; the result holds the
 * requested blocks (each of length nc) in that order. */
SEXP C_factor_cdf(SEXP M_, SEXP s_, SEXP W_, SEXP zin_, SEXP win_, SEXP koff_,
                  SEXP cvals_, SEXP ord_, SEXP tol_, SEXP mode_) {
  const int N = Rf_nrows(M_);
  const int p = Rf_ncols(M_);
  const int nc = Rf_length(cvals_);
  const double tol = Rf_asReal(tol_);
  const int mode = Rf_asInteger(mode_);
  const int want_cdf = (mode & 1) != 0, want_pdf = (mode & 2) != 0,
            want_sf = (mode & 4) != 0;
  const int want_F = want_cdf || want_pdf;
  const double *M = REAL(M_), *s = REAL(s_), *W = REAL(W_);
  const double *zin = REAL(zin_), *win = REAL(win_), *cv = REAL(cvals_);
  const int *koff = INTEGER(koff_), *ord = INTEGER(ord_);
  const int nblk = want_cdf + want_pdf + want_sf;

  if (Rf_length(koff_) != p + 1) Rf_error("'koff' must have length p + 1.");

  SEXP out = PROTECT(Rf_allocVector(REALSXP, (R_xlen_t)nblk * nc));
  double *res = REAL(out);

  const int ncs = nc > 0 ? nc : 1;
  double *Facc = (double *) R_alloc(ncs, sizeof(double));
  double *Dacc = (double *) R_alloc(ncs, sizeof(double));
  double *Sacc = (double *) R_alloc(ncs, sizeof(double));
  int *act = (int *) R_alloc(ncs, sizeof(int));
  double *inv_s = (double *) R_alloc(p, sizeof(double));
  double *zl = (double *) R_alloc(p, sizeof(double));
  double *tl = (double *) R_alloc(p, sizeof(double));   /* lower-limit tail */
  double *Sj = (double *) R_alloc(p, sizeof(double));   /* P(X_j > x) */
  int *stamp = (int *) R_alloc(p, sizeof(int));

  int na = 0;
  for (int ic = 0; ic < nc; ++ic) {
    Facc[ic] = 0.0;
    Dacc[ic] = 0.0;
    Sacc[ic] = 0.0;
    if (cv[ic] > 0.0) act[na++] = ic;   /* NaN and c <= 0 are not active */
  }
  for (int j = 0; j < p; ++j) {
    inv_s[j] = 1.0 / s[j];
    stamp[j] = 0;
  }

  int cur = 0;
  double Qtot = 0.0;
  if (na > 0) {
    for (int k = 0; k < p; ++k) {
      R_CheckUserInterrupt();
      const int *ok = ord + (size_t)k * (p - 1);
      for (int g = koff[k]; g < koff[k + 1]; ++g) {
        const double zg = s[k] * zin[g];
        const double wg = win[g];
        for (int i = 0; i < N; ++i) {
          const double w0 = W[i] * wg;
          if (!(w0 > 0.0)) continue;
          const double x = M[i + (size_t)k * N] + zg;
          ++cur;  /* invalidates the per-entry lower-limit cache */
#define LOWER_LIMIT(j)                                                     \
          if (stamp[j] != cur) {                                           \
            const double z_ = (x - M[i + (size_t)(j) * N]) * inv_s[j];     \
            stamp[j] = cur;                                                \
            zl[j] = z_;                                                    \
            tl[j] = (z_ > 0.0) ? Rf_pnorm5(z_, 0.0, 1.0, 0, 0)             \
                               : Rf_pnorm5(z_, 0.0, 1.0, 1, 0);            \
            Sj[j] = (z_ > 0.0) ? tl[j] : 1.0 - tl[j];                      \
          }
          /* Quadrature total mass, sum_k P(X_k = min); exactly 1 in theory */
          {
            double PS = w0;
            for (int jj = 0; jj < p - 1 && PS > 0.0; ++jj) {
              const int j = ok[jj] - 1;
              LOWER_LIMIT(j)
              PS *= Sj[j];
            }
            Qtot += PS;
          }
          for (int a = 0; a < na; ++a) {
            const double c = cv[act[a]];
            if (want_F && w0 > tol) {
              double w = w0, sdens = 0.0;
              int alive = 1;
              for (int jj = 0; jj < p - 1; ++jj) {
                const int j = ok[jj] - 1;
                LOWER_LIMIT(j)
                const double z = zl[j];
                const double zh = z + c * inv_s[j];
                const double d = (z > 0.0)
                  ? tl[j] - Rf_pnorm5(zh, 0.0, 1.0, 0, 0)
                  : Rf_pnorm5(zh, 0.0, 1.0, 1, 0) - tl[j];
                w *= d;
                if (!(w > tol)) { alive = 0; break; }
                if (want_pdf) sdens += Rf_dnorm4(zh, 0.0, 1.0, 0) * inv_s[j] / d;
              }
              if (alive) {
                Facc[act[a]] += w;
                Dacc[act[a]] += w * sdens;
              }
            }
            if (want_sf) {
              /* A = prod S - prod D over the margins visited so far */
              double A = 0.0, PD = 1.0, PS = 1.0;
              for (int jj = 0; jj < p - 1; ++jj) {
                const int j = ok[jj] - 1;
                LOWER_LIMIT(j)
                const double z = zl[j];
                const double zh = z + c * inv_s[j];
                const double S = Sj[j];
                const double T = Rf_pnorm5(zh, 0.0, 1.0, 0, 0);
                const double d = (z > 0.0)
                  ? tl[j] - T
                  : Rf_pnorm5(zh, 0.0, 1.0, 1, 0) - tl[j];
                A = S * A + T * PD;
                PD *= d;
                PS *= S;
                if (!(w0 * PS > 0.0)) break;  /* A <= PS: underflowed */
              }
              Sacc[act[a]] += w0 * A;
            }
          }
#undef LOWER_LIMIT
        }
      }
    }
  }

  /* Normalize by the quadrature's total mass so that F + (1 - F) = 1 and
   * F reaches 1, absorbing the common mass error of the truncated rules. */
  const double invQ = (Qtot > 0.0) ? 1.0 / Qtot : 1.0;
  double *blk = res;
  if (want_cdf) {
    for (int ic = 0; ic < nc; ++ic) {
      const double t = Facc[ic] * invQ;
      blk[ic] = ISNAN(cv[ic]) ? NA_REAL : (t < 0.0 ? 0.0 : (t > 1.0 ? 1.0 : t));
    }
    blk += nc;
  }
  if (want_pdf) {
    for (int ic = 0; ic < nc; ++ic) {
      const double t = Dacc[ic] * invQ;
      blk[ic] = ISNAN(cv[ic]) ? NA_REAL : (t < 0.0 ? 0.0 : t);
    }
    blk += nc;
  }
  if (want_sf) {
    for (int ic = 0; ic < nc; ++ic) {
      const double c = cv[ic];
      const double t = Sacc[ic] * invQ;
      blk[ic] = ISNAN(c) ? NA_REAL
        : (c <= 0.0 ? 1.0 : (t < 0.0 ? 0.0 : (t > 1.0 ? 1.0 : t)));
    }
  }
  UNPROTECT(1);
  return out;
}

/* Row-wise range of (X + mu) for an n x p matrix X and a length-p shift mu. */
SEXP C_row_range(SEXP X_, SEXP mu_) {
  const int n = Rf_nrows(X_);
  const int p = Rf_ncols(X_);
  const double *X = REAL(X_), *mu = REAL(mu_);
  SEXP out = PROTECT(Rf_allocVector(REALSXP, n));
  double *r = REAL(out);
  double *mn = (double *) R_alloc(n > 0 ? n : 1, sizeof(double));
  for (int i = 0; i < n; ++i) {
    const double v = X[i] + mu[0];
    r[i] = v;
    mn[i] = v;
  }
  for (int j = 1; j < p; ++j) {
    const double *col = X + (size_t)j * n;
    const double m = mu[j];
    for (int i = 0; i < n; ++i) {
      const double v = col[i] + m;
      if (v > r[i]) r[i] = v;
      if (v < mn[i]) mn[i] = v;
    }
  }
  for (int i = 0; i < n; ++i) r[i] -= mn[i];
  UNPROTECT(1);
  return out;
}

static const R_CallMethodDef call_methods[] = {
  {"factor_cdf", (DL_FUNC) &C_factor_cdf, 10},
  {"row_range",  (DL_FUNC) &C_row_range,  2},
  {NULL, NULL, 0}
};

void R_init_mvnrange(DllInfo *dll) {
  R_registerRoutines(dll, NULL, call_methods, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
}
