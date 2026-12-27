/* The seven growth models, dC/dt with z = (r, p, a, K, I0, alpha, d).
 * Closed forms where they exist; GLM and GRM use the ODE solver. */
#include "core.h"
static void grm_rhs(double t, const double *x, const double *p, double *dx) {
  double c = x[0]; dx[0] = c > 0 ? p[0] * R_pow(c, p[1]) * (1 - R_pow(c / p[3], p[2])) : 0;
}
static int model_curve(const prob *P, const double *z, const double *t, int nt, double *out, double *st) {
  double r = z[0], p = z[1], a = z[2], K = z[3], I0 = z[4], *C = st, q[4] = {r, p, a, K}; int i, bad = 0;
  for (i = 0; i < 5; i++) if (!R_FINITE(z[i])) return 1;
  if (!C) C = R_Calloc(nt, double);
  if (P->flag == 1 || P->flag == 2) {
    double y = I0; if (P->flag == 1) q[2] = 1;
    bad = solve_states(grm_rhs, 1, q, &y, t, nt, C, P->rtol, P->atol);
  } else for (i = 0; i < nt; i++) {
    double s = t[i] - t[0], m = 1 - p;
    if (I0 <= 0) { C[i] = 0; continue; }
    switch (P->flag) {
      case -1: C[i] = I0 * exp(r * s); break;
      case 0:  C[i] = m < 1e-10 ? I0 * exp(r * s) : I0 * exp(log1p(r * m * s * R_pow(I0, -m)) / m); break;
      case 3:  C[i] = K / (1 + (K / I0 - 1) * exp(-r * s)); break;
      case 4:  C[i] = a < 1e-12 ? I0 : K * exp(-log1p(expm1(a * log(K / I0)) * exp(-r * a * s)) / a); break;
      default: C[i] = I0 * exp(-(r / a) * expm1(-a * s));
    }
    if (!R_FINITE(C[i])) bad = 1;
  }
  if (!bad) { out[0] = I0; for (i = 1; i < nt; i++) out[i] = fabs(C[i] - C[i-1]); }
  if (!st) R_Free(C);
  return bad;
}
