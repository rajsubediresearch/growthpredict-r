/* Shared engine of growthpredict-r and quantdiffforecast-r.
 * ODE solvers, parameter transform, objective and least-squares optimizer.
 * The including file supplies model_curve(). */
#include <R.h>
#include <Rinternals.h>
#include <Rmath.h>
#include <math.h>
#include <string.h>

typedef void (*rhs_fn)(double t, const double *x, const double *p, double *dx);

/* ---------- ODE solvers. States are kept nonnegative, as in the toolboxes ---------- */
static int rhs_nn(rhs_fn f, int n, double t, const double *x, const double *p, double *dx) {
  double xc[n]; int i;
  for (i = 0; i < n; i++) xc[i] = x[i] > 0 ? x[i] : 0;
  f(t, xc, p, dx);
  for (i = 0; i < n; i++) { if (!R_FINITE(dx[i]) || xc[i] > 1e30) return 1; if (x[i] <= 0 && dx[i] < 0) dx[i] = 0; }
  return 0;
}

/* Dormand-Prince 5(4). Returns 0 done, 1 step budget used (stiff), 2 failed. t, y, h are updated. */
static int dopri5(rhs_fn f, int n, const double *p, double *y, double *t, double t1, double *h,
                  double rtol, double atol, int *budget) {
  static const double a21=1./5,a31=3./40,a32=9./40,a41=44./45,a42=-56./15,a43=32./9,
    a51=19372./6561,a52=-25360./2187,a53=64448./6561,a54=-212./729,a61=9017./3168,a62=-355./33,
    a63=46732./5247,a64=49./176,a65=-5103./18656,a71=35./384,a73=500./1113,a74=125./192,a75=-2187./6784,a76=11./84,
    e1=71./57600,e3=-71./16695,e4=71./1920,e5=-17253./339200,e6=22./525,e7=-1./40;
  double k1[n],k2[n],k3[n],k4[n],k5[n],k6[n],k7[n],w[n]; int i;
  if (rhs_nn(f,n,*t,y,p,k1)) return 2;
  while (*t < t1) {
    if ((*budget)-- <= 0) return 1;
    double s = *h, left = t1 - *t; int last = 0;
    if (s >= left * (1 - 1e-12)) { s = left; last = 1; }
    if (s < 1e-14 * (fabs(*t) + 1e-3)) return 2;
    int bad = 0;
#define ST(expr) for (i = 0; i < n; i++) w[i] = y[i] + s * (expr)
    ST(a21*k1[i]); bad |= rhs_nn(f,n,*t+s/5,w,p,k2);
    if (!bad) { ST(a31*k1[i]+a32*k2[i]); bad |= rhs_nn(f,n,*t+0.3*s,w,p,k3); }
    if (!bad) { ST(a41*k1[i]+a42*k2[i]+a43*k3[i]); bad |= rhs_nn(f,n,*t+0.8*s,w,p,k4); }
    if (!bad) { ST(a51*k1[i]+a52*k2[i]+a53*k3[i]+a54*k4[i]); bad |= rhs_nn(f,n,*t+s*8/9,w,p,k5); }
    if (!bad) { ST(a61*k1[i]+a62*k2[i]+a63*k3[i]+a64*k4[i]+a65*k5[i]); bad |= rhs_nn(f,n,*t+s,w,p,k6); }
    if (!bad) { ST(a71*k1[i]+a73*k3[i]+a74*k4[i]+a75*k5[i]+a76*k6[i]); bad |= rhs_nn(f,n,*t+s,w,p,k7); }
    if (bad) { *h = s / 8; continue; }
    double err = 0;
    for (i = 0; i < n; i++) {
      double e = s * (e1*k1[i]+e3*k3[i]+e4*k4[i]+e5*k5[i]+e6*k6[i]+e7*k7[i]);
      double sc = atol + rtol * fmax2(fabs(y[i]), fabs(w[i]));
      err += (e/sc)*(e/sc);
    }
    err = sqrt(err / n);
    if (!R_FINITE(err)) { *h = s / 8; continue; }
    double fac = err > 0 ? 0.9 * pow(err, -0.2) : 5; fac = fmin2(5, fmax2(0.2, fac));
    if (err <= 1) {
      *t = last ? t1 : *t + s;
      memcpy(y, w, n * sizeof(double)); memcpy(k1, k7, n * sizeof(double));
      if (last) { if (s * fac > *h) *h = s * fac; } else *h = s * fac;
    } else *h = s * fmin2(1, fac);
  }
  return 0;
}

/* LU with partial pivoting; returns 1 if singular */
static int lu(int n, double *A, int *pv) {
  for (int k = 0; k < n; k++) {
    int m = k; for (int i = k+1; i < n; i++) if (fabs(A[i+n*k]) > fabs(A[m+n*k])) m = i;
    pv[k] = m; if (!(fabs(A[m+n*k]) > 0)) return 1;
    if (m != k) for (int j = 0; j < n; j++) { double q = A[k+n*j]; A[k+n*j] = A[m+n*j]; A[m+n*j] = q; }
    for (int i = k+1; i < n; i++) { double q = A[i+n*k] /= A[k+n*k]; for (int j = k+1; j < n; j++) A[i+n*j] -= q * A[k+n*j]; }
  }
  return 0;
}
static void lusolve(int n, const double *A, const int *pv, double *b) {
  for (int k = 0; k < n; k++) { double q = b[pv[k]]; b[pv[k]] = b[k]; b[k] = q; }
  for (int i = 1; i < n; i++) for (int j = 0; j < i; j++) b[i] -= A[i+n*j] * b[j];
  for (int i = n-1; i >= 0; i--) { for (int j = i+1; j < n; j++) b[i] -= A[i+n*j] * b[j]; b[i] /= A[i+n*i]; }
}

/* Stiff problems: extrapolated linearly implicit Euler method, order 7 */
#define EXK 7
static int stiff_solve(rhs_fn f, int n, const double *p, double *y, double *t, double t1, double *h,
                       double rtol, double atol, int *budget) {
  double J[n*n], A[n*n], T[EXK][n], f0[n], w[n], d[n]; int pv[n], i, j, k, m;
  while (*t < t1) {
    if ((*budget)-- <= 0) return 1;
    double s = *h, left = t1 - *t; int last = 0, bad = 0;
    if (s >= left * (1 - 1e-12)) { s = left; last = 1; }
    if (s < 1e-14 * (fabs(*t) + 1e-3)) return 2;
    if (rhs_nn(f, n, *t, y, p, f0)) return 2;
    for (j = 0; j < n; j++) {
      memcpy(w, y, n * sizeof(double)); double q = 1e-7 * fmax2(fabs(y[j]), 1e-3); w[j] += q;
      if (rhs_nn(f, n, *t, w, p, d)) return 2;
      for (i = 0; i < n; i++) J[i+n*j] = (d[i] - f0[i]) / q;
    }
    double err = 0;
    for (k = 0; k < EXK && !bad; k++) {
      int ns = k + 1; double hs = s / ns, old[n], now[n];
      for (j = 0; j < n; j++) for (i = 0; i < n; i++) A[i+n*j] = (i == j) - hs * J[i+n*j];
      if (lu(n, A, pv)) { bad = 1; break; }
      memcpy(w, y, n * sizeof(double));
      for (m = 0; m < ns && !bad; m++) {
        if (rhs_nn(f, n, *t + (m+1)*hs, w, p, d)) { bad = 1; break; }
        for (i = 0; i < n; i++) d[i] *= hs;
        lusolve(n, A, pv, d);
        for (i = 0; i < n; i++) { w[i] += d[i]; if (!R_FINITE(w[i])) bad = 1; }
      }
      if (bad) break;
      memcpy(now, w, n * sizeof(double));                    /* Aitken-Neville, T[c] = column c */
      for (int c = 0; c < k; c++) {
        double r = (double)ns / (ns - c - 1) - 1;
        for (i = 0; i < n; i++) { old[i] = T[c][i]; T[c][i] = now[i]; now[i] = now[i] + (now[i] - old[i]) / r; }
      }
      memcpy(T[k], now, n * sizeof(double));
    }
    if (bad) { *h = s / 8; continue; }
    for (i = 0; i < n; i++) {
      double sc = atol + rtol * fmax2(fabs(y[i]), fabs(T[EXK-1][i])), e = (T[EXK-1][i] - T[EXK-2][i]) / sc; err += e*e;
    }
    err = sqrt(err / n);
    double fac = err > 0 ? 0.8 * pow(err, -1.0 / EXK) : 4; fac = fmin2(4, fmax2(0.1, fac));
    if (err <= 1) { *t = last ? t1 : *t + s; memcpy(y, T[EXK-1], n * sizeof(double)); if (!last || s*fac > *h) *h = s * fac; }
    else *h = s * fmin2(0.9, fac);
  }
  return 0;
}

/* States at t[0..nt-1] (nt x n, by column), starting from y at t[0]. Returns 0 if complete. */
static int solve_states(rhs_fn f, int n, const double *p, double *y, const double *t, int nt, double *out, double rtol, double atol) {
  double tt = t[0], h = nt > 1 ? 0.01 * (t[1] - t[0]) : 1; int budget = 3000 + 20 * nt, stiff = 0, st;
  for (int j = 0; j < n; j++) out[nt*j] = y[j];
  for (int i = 1; i < nt; i++) {
    st = stiff ? stiff_solve(f,n,p,y,&tt,t[i],&h,rtol,atol,&budget) : dopri5(f,n,p,y,&tt,t[i],&h,rtol,atol,&budget);
    if (st == 1 && !stiff) { stiff = 1; budget = 3000 + 20 * nt; st = stiff_solve(f,n,p,y,&tt,t[i],&h,rtol,atol,&budget); }
    if (st) return 1;
    for (int j = 0; j < n; j++) { if (y[j] < 0) y[j] = 0; out[i+nt*j] = y[j]; }
  }
  return 0;
}

/* ---------- one fitting problem ---------- */
typedef struct {
  int nz, nfree, *fi, *lg;        /* parameters, free ones, log10 scale */
  double *LB, *UB, *lo, *hi, *z0; /* bounds, bounds on the search scale, values of fixed parameters */
  int jk, ji; double gap;         /* K and I0 coupled so that K > I0 (jk = -1: not used) */
  int nt, ns, method, cond, ia;   /* times, series, estimator, first point fixed, position of alpha */
  double *t, *y;
  int nstate, flag, *idx, *dif; double *y0, *prior, rtol, atol;
  double *curve, *work;
} prob;

/* incidence or level curves, nt x ns. Returns nonzero on failure. st: optional states */
static int model_curve(const prob *P, const double *z, const double *t, int nt, double *out, double *st);

static void gaplim(const prob *P, double I0, double *a, double *b) {
  *a = log10(fmax2(P->gap, P->LB[P->jk] - I0)); *b = log10(P->UB[P->jk] - I0);
}
static void from_u(const prob *P, const double *u, double *z) {
  memcpy(z, P->z0, P->nz * sizeof(double)); double uk = 0;
  for (int k = 0; k < P->nfree; k++) {
    int i = P->fi[k]; double q = fmin2(1, fmax2(0, u[k]));
    if (i == P->jk) { uk = q; continue; }
    double v = P->lo[i] + q * (P->hi[i] - P->lo[i]); if (P->lg[i]) v = R_pow(10., v);
    z[i] = fmin2(P->UB[i], fmax2(P->LB[i], v));
  }
  if (P->jk >= 0) { double a, b; gaplim(P, z[P->ji], &a, &b);
    z[P->jk] = fmin2(P->UB[P->jk], fmax2(P->LB[P->jk], z[P->ji] + R_pow(10., a + uk * (b - a)))); }
}
static void to_u(const prob *P, const double *z, double *u) {
  for (int k = 0; k < P->nfree; k++) {
    int i = P->fi[k]; double q;
    if (i == P->jk) { double a, b; gaplim(P, z[P->ji], &a, &b); q = (log10(fmax2(P->gap, z[i] - z[P->ji])) - a) / (b - a); }
    else { double v = P->lg[i] ? log10(fmax2(z[i], 1e-300)) : z[i]; q = (v - P->lo[i]) / (P->hi[i] - P->lo[i]); }
    u[k] = fmin2(1, fmax2(0, q));
  }
}

/* Negative log-likelihood of one count: variance m + al * m^pw (al = 0: Poisson) */
static double nll1(double y, double m, double al, double pw) {
  int whole = y == floor(y);
  double sz = al > 0 ? R_pow(m, 2 - pw) / al : R_PosInf;
  if (!R_FINITE(sz) || sz > 1e14) return whole ? -dpois(y, m, 1) : -(y*log(m) - m - lgammafn(y+1));
  if (whole) return -dnbinom_mu(y, sz, m, 1);
  return -(lgammafn(y+sz) - lgammafn(sz) - lgammafn(y+1) + sz*log(sz/(sz+m)) + y*log(m/(sz+m)));
}
/* Objective: 0 sum of squares; 1, 3, 4, 5 full negative log-likelihood; 6 sum of absolute errors */
static double objective(const prob *P, const double *z, const double *mu) {
  double s = 0, al = z[P->ia], pw = P->method == 3 ? 1 : P->method == 4 ? 2 : z[P->ia+1];
  for (int j = 0; j < P->ns; j++) for (int i = P->cond; i < P->nt; i++) {
    double m = mu[i+P->nt*j], y = P->y[i+P->nt*j];
    if (!R_FINITE(m)) return R_PosInf;
    if (P->method == 0) { s += (y-m)*(y-m); continue; }
    if (P->method == 6) { s += fabs(y-m); continue; }
    if (m <= 0) { if (y > 0) return R_PosInf; continue; }
    s += nll1(y, m, P->method == 1 ? 0 : al, pw);
  }
  return R_FINITE(s) ? s : R_PosInf;
}
static double obj_u(const prob *P, const double *u) {
  double z[P->nz]; from_u(P, u, z);
  if (model_curve(P, z, P->t, P->nt, P->curve, NULL)) return R_PosInf;
  return objective(P, z, P->curve);
}

/* Residuals for the least-squares optimizer. kind 0: raw, 1: Poisson deviance */
static double resid(const prob *P, const double *u, int kind, double *r) {
  double z[P->nz], s = 0; int k = 0; from_u(P, u, z);
  if (model_curve(P, z, P->t, P->nt, P->curve, NULL)) return R_PosInf;
  for (int j = 0; j < P->ns; j++) for (int i = P->cond; i < P->nt; i++) {
    double m = P->curve[i+P->nt*j], y = P->y[i+P->nt*j], e = m - y;
    if (!R_FINITE(m)) return R_PosInf;
    if (kind == 1) {
      if (m <= 0) { if (y > 0) return R_PosInf; e = 0; }
      else if (y <= 0) e = sqrt(2*m);
      else if (fabs(e) < 1e-4 * y) e /= sqrt(y);
      else { double q = 2 * (y*log(y/m) + e); e = (e > 0 ? 1 : -1) * sqrt(q > 0 ? q : 0); }
    }
    r[k++] = e; s += e*e;
  }
  return s;
}

/* Levenberg-Marquardt inside the unit box. Returns 1 if converged. */
static int lm_box(const prob *P, double *u, int kind, double h0, int maxit, double *fout) {
  int q = P->nfree, m = (P->nt - P->cond) * P->ns, i, j, k, it, small = 0;
  double *r = P->work, *r2 = r + m, *J = r2 + m;
  double A[q*q], M[q*q], g[q], d[q], v[q], lam = 1e-3, f = resid(P, u, kind, r); int act[q], pv[q];
  *fout = f; if (!R_FINITE(f)) return 0;
  for (it = 0; it < maxit; it++) {
    R_CheckUserInterrupt();
    for (j = 0; j < q; j++) {
      memcpy(v, u, q * sizeof(double)); double s = u[j] + h0 > 1 ? -h0 : h0; v[j] += s;
      if (!R_FINITE(resid(P, v, kind, r2))) { s = -s; v[j] = u[j] + s; if (v[j] < 0 || v[j] > 1 || !R_FINITE(resid(P, v, kind, r2))) return 0; }
      for (i = 0; i < m; i++) J[i+m*j] = (r2[i] - r[i]) / s;
    }
    int na = 0;
    for (j = 0; j < q; j++) { g[j] = 0; for (i = 0; i < m; i++) g[j] += J[i+m*j]*r[i];
      for (k = 0; k <= j; k++) { double s = 0; for (i = 0; i < m; i++) s += J[i+m*j]*J[i+m*k]; A[j+q*k] = A[k+q*j] = s; } }
    for (j = 0; j < q; j++) if (!((u[j] <= 0 && g[j] > 0) || (u[j] >= 1 && g[j] < 0)) && A[j+q*j] > 0) act[na++] = j;
    if (!na || f == 0) return 1;
    int better = 0; double fq = f;
    for (int tr = 0; tr < 14; tr++) {
      for (j = 0; j < na; j++) { for (k = 0; k < na; k++) M[j+na*k] = A[act[j]+q*act[k]]; M[j+na*j] *= 1 + lam; d[j] = -g[act[j]]; }
      if (!lu(na, M, pv)) {
        lusolve(na, M, pv, d); memcpy(v, u, q * sizeof(double)); int fin = 1;
        for (j = 0; j < na; j++) { if (!R_FINITE(d[j])) fin = 0; v[act[j]] = fmin2(1, fmax2(0, u[act[j]] + d[j])); }
        if (fin) { fq = resid(P, v, kind, r2); if (R_FINITE(fq) && fq < f) { better = 1; break; } }
      }
      lam = fmax2(lam, 1e-7) * 8;
    }
    if (!better) return 1;                                   /* no downhill step left */
    small = f - fq <= 1e-9 * f ? small + 1 : 0;
    memcpy(u, v, q * sizeof(double)); memcpy(r, r2, m * sizeof(double)); f = *fout = fq; lam /= 6;
    if (small >= 3) return 1;
  }
  return 0;
}

/* Dispersion parameters at a fixed curve mu (no ODE solves). u[ka]: alpha, u[kd]: d, -1 if fixed */
static double disp_obj(const prob *P, double *u, int k, double v, const double *mu) {
  double z[P->nz], o = u[k], f; u[k] = v; from_u(P, u, z); f = objective(P, z, mu); u[k] = o; return R_FINITE(f) ? f : 1e300;
}
static double disp_line(const prob *P, double *u, int k, const double *mu, int kin, double w);
static double disp_at(const prob *P, double *u, int k, double v, const double *mu, int kin) {
  if (kin < 0) return disp_obj(P, u, k, v, mu);
  double o = u[k]; u[k] = v; double f = disp_line(P, u, kin, mu, -1, 1); u[k] = o; return f;
}
/* golden-section search for u[k] within w of its value; kin >= 0 re-optimizes a second parameter each time */
static double disp_line(const prob *P, double *u, int k, const double *mu, int kin, double w) {
  double a = fmax2(0, u[k]-w), b = fmin2(1, u[k]+w), g = 0.6180339887498949, best = u[k], fb = disp_at(P,u,k,best,mu,kin);
  if (w >= 1) for (int i = 0; i <= 12; i++) { double x = i / 12., f = disp_at(P,u,k,x,mu,kin); if (f < fb) { fb = f; best = x; } }
  if (w >= 1) { a = fmax2(0, best - 1./12); b = fmin2(1, best + 1./12); }
  double c = b - g*(b-a), d = a + g*(b-a), fc = disp_at(P,u,k,c,mu,kin), fd = disp_at(P,u,k,d,mu,kin);
  while (b - a > 1e-7) {
    if (fc < fd) { b = d; d = c; fd = fc; c = b - g*(b-a); fc = disp_at(P,u,k,c,mu,kin); }
    else { a = c; c = d; fc = fd; d = a + g*(b-a); fd = disp_at(P,u,k,d,mu,kin); }
    if (kin >= 0 && b - a < 1e-4) break;
  }
  if (fc < fb) { fb = fc; best = c; }
  if (fd < fb) { fb = fd; best = d; }
  u[k] = best;
  if (kin >= 0) fb = disp_line(P, u, kin, mu, -1, 1);
  return fb;
}

/* Likelihood fit: Fisher scoring for the curve, then the dispersion at that curve, repeated. Returns 1 if converged. */
static int fisher_box(const prob *P, double *u, double h0, int maxit, double *fout) {
  int q = P->nfree, m = (P->nt - P->cond) * P->ns, i, j, k, ii, small = 0, ka = -1, kd = -1, nm = 0, mean[q + 1], NT = P->nt * P->ns;
  for (k = 0; k < q; k++) { if (P->fi[k] == P->ia) ka = k; else if (P->fi[k] == P->ia + 1) kd = k; else mean[nm++] = k; }
  double *mu = P->work, *J = mu + NT, z[P->nz], v[q], A[nm*nm+1], M[nm*nm+1], g[nm+1], d[nm+1], lam = 1e-3, f; int act[nm+1], pv[nm+1]; (void) m;
#define DISP(w) do { if (ka >= 0 || kd >= 0) { if (kd >= 0 && ka >= 0) f = disp_line(P,u,kd,mu,ka,w); else f = disp_line(P,u,ka >= 0 ? ka : kd,mu,-1,w); } } while (0)
  from_u(P, u, z); *fout = R_PosInf;
  if (model_curve(P, z, P->t, P->nt, mu, NULL)) return 0;
  f = objective(P, z, mu); DISP(1);
  if (!R_FINITE(f) || f > 1e299) return 0;
  *fout = f;
  for (int it = 0; it < maxit && nm > 0; it++) {
    R_CheckUserInterrupt();
    for (j = 0; j < nm; j++) {
      memcpy(v, u, q * sizeof(double)); double s = u[mean[j]] + h0 > 1 ? -h0 : h0; v[mean[j]] += s; from_u(P, v, z);
      if (model_curve(P, z, P->t, P->nt, J + NT*j, NULL)) return 0;
      for (i = 0; i < NT; i++) J[i+NT*j] = (J[i+NT*j] - mu[i]) / s;
    }
    from_u(P, u, z); double al = P->method == 1 ? 0 : z[P->ia], pw = P->method == 3 ? 1 : P->method == 4 ? 2 : z[P->ia+1];
    for (j = 0; j < nm; j++) { g[j] = 0; for (k = 0; k < nm; k++) A[j+nm*k] = 0; }
    for (int c = 0; c < P->ns; c++) for (ii = P->cond; ii < P->nt; ii++) {
      i = ii + P->nt*c; double x = mu[i], y = P->y[i], e = 1e-5 * x, s, w;
      if (x <= 1e-290) { s = 1; w = 1e8; }
      else { s = (nll1(y, x+e, al, pw) - nll1(y, x-e, al, pw)) / (2*e); w = 1 / (x + (al > 0 ? al * R_pow(x, pw) : 0)); if (w > 1e8) w = 1e8; }
      if (!R_FINITE(s)) continue;
      for (j = 0; j < nm; j++) { g[j] += s * J[i+NT*j]; for (k = 0; k <= j; k++) A[j+nm*k] += w * J[i+NT*j] * J[i+NT*k]; }
    }
    int na = 0;
    for (j = 0; j < nm; j++) { for (k = 0; k < j; k++) A[k+nm*j] = A[j+nm*k];
      double uj = u[mean[j]]; if (!((uj <= 0 && g[j] > 0) || (uj >= 1 && g[j] < 0)) && A[j+nm*j] > 0) act[na++] = j; }
    int better = 0; double fq = f, *mq = P->curve;
    for (int tr = 0; tr < 14 && na; tr++) {
      for (j = 0; j < na; j++) { for (k = 0; k < na; k++) M[j+na*k] = A[act[j]+nm*act[k]]; M[j+na*j] *= 1 + lam; d[j] = -g[act[j]]; }
      if (!lu(na, M, pv)) {
        lusolve(na, M, pv, d); memcpy(v, u, q * sizeof(double)); int fin = 1;
        for (j = 0; j < na; j++) { int c = mean[act[j]]; if (!R_FINITE(d[j])) fin = 0; v[c] = fmin2(1, fmax2(0, u[c] + d[j])); }
        if (fin) { from_u(P, v, z); if (!model_curve(P, z, P->t, P->nt, mq, NULL)) { fq = objective(P, z, mq); if (R_FINITE(fq) && fq < f) { better = 1; break; } } }
      }
      lam = fmax2(lam, 1e-7) * 8;
    }
    double f0 = f;
    if (better) { memcpy(u, v, q * sizeof(double)); memcpy(mu, mq, NT * sizeof(double)); f = fq; lam /= 6; }
    if (ka >= 0 || kd >= 0) DISP(it < 2 ? 1 : 0.02);
    *fout = f;
    small = f0 - f <= 1e-9 * (1 + fabs(f)) ? small + 1 : 0;
    if (!better) { if (small >= 1) return 1; lam = 1e-3; }
    if (small >= 3) return 1;
  }
  return nm == 0;
}

/* ---------- R interface ---------- */
static SEXP el(SEXP L, const char *nm) {
  SEXP n = getAttrib(L, R_NamesSymbol);
  for (int i = 0; i < length(L); i++) if (!strcmp(CHAR(STRING_ELT(n, i)), nm)) return VECTOR_ELT(L, i);
  error("missing element '%s'", nm); return R_NilValue;
}
static double *cpd(SEXP x) { int n = length(x); double *p = R_Calloc(n + 1, double); if (n) memcpy(p, REAL(x), n * sizeof(double)); return p; }
static int *cpi(SEXP x) { int n = length(x); int *p = R_Calloc(n + 1, int); if (n) memcpy(p, INTEGER(x), n * sizeof(int)); return p; }
static void prob_free(SEXP e) {
  prob *P = (prob*) R_ExternalPtrAddr(e); if (!P) return;
  R_Free(P->fi); R_Free(P->lg); R_Free(P->LB); R_Free(P->UB); R_Free(P->lo); R_Free(P->hi); R_Free(P->z0); R_Free(P->t); R_Free(P->y);
  R_Free(P->idx); R_Free(P->dif); R_Free(P->y0); R_Free(P->prior); R_Free(P->curve); R_Free(P->work); R_Free(P);
  R_ClearExternalPtr(e);
}
static prob *getp(SEXP e) { prob *P = (prob*) R_ExternalPtrAddr(e); if (!P) error("the fitting problem is no longer valid"); return P; }

SEXP qe_new(SEXP L) {
  prob *P = R_Calloc(1, prob);
  P->LB = cpd(el(L,"LB")); P->UB = cpd(el(L,"UB")); P->lo = cpd(el(L,"lo")); P->hi = cpd(el(L,"hi")); P->z0 = cpd(el(L,"z0"));
  P->lg = cpi(el(L,"lg")); P->fi = cpi(el(L,"free")); P->nz = length(el(L,"LB")); P->nfree = length(el(L,"free"));
  P->jk = asInteger(el(L,"jk")); P->ji = asInteger(el(L,"ji")); P->gap = asReal(el(L,"gap"));
  P->t = cpd(el(L,"t")); P->y = cpd(el(L,"y")); P->nt = length(el(L,"t")); P->ns = asInteger(el(L,"ns"));
  P->method = asInteger(el(L,"method")); P->cond = asInteger(el(L,"cond")); P->ia = asInteger(el(L,"ia"));
  P->nstate = asInteger(el(L,"nstate")); P->flag = asInteger(el(L,"flag")); P->idx = cpi(el(L,"idx")); P->dif = cpi(el(L,"dif"));
  P->y0 = cpd(el(L,"y0")); P->prior = cpd(el(L,"prior")); P->rtol = asReal(el(L,"rtol")); P->atol = asReal(el(L,"atol"));
  int m = P->nt * P->ns; P->curve = R_Calloc(m + 1, double); P->work = R_Calloc(m * (P->nfree + 3) + 1, double);
  SEXP e = PROTECT(R_MakeExternalPtr(P, R_NilValue, R_NilValue)); R_RegisterCFinalizerEx(e, prob_free, TRUE);
  UNPROTECT(1); return e;
}
SEXP qe_from_u(SEXP e, SEXP u) { prob *P = getp(e); SEXP z = PROTECT(allocVector(REALSXP, P->nz)); from_u(P, REAL(u), REAL(z)); UNPROTECT(1); return z; }
SEXP qe_to_u(SEXP e, SEXP z) { prob *P = getp(e); SEXP u = PROTECT(allocVector(REALSXP, P->nfree)); to_u(P, REAL(z), REAL(u)); UNPROTECT(1); return u; }
SEXP qe_obj(SEXP e, SEXP u) { return ScalarReal(obj_u(getp(e), REAL(u))); }
SEXP qe_lm(SEXP e, SEXP u, SEXP kind, SEXP h, SEXP maxit) {
  prob *P = getp(e); SEXP ans = PROTECT(allocVector(VECSXP, 3)), v = PROTECT(duplicate(u)), nm = PROTECT(allocVector(STRSXP, 3)); double f;
  int kd = asInteger(kind), ok = kd == 2 ? fisher_box(P, REAL(v), asReal(h), asInteger(maxit), &f) : lm_box(P, REAL(v), kd, asReal(h), asInteger(maxit), &f);
  SET_VECTOR_ELT(ans, 0, v); SET_VECTOR_ELT(ans, 1, ScalarReal(f)); SET_VECTOR_ELT(ans, 2, ScalarLogical(ok));
  SET_STRING_ELT(nm, 0, mkChar("u")); SET_STRING_ELT(nm, 1, mkChar("f")); SET_STRING_ELT(nm, 2, mkChar("ok"));
  setAttrib(ans, R_NamesSymbol, nm); UNPROTECT(3); return ans;
}
/* list(curve = nt x ns, states = nt x nstate); NULL if the solve fails */
SEXP qe_curve(SEXP e, SEXP z, SEXP t) {
  prob *P = getp(e); int nt = length(t);
  SEXP ans = PROTECT(allocVector(VECSXP, 2)), C = PROTECT(allocMatrix(REALSXP, nt, P->ns)), S = PROTECT(allocMatrix(REALSXP, nt, P->nstate));
  int bad = model_curve(P, REAL(z), REAL(t), nt, REAL(C), REAL(S));
  SET_VECTOR_ELT(ans, 0, C); SET_VECTOR_ELT(ans, 1, S); UNPROTECT(3); return bad ? R_NilValue : ans;
}
