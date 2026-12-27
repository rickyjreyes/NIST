/* scan_k of R/nist_scan_lib.R, line by line: Poisson fit with ridge 1e-8, at most 60 steps, stop at 1e-8.
   X0: n x p0 (intercept, polynomial); trig: n x 2K table of cos(k ell), sin(k ell). R CMD SHLIB scan_k.c */
#include <math.h>
#include <string.h>
#define EPS 1e-12
static int solve(double *A, double *b, int p) {
  for (int c = 0; c < p; c++) {
    int m = c;
    for (int r = c + 1; r < p; r++) if (fabs(A[r * p + c]) > fabs(A[m * p + c])) m = r;
    if (fabs(A[m * p + c]) < 1e-300) return 1;
    if (m != c) { for (int j = 0; j < p; j++) { double t = A[c * p + j]; A[c * p + j] = A[m * p + j]; A[m * p + j] = t; } double t = b[c]; b[c] = b[m]; b[m] = t; }
    for (int r = c + 1; r < p; r++) { double f = A[r * p + c] / A[c * p + c]; for (int j = c; j < p; j++) A[r * p + j] -= f * A[c * p + j]; b[r] -= f * b[c]; }
  }
  for (int r = p - 1; r >= 0; r--) { double s = b[r]; for (int j = r + 1; j < p; j++) s -= A[r * p + j] * b[j]; b[r] = s / A[r * p + r]; }
  return 0;
}
static double fit(int n, int p, const double *y, const double *B, const double **X, double *beta, double *mu, int *bad) {
  double sy = 0, sb = 0, A[36], v[6];
  for (int i = 0; i < n; i++) { sy += y[i]; sb += B[i]; }
  memset(beta, 0, p * sizeof(double));
  beta[0] = log(fmax(sy, EPS) / fmax(sb, EPS));
  for (int it = 0; it <= 60; it++) {
    memset(A, 0, sizeof A); memset(v, 0, sizeof v);
    for (int i = 0; i < n; i++) {
      double e = 0;
      for (int j = 0; j < p; j++) e += X[j][i] * beta[j];
      e = fmin(fmax(e, -10), 10);
      mu[i] = fmax(B[i] * exp(e), EPS);
      if (it == 60) continue;
      double w = mu[i], z = w * e + (y[i] - w);
      for (int j = 0; j < p; j++) { double a = w * X[j][i]; for (int l = j; l < p; l++) A[j * p + l] += a * X[l][i]; v[j] += X[j][i] * z; }
    }
    if (it == 60) break;
    for (int j = 0; j < p; j++) { for (int l = 0; l < j; l++) A[j * p + l] = A[l * p + j]; A[j * p + j] += 1e-8; }
    if (solve(A, v, p)) { *bad = 1; break; }
    double d = 0;
    for (int j = 0; j < p; j++) { d = fmax(d, fabs(v[j] - beta[j])); beta[j] = v[j]; }
    if (d < 1e-8) it = 59;
  }
  double D = 0;
  for (int i = 0; i < n; i++) D += mu[i] - y[i] + (y[i] > 0 ? y[i] * log(y[i] / mu[i]) : 0);
  return 2 * D;
}
void scan_k_c(int *n, int *p0, int *K, double *y, double *b, double *X0, double *trig, double *delta, double *Dh, double *ca, double *cb, double *D0, double *mu0, int *bad) {
  double B[4096], mu[4096], beta[6];
  const double *X[6];
  for (int i = 0; i < *n; i++) B[i] = fmax(b[i], EPS);
  for (int j = 0; j < *p0; j++) X[j] = X0 + (size_t)j * *n;
  *D0 = fit(*n, *p0, y, B, X, beta, mu0, bad);
  for (int k = 0; k < *K; k++) {
    X[*p0] = trig + (size_t)(2 * k) * *n; X[*p0 + 1] = trig + (size_t)(2 * k + 1) * *n;
    Dh[k] = fit(*n, *p0 + 2, y, B, X, beta, mu, bad);
    delta[k] = *D0 - Dh[k]; ca[k] = beta[*p0]; cb[k] = beta[*p0 + 1];
  }
}
