// Accelerated full-frequency Poisson log-linear scan.
//
// Same model and statistic as scripts/nist_wct_log_spectral_scan_FIXED.py:
//     log mu = log B + b0 + b1 z + a cos(k ell) + d sin(k ell)
//     statistic(k) = D(b0,b1 fit) - D(b0,b1,a,d fit)
//
// Solver: Newton's method (identical fixed point to the canonical IRLS), started
// from the fitted base model. Step 1 needs no exponentials. Step 2 evaluates the
// deviance gain at beta1 exactly and adds the Newton decrement g'H^-1 g, taken
// with the step-1 Hessian (relative error of the small correction is of the
// order of the amplitude). Blocks whose decrement exceeds `TOL` = 0.02 take full
// Newton steps until it does not.
//
// Cache layout: for each block of frequencies, all trials of a batch are swept
// while that block's cos/sin table sits in L1.

#include <immintrin.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <vector>

namespace {

template <class T> struct Vec;
template <> struct Vec<float> {
  typedef float type __attribute__((vector_size(64)));
  typedef int32_t itype __attribute__((vector_size(64)));
  static constexpr int N = 16;
  static constexpr int MANT = 23, BIAS = 127, TERMS = 7;
};
template <> struct Vec<double> {
  typedef double type __attribute__((vector_size(64)));
  typedef int64_t itype __attribute__((vector_size(64)));
  static constexpr int N = 8;
  static constexpr int MANT = 52, BIAS = 1023, TERMS = 13;
};

template <class T> using V = typename Vec<T>::type;

template <class T> inline V<T> splat(T x) { const V<T> zero{}; return zero + x; }

// exp(x) - 1 for |x| <= 10 (the canonical code clips eta to [-10, 10]).
template <class T> inline V<T> vexpm1(V<T> x) {
  typedef typename Vec<T>::itype I;
  const V<T> lo = splat<T>(T(-10)), hi = splat<T>(T(10));
  x = x < lo ? lo : x;
  x = x > hi ? hi : x;
  const V<T> t = x * splat<T>(T(1.4426950408889634));
  const V<T> half = t >= splat<T>(T(0)) ? splat<T>(T(0.5)) : splat<T>(T(-0.5));
  const I n = __builtin_convertvector(t + half, I);
  const V<T> fn = __builtin_convertvector(n, V<T>);
  V<T> r = x - fn * splat<T>(T(0.693145751953125));
  r = r - fn * splat<T>(T(1.42860682030941723212e-6));
  static const double inv_fact[14] = {1, 1, 0.5, 1.0 / 6, 1.0 / 24, 1.0 / 120, 1.0 / 720, 1.0 / 5040,
      1.0 / 40320, 1.0 / 362880, 1.0 / 3628800, 1.0 / 39916800, 1.0 / 479001600, 1.0 / 6227020800.0};
  V<T> p = splat<T>(T(inv_fact[Vec<T>::TERMS]));
  for (int m = Vec<T>::TERMS - 1; m >= 1; --m) p = p * r + splat<T>(T(inv_fact[m]));
  p = p * r;  // expm1(r)
  I bits = (n + Vec<T>::BIAS) << Vec<T>::MANT;
  V<T> two_n;
  std::memcpy(&two_n, &bits, sizeof(two_n));
  return two_n * p + (two_n - splat<T>(T(1)));
}

// Degree-6 Taylor form of expm1, used only when the block's |eta change| <= 0.35
// (truncation error below 1.3e-7, i.e. float32 rounding level).
template <class T> inline V<T> vexpm1_small(V<T> x) {
  V<T> p = splat<T>(T(1.0 / 720));
  p = p * x + splat<T>(T(1.0 / 120));
  p = p * x + splat<T>(T(1.0 / 24));
  p = p * x + splat<T>(T(1.0 / 6));
  p = p * x + splat<T>(T(0.5));
  p = p * x + splat<T>(T(1));
  return p * x;
}

template <class T> inline V<T> load(const T* p);

struct Ctx {
  int n, K, nblk_f, nblk_d;
  std::vector<double> z;
  std::vector<float> cf, sf;   // [block][bin][16]
  std::vector<double> cd, sd;  // [block][bin][8]
};

template <class T>
void build_table(const double* ell, const double* kg, int n, int K, int nblk, std::vector<T>& c, std::vector<T>& s) {
  constexpr int L = Vec<T>::N;
  c.resize(size_t(nblk) * n * L);
  s.resize(size_t(nblk) * n * L);
  for (int b = 0; b < nblk; ++b)
    for (int i = 0; i < n; ++i)
      for (int l = 0; l < L; ++l) {
        const double k = kg[std::min(b * L + l, K - 1)];
        c[(size_t(b) * n + i) * L + l] = T(std::cos(k * ell[i]));
        s[(size_t(b) * n + i) * L + l] = T(std::sin(k * ell[i]));
      }
}

template <class T> inline V<T> load(const T* p) { V<T> v; std::memcpy(&v, p, sizeof(v)); return v; }

#ifdef __AVX512F__
inline V<float> vsqrt_(V<float> a) { return (V<float>)_mm512_sqrt_ps((__m512)a); }
inline V<double> vsqrt_(V<double> a) { return (V<double>)_mm512_sqrt_pd((__m512d)a); }
#else  // portable path (same IEEE results; slower)
inline V<float> vsqrt_(V<float> a) { for (int i = 0; i < 16; ++i) a[i] = std::sqrt(a[i]); return a; }
inline V<double> vsqrt_(V<double> a) { for (int i = 0; i < 8; ++i) a[i] = std::sqrt(a[i]); return a; }
#endif

// Vectorised Cholesky factorisation / solve of the symmetric 4x4 system H x = g.
// H order: 00 01 11 02 12 22 03 13 23 33
template <class T> struct Chol {
  V<T> l10, l20, l30, l21, l31, l32, i0, i1, i2, i3;
  inline void factor(const V<T>* H) {
    auto vsqrt = [](V<T> a) { return vsqrt_(a); };
    const V<T> one = splat<T>(T(1));
    i0 = one / vsqrt(H[0]);
    l10 = H[1] * i0; l20 = H[3] * i0; l30 = H[6] * i0;
    i1 = one / vsqrt(H[2] - l10 * l10);
    l21 = (H[4] - l20 * l10) * i1; l31 = (H[7] - l30 * l10) * i1;
    i2 = one / vsqrt(H[5] - l20 * l20 - l21 * l21);
    l32 = (H[8] - l30 * l20 - l31 * l21) * i2;
    i3 = one / vsqrt(H[9] - l30 * l30 - l31 * l31 - l32 * l32);
  }
  inline void solve(const V<T>* g, V<T>* x) const {
    const V<T> y0 = g[0] * i0;
    const V<T> y1 = (g[1] - l10 * y0) * i1;
    const V<T> y2 = (g[2] - l20 * y0 - l21 * y1) * i2;
    const V<T> y3 = (g[3] - l30 * y0 - l31 * y1 - l32 * y2) * i3;
    x[3] = y3 * i3;
    x[2] = (y2 - l32 * x[3]) * i2;
    x[1] = (y1 - l21 * x[2] - l31 * x[3]) * i1;
    x[0] = (y0 - l10 * x[1] - l20 * x[2] - l30 * x[3]) * i0;
  }
};

// Base (drift-only) fit for one dataset, in double.
void base_fit(int n, const double* z, const double* y, const double* B, double* mu) {
  double sy = 0, sb = 0;
  for (int i = 0; i < n; ++i) { sy += y[i]; sb += std::max(B[i], 1e-12); }
  double b0 = std::log(std::max(sy, 1e-12) / std::max(sb, 1e-12)), b1 = 0;
  for (int it = 0; it < 60; ++it) {
    double g0 = 0, g1 = 0, h00 = 1e-8, h01 = 0, h11 = 1e-8;
    for (int i = 0; i < n; ++i) {
      const double m = std::max(B[i], 1e-12) * std::exp(b0 + b1 * z[i]);
      const double r = y[i] - m;
      g0 += r; g1 += r * z[i];
      h00 += m; h01 += m * z[i]; h11 += m * z[i] * z[i];
    }
    const double det = h00 * h11 - h01 * h01;
    const double d0 = (h11 * g0 - h01 * g1) / det, d1 = (h00 * g1 - h01 * g0) / det;
    b0 += d0; b1 += d1;
    if (std::max(std::fabs(d0), std::fabs(d1)) < 1e-10) break;
  }
  for (int i = 0; i < n; ++i) mu[i] = std::max(B[i], 1e-12) * std::exp(b0 + b1 * z[i]);
}

template <class T>
struct Trial {
  std::vector<T> mu0, y, r0;
  T S0, Sz, Szz;
};

template <class T>
void scan_impl(const Ctx& ctx, const T* ctab, const T* stab, int nblk, int ntr, const double* Y, const double* B,
               int b_stride, int fixed_idx, double* max_out, int32_t* arg_out, double* fixed_out, double* curve_out) {
  constexpr int L = Vec<T>::N;
  const int n = ctx.n, K = ctx.K;
  const T TOL = T(0.02);
  std::vector<T> z(n);
  T zmax = 0;
  for (int i = 0; i < n; ++i) { z[i] = T(ctx.z[i]); zmax = std::max(zmax, std::fabs(z[i])); }
  std::vector<Trial<T>> tr(ntr);
  std::vector<double> mu(n);
  for (int t = 0; t < ntr; ++t) {
    const double* y = Y + size_t(t) * n;
    base_fit(n, ctx.z.data(), y, B + size_t(t) * b_stride, mu.data());
    Trial<T>& q = tr[t];
    q.mu0.resize(n); q.y.resize(n); q.r0.resize(n);
    double S0 = 0, Sz = 0, Szz = 0;
    for (int i = 0; i < n; ++i) {
      q.mu0[i] = T(mu[i]); q.y[i] = T(y[i]); q.r0[i] = T(y[i] - mu[i]);
      S0 += mu[i]; Sz += mu[i] * ctx.z[i]; Szz += mu[i] * ctx.z[i] * ctx.z[i];
    }
    q.S0 = T(S0); q.Sz = T(Sz); q.Szz = T(Szz);
    max_out[t] = -INFINITY; arg_out[t] = 0;
  }

  for (int blk = 0; blk < nblk; ++blk) {
    const T* C = ctab + size_t(blk) * n * L;
    const T* S = stab + size_t(blk) * n * L;
    for (int t = 0; t < ntr; ++t) {
      const Trial<T>& q = tr[t];
      const V<T> zero = splat<T>(T(0));
      // ---- step 1: score step from the base fit ----
      V<T> gc = zero, gs = zero, h02 = zero, h03 = zero, h12 = zero, h13 = zero, h22 = zero, h23 = zero;
      for (int i = 0; i < n; ++i) {
        const V<T> c = load<T>(C + size_t(i) * L), s = load<T>(S + size_t(i) * L);
        const V<T> r = splat<T>(q.r0[i]), m = splat<T>(q.mu0[i]), zz = splat<T>(z[i]);
        gc += r * c; gs += r * s;
        const V<T> mc = m * c, ms = m * s;
        h02 += mc; h03 += ms; h12 += mc * zz; h13 += ms * zz; h22 += mc * c; h23 += mc * s;
      }
      V<T> H[10] = {splat<T>(q.S0), splat<T>(q.Sz), splat<T>(q.Szz), h02, h12, h22, h03, h13, h23,
                    splat<T>(q.S0) - h22};
      V<T> g[4] = {zero, zero, gc, gs};
      V<T> beta[4];
      Chol<T> ch;
      ch.factor(H);
      ch.solve(g, beta);

      // ---- step 2: exact gain at beta1 plus Newton decrement using the step-1 factor ----
      T bound = 0;
      for (int l = 0; l < L; ++l)
        bound = std::max(bound, std::fabs(beta[0][l]) + std::fabs(beta[1][l]) * zmax + std::fabs(beta[2][l]) +
                                    std::fabs(beta[3][l]));
      V<T> gain = zero, g0 = zero, g1 = zero, g2 = zero, g3 = zero;
      auto pass = [&](auto expm1_fn) {
        for (int i = 0; i < n; ++i) {
          const V<T> c = load<T>(C + size_t(i) * L), s = load<T>(S + size_t(i) * L);
          const V<T> zz = splat<T>(z[i]);
          const V<T> d = beta[0] + beta[1] * zz + beta[2] * c + beta[3] * s;
          const V<T> dm = splat<T>(q.mu0[i]) * expm1_fn(d);
          const V<T> r = splat<T>(q.r0[i]) - dm;
          gain += splat<T>(q.y[i]) * d - dm;
          g0 += r; g1 += r * zz; g2 += r * c; g3 += r * s;
        }
      };
      if (bound <= T(0.35))
        pass([](V<T> d) { return vexpm1_small<T>(d); });
      else
        pass([](V<T> d) { return vexpm1<T>(d); });
      V<T> gg[4] = {g0, g1, g2, g3};
      V<T> step[4];
      ch.solve(gg, step);
      V<T> dec = g0 * step[0] + g1 * step[1] + g2 * step[2] + g3 * step[3];
      V<T> val = gain + gain + dec;
      bool again = false;
      for (int l = 0; l < L; ++l) again |= (dec[l] > TOL) || !(dec[l] == dec[l]);

      // ---- rare: full Newton iterations until the decrement is small ----
      for (int it = 0; again && it < 30; ++it) {
        for (int j = 0; j < 4; ++j) beta[j] += step[j];
        V<T> gn = zero;
        g0 = g1 = g2 = g3 = zero;
        V<T> a00 = zero, a01 = zero, a11 = zero, a02 = zero, a12 = zero, a22 = zero, a03 = zero, a13 = zero,
             a23 = zero;
        for (int i = 0; i < n; ++i) {
          const V<T> c = load<T>(C + size_t(i) * L), s = load<T>(S + size_t(i) * L);
          const V<T> zz = splat<T>(z[i]), m0 = splat<T>(q.mu0[i]);
          const V<T> d = beta[0] + beta[1] * zz + beta[2] * c + beta[3] * s;
          const V<T> dm = m0 * vexpm1<T>(d);
          const V<T> m = m0 + dm;
          const V<T> r = splat<T>(q.r0[i]) - dm;
          gn += splat<T>(q.y[i]) * d - dm;
          g0 += r; g1 += r * zz; g2 += r * c; g3 += r * s;
          const V<T> mc = m * c, ms = m * s, mz = m * zz;
          a00 += m; a01 += mz; a11 += mz * zz; a02 += mc; a12 += mc * zz; a22 += mc * c;
          a03 += ms; a13 += ms * zz; a23 += mc * s;
        }
        V<T> A[10] = {a00, a01, a11, a02, a12, a22, a03, a13, a23, a00 - a22};
        V<T> gg2[4] = {g0, g1, g2, g3};
        Chol<T> cn;
        cn.factor(A);
        cn.solve(gg2, step);
        dec = g0 * step[0] + g1 * step[1] + g2 * step[2] + g3 * step[3];
        val = gn + gn + dec;
        again = false;
        for (int l = 0; l < L; ++l) again |= (dec[l] > TOL) || !(dec[l] == dec[l]);
      }

      const int k0 = blk * L;
      for (int l = 0; l < L && k0 + l < K; ++l) {
        const double v = double(val[l]);
        if (v > max_out[t] || !(v == v)) { max_out[t] = v; arg_out[t] = k0 + l; }
        if (k0 + l == fixed_idx) fixed_out[t] = v;
        if (curve_out) curve_out[size_t(t) * K + k0 + l] = v;
      }
    }
  }
}

}  // namespace

extern "C" {

void* ctx_new(int n, const double* ell, const double* kgrid, int K) {
  Ctx* c = new Ctx;
  c->n = n; c->K = K;
  c->nblk_f = (K + 15) / 16; c->nblk_d = (K + 7) / 8;
  double mean = 0, var = 0;
  for (int i = 0; i < n; ++i) mean += ell[i];
  mean /= n;
  for (int i = 0; i < n; ++i) var += (ell[i] - mean) * (ell[i] - mean);
  const double sd = std::sqrt(var / n);
  c->z.resize(n);
  for (int i = 0; i < n; ++i) c->z[i] = (ell[i] - mean) / sd;
  build_table<float>(ell, kgrid, n, K, c->nblk_f, c->cf, c->sf);
  build_table<double>(ell, kgrid, n, K, c->nblk_d, c->cd, c->sd);
  return c;
}

void ctx_free(void* p) { delete static_cast<Ctx*>(p); }

// Y: [ntr][n] counts. B: baseline, [n] with b_stride = 0 or [ntr][n] with b_stride = n.
// curve_out may be null. use_double selects the float64 build of the same kernel.
void scan_batch(void* p, int ntr, const double* Y, const double* B, int b_stride, int fixed_idx, int use_double,
                double* max_out, int32_t* arg_out, double* fixed_out, double* curve_out) {
  const Ctx& c = *static_cast<Ctx*>(p);
  if (use_double)
    scan_impl<double>(c, c.cd.data(), c.sd.data(), c.nblk_d, ntr, Y, B, b_stride, fixed_idx, max_out, arg_out,
                      fixed_out, curve_out);
  else
    scan_impl<float>(c, c.cf.data(), c.sf.data(), c.nblk_f, ntr, Y, B, b_stride, fixed_idx, max_out, arg_out,
                     fixed_out, curve_out);
}
}
