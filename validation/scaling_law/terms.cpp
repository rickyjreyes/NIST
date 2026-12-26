// Slater-Condon matrices of open shells in a determinant basis (m_l, m_s), one value of M at a time.
// g++ -O3 -march=native -fPIC -shared terms.cpp -o build/libterms.so
#include <cmath>
#include <cstdint>
#include <cstring>
#include <unordered_map>
#include <vector>
typedef uint64_t u64;

static double fct(int n) { double r = 1; for (int i = 2; i <= n; ++i) r *= i; return r; }

// Wigner 3j symbol, integer arguments
static double threej(int a, int b, int c, int A, int B, int C) {
  if (A + B + C || std::abs(A) > a || std::abs(B) > b || std::abs(C) > c || c > a + b || c < std::abs(a - b)) return 0;
  double p = std::sqrt(fct(a + b - c) * fct(a - b + c) * fct(-a + b + c) / fct(a + b + c + 1) * fct(a + A) * fct(a - A) * fct(b + B) * fct(b - B) * fct(c + C) * fct(c - C)), s = 0;
  for (int t = 0; t <= a + b + c; ++t) {
    int x[5] = {c - b + t + A, c - a + t - B, a + b - c - t, a - t - A, b - t + B};
    bool ok = true;
    for (int v : x) ok = ok && v >= 0;
    if (ok) s += (t % 2 ? -1 : 1) / (fct(t) * fct(x[0]) * fct(x[1]) * fct(x[2]) * fct(x[3]) * fct(x[4]));
  }
  return ((a - b - C) % 2 ? -1 : 1) * p * s;
}

// c^k(l m, l' m')
static double gaunt(int k, int l, int m, int lp, int mp) {
  return (m % 2 ? -1 : 1) * std::sqrt((2 * l + 1.) * (2 * lp + 1.)) * threej(l, k, lp, 0, 0, 0) * threej(l, k, lp, -m, m - mp, mp);
}

static inline int below(u64 d, int i) { return __builtin_popcountll(d & ((u64(1) << i) - 1)); }

extern "C" {

// all determinants with 2M = M2 (or all if M2 > 900); returns their number
int determinants(int nso, const int* sh, const int* ml, const int* ms, int nsh, int ncfg, const int* occ, int M2, int maxn, u64* dets, int* cfg) {
  int n = 0;
  for (int c = 0; c < ncfg; ++c) {
    std::vector<std::vector<std::pair<u64, int>>> per(nsh);
    for (int s = 0; s < nsh; ++s) {
      std::vector<int> so;
      for (int i = 0; i < nso; ++i) if (sh[i] == s) so.push_back(i);
      for (u64 b = 0; b < (u64(1) << so.size()); ++b) if (__builtin_popcountll(b) == occ[c * nsh + s]) {
        u64 d = 0; int m = 0;
        for (size_t j = 0; j < so.size(); ++j) if (b >> j & 1) { d |= u64(1) << so[j]; m += 2 * ml[so[j]] + ms[so[j]]; }
        per[s].push_back({d, m});
      }
    }
    std::vector<std::pair<u64, int>> cur{{0, 0}};
    for (int s = 0; s < nsh; ++s) {
      std::vector<std::pair<u64, int>> nxt;
      nxt.reserve(cur.size() * per[s].size());
      for (auto& a : cur) for (auto& b : per[s]) nxt.push_back({a.first | b.first, a.second + b.second});
      cur.swap(nxt);
    }
    for (auto& a : cur) if (M2 > 900 || a.second == M2) {
      if (n < maxn) { dets[n] = a.first; cfg[n] = c; }
      ++n;
    }
  }
  return n;
}

// R[ci][cj][sa][sb][sc][sd][k], zeta[c][s]; direct F0 must be zero in R. diagonal_only: only the diagonal (for the average of a configuration)
void hamiltonian(int nso, const int* sh, const int* l, const int* ml, const int* ms, int nsh, int ncfg, int nk, const double* R, const double* zeta, int n, const u64* dets, const int* cfg, int diagonal_only, double* H) {
  std::unordered_map<u64, int> at;
  for (int i = 0; i < n; ++i) at[dets[i]] = i;
  const size_t N = nso;
  // angular factors c^k(a, c)
  std::vector<double> ck(nk * N * N);
  for (int k = 0; k < nk; ++k) for (size_t a = 0; a < N; ++a) for (size_t c = 0; c < N; ++c)
    ck[(k * N + a) * N + c] = ms[a] == ms[c] ? gaunt(k, l[a], ml[a], l[c], ml[c]) : 0;
  std::vector<std::vector<double>> G(ncfg * ncfg);
  auto table = [&](int ci, int cj) -> const std::vector<double>& {
    auto& g = G[ci * ncfg + cj];
    if (g.empty()) {
      g.assign(N * N * N * N, 0);
      const double* r = R + size_t(ci * ncfg + cj) * nsh * nsh * nsh * nsh * nk;
      for (size_t a = 0; a < N; ++a) for (size_t b = 0; b < N; ++b) for (size_t c = 0; c < N; ++c) if (ms[a] == ms[c]) for (size_t d = 0; d < N; ++d)
        if (ms[b] == ms[d] && ml[a] + ml[b] == ml[c] + ml[d]) {
          double s = 0;
          const double* q = r + size_t(((sh[a] * nsh + sh[b]) * nsh + sh[c]) * nsh + sh[d]) * nk;
          for (int k = 0; k < nk; ++k) if (q[k] != 0) s += ck[(k * N + a) * N + c] * ck[(k * N + d) * N + b] * q[k];
          g[((a * N + b) * N + c) * N + d] = s;
        }
    }
    return g;
  };
  for (int j = 0; j < n; ++j) {
    const u64 D = dets[j];
    const int cj = cfg[j];
    std::vector<int> oc;
    for (int i = 0; i < nso; ++i) if (D >> i & 1) oc.push_back(i);
    auto add = [&](u64 Dp, double v) {
      if (diagonal_only) { if (Dp == D) H[j] += v; return; }
      auto it = at.find(Dp);
      if (it != at.end()) H[size_t(it->second) * n + j] += v;
    };
    for (size_t p = 0; p < oc.size(); ++p) for (size_t q = p + 1; q < oc.size(); ++q) {
      const int c = oc[p], d = oc[q];
      const u64 E = D & ~(u64(1) << c) & ~(u64(1) << d);
      const int s1 = below(D, c) + below(D & ~(u64(1) << c), d);
      const int mt = ml[c] + ml[d], st = ms[c] + ms[d];
      for (int a = 0; a < nso; ++a) if (!(E >> a & 1)) for (int b = a + 1; b < nso; ++b) if (!(E >> b & 1) && ml[a] + ml[b] == mt && ms[a] + ms[b] == st) {
        const u64 Dp = E | u64(1) << a | u64(1) << b;
        if (diagonal_only && Dp != D) continue;
        int ci = cj;
        if (!diagonal_only) { auto it = at.find(Dp); if (it == at.end()) continue; ci = cfg[it->second]; }
        const auto& g = table(ci, cj);
        const double v = g[((size_t(a) * N + b) * N + c) * N + d] - g[((size_t(a) * N + b) * N + d) * N + c];
        if (v == 0) continue;
        const int s2 = below(Dp, a) + below(Dp & ~(u64(1) << a), b);
        add(Dp, ((s1 + s2) % 2 ? -1 : 1) * v);
      }
    }
    for (int c : oc) {
      const double z = zeta[cj * nsh + sh[c]];
      if (z == 0) continue;
      add(D, z * ml[c] * ms[c] * .5);
      if (diagonal_only) continue;
      for (int a = 0; a < nso; ++a) if (sh[a] == sh[c] && ms[a] == -ms[c] && 2 * ml[a] + ms[a] == 2 * ml[c] + ms[c] && !(D >> a & 1)) {
        const u64 E = D & ~(u64(1) << c), Dp = E | u64(1) << a;
        const int m = ms[c] > 0 ? ml[c] : ml[a];  // l+ from m to m+1 goes with s-
        add(Dp, ((below(D, c) + below(Dp, a)) % 2 ? -1 : 1) * .5 * z * std::sqrt(double((l[c] - m) * (l[c] + m + 1))));
      }
    }
  }
}

// one-body operators. kind 0: dipole component q (reduced radial integrals r[ci][cj][sa][sb]); kind 1: J+. T [n1, n2] = <D1| op |D2>
void onebody(int kind, int q, int nso, const int* sh, const int* l, const int* ml, const int* ms, int nsh, int ncfg1, int ncfg2, const double* r, int n1, const u64* d1, const int* c1, int n2, const u64* d2, const int* c2, double* T) {
  std::unordered_map<u64, int> at;
  for (int i = 0; i < n1; ++i) at[d1[i]] = i;
  std::memset(T, 0, sizeof(double) * size_t(n1) * n2);
  std::vector<double> A(nso * nso, 0);
  for (int a = 0; a < nso; ++a) for (int b = 0; b < nso; ++b) {
    if (kind == 0 && ms[a] == ms[b] && ml[a] - ml[b] == q) A[a * nso + b] = gaunt(1, l[a], ml[a], l[b], ml[b]);
    if (kind == 1 && sh[a] == sh[b]) {
      if (ms[a] == ms[b] && ml[a] == ml[b] + 1) A[a * nso + b] = std::sqrt(double((l[b] - ml[b]) * (l[b] + ml[b] + 1)));
      if (ml[a] == ml[b] && ms[a] == 1 && ms[b] == -1) A[a * nso + b] = 1;
    }
  }
  for (int j = 0; j < n2; ++j) for (int b = 0; b < nso; ++b) if (d2[j] >> b & 1) {
    const u64 E = d2[j] & ~(u64(1) << b);
    for (int a = 0; a < nso; ++a) if (A[a * nso + b] != 0 && !(E >> a & 1)) {
      const u64 Dp = E | u64(1) << a;
      auto it = at.find(Dp);
      if (it == at.end()) continue;
      const double w = kind ? 1 : r[((size_t(c1[it->second]) * ncfg2 + c2[j]) * nsh + sh[a]) * nsh + sh[b]];
      T[size_t(it->second) * n2 + j] += ((below(d2[j], b) + below(Dp, a)) % 2 ? -1 : 1) * A[a * nso + b] * w;
    }
  }
}
}
