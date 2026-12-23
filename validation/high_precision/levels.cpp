// Histogram in ln(wavenumber) of every line after its two levels are shifted.
// g++ -O3 -march=native -ffast-math -fPIC -shared levels.cpp -o build/liblevels.so -lmvec -lm
#include <cmath>
#include <cstdint>
#include <vector>

extern "C" void level_counts(int T, int lines, int terms, int bins, const double* x, const int32_t* lo, const int32_t* up,
                             const double* shift, double lmin, double lmax, double* out) {
  std::vector<double> l(lines);
  const double f = bins / (lmax - lmin);
  for (int t = 0; t < T; ++t) {
    const double* s = shift + size_t(t) * terms;
    double* o = out + size_t(t) * bins;
#pragma GCC ivdep
    for (int i = 0; i < lines; ++i) l[i] = (std::log(std::fabs(x[i] + s[up[i]] - s[lo[i]]) + 1e-9) - lmin) * f;
    for (int b = 0; b < bins; ++b) o[b] = 0;
    for (int i = 0; i < lines; ++i) {
      // a line exactly on the upper edge belongs to the last bin, as in numpy.histogram
      if (l[i] >= -1e-9 && l[i] <= bins + 1e-9) {
        int b = int(l[i]);
        o[b < 0 ? 0 : b >= bins ? bins - 1 : b] += 1;
      }
    }
  }
}

// Rate of each bin for a log-Gaussian field with exponential covariance, from standard normals e [T, cells].
extern "C" void cox_rates(int T, int cells, int bins, const double* e, const double* envelope, double rho, double s, double* out) {
  const double q = s * std::sqrt(1 - rho * rho), h = 0.5 * s * s;
  const int w = cells / bins;
  std::vector<double> f(cells);
  for (int t = 0; t < T; ++t) {
    const double* z = e + size_t(t) * cells;
    double v = f[0] = s * z[0];
    for (int i = 1; i < cells; ++i) f[i] = v = rho * v + q * z[i];
#pragma GCC ivdep
    for (int i = 0; i < cells; ++i) f[i] = std::exp(f[i] - h) * envelope[i];
    for (int b = 0; b < bins; ++b) {
      double a = 0;
      for (int i = 0; i < w; ++i) a += f[b * w + i];
      out[size_t(t) * bins + b] = a;
    }
  }
}
