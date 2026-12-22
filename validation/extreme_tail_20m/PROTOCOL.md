# Frozen protocol: Fe II 20,000,000-trial extreme-tail validation

This file is committed before the extended run and before any alternative-null
run. It is not edited afterwards; deviations are recorded in `REPORT.md`.

## What was already known when this was written

This protocol is **not blind**. Before writing it, the author had seen the
5,000-null results, the observed scan curves at 120/160/200 bins, the base-model
and harmonic-model dispersion (Pearson chi-square/dof about 4.7-10.8 and
3.3-7.5), and the residual autocorrelation (lag 1 about 0.43-0.56). The
alternative nulls below were chosen in response to that overdispersion. None of
them had been run.

## Frozen baseline (no retuning)

| Item | Value |
|---|---|
| Dataset | `data/Fe_lines.csv`, `sp_num == 2`, source column `wn(cm-1)`, 9,447 unique wavenumbers |
| Coordinate | `ell = ln(wavenumber / cm^-1)` |
| Histogram | uniform in `ell` over [min, max] of the cleaned lines; 120, 160, 200 bins |
| Smooth baseline | Gaussian filter, sigma = 6 bins, `mode="nearest"`, floored at 1e-12 |
| Null/alternative model | Poisson log-linear, offset = baseline, degree-1 drift; alternative adds cos(k ell), sin(k ell) |
| Frequency grid | `linspace(0.5, 80, 2500)` |
| Statistic | `max_k [D(base) - D(harmonic)]` |
| Reference frequency | k = 31.3265306122449 |
| Primary resolution | 160 bins (scanner default and CI setting); 120 and 200 are the declared stability ladder |
| Observed values | taken from the unchanged canonical scanner `scripts/nist_wct_log_spectral_scan_FIXED.py` |

## Primary null (N = 20,000,000)

The canonical parametric Poisson bootstrap: counts in bin i at resolution b are
Poisson(mu0_b[i]), with mu0_b the fitted base model on the observed data, and the
baseline held fixed. Every realization refits the base model and repeats the
whole 2,500-point scan.

**Dependence between resolutions.** Each realization is one synthetic point
process, read at all three resolutions. The three partitions are refined into
their common atoms; in each atom the three intensities are sorted and the counts
are built from shared independent Poisson layers. Each resolution's marginal law
is exactly the canonical one, and the three share points. The three results are
never combined as independent experiments.

**Stopping rule.** Exactly 20,000,000 realizations. No early stopping and no
extension based on the result.

**RNG.** `PCG64DXSM(SeedSequence(entropy=20261222, spawn_key=(stream, batch)))`,
one stream per batch, so results do not depend on worker count or restarts.

**Exceedance.** `max_k ΔD_null >= ΔD_obs` at the same resolution. Any accelerated
value within 1.0 of the threshold is recomputed with the canonical float64 code.

## Reported quantities

* Exceedance count r per resolution, for any-of-three and for all-three.
* p = (r+1)/(N+1); one-sided Clopper-Pearson upper bounds at 95% and 99% (the
  upper ends of the two-sided intervals are listed too); sigma = Phi^-1(1-p).
* **Conditional**: fixed k and fixed resolution. **Scan-adjusted**: max over k.
  **Selection-adjusted**: also over the three resolutions (any-of-three against
  each resolution's own observed value, and the stricter any-of-three against the
  smallest observed value), then a Bonferroni factor for the documented
  historical choices: 10 datasets x 10 bin counts x 4 baseline sigmas x 3 drift
  degrees = 1,200. This is a bound on documented choices only.

## Alternative nulls (audit; none replaces the primary)

All use the same scan and statistic. "Refit" means the Gaussian baseline is
re-estimated from each synthetic dataset, as it is for the real data. Seed as
above with a distinct stream id. N = 1,000,000 unless stated.

1. `resmooth`: Poisson from mu0, refit. (Baseline-smoothing uncertainty.)
2. `nb_h0` / `nb_h1`: independent gamma-Poisson bins with variance phi*mu, phi =
   Pearson dispersion of the base model (`h0`, includes any signal) or of the
   harmonic model at the observed peak (`h1`, signal removed). Fixed baseline.
3. `lgcp`: log-Gaussian Cox process, exponential covariance; its variance and
   correlation length are fitted by least squares to the harmonic-model excess
   dispersion at the three resolutions. Joint across resolutions. Refit.
4. `multiplet`: lines grouped by (conf_i, term_i, conf_k, term_k); each
   multiplet keeps its internal spacing and is displaced by N(0, h^2) in ell,
   h = 6 bins at 160-bin resolution. Reflected at the range ends. Refit.
5. `level_<d>`: Ritz structure preserved. Each (configuration, term) energy is
   shifted by N(0, d^2) cm^-1 and every observed transition recomputed as
   E_upper - E_lower; lines outside the observed range are dropped. Refit.
   d = 500, 1000, 2000, 4000.
6. `complete_L<L>_s<s>`: catalog-completeness field. Poisson intensity multiplied
   by exp(g - s^2/2), g an Ornstein-Uhlenbeck process in ell with correlation
   length L in {0.05, 0.1, 0.2} and s.d. s in {0.1, 0.2, 0.3}. Refit.
   N = 100,000 each.

## Sensitivity of the observed statistic (reported, never used to replace it)

* Baseline: sigma in {3,4,5,6,7,8,10,12} bins; sigma fixed in ell units;
  polynomial log-envelope baselines of degree 3-8. Each with a Poisson null of
  N = 100,000.
* Completeness cuts: drop the weakest 10/25/50% of lines with a numeric
  intensity; dominant reference only; all other references; Ritz and observed
  wavelength columns.
* Frequency-local noise calibration: scale s = median ΔD / (2 ln 2) over
  k in [20, 45] and over k >= 8, excluding |k - 31.33| < 2.9; p per frequency
  exp(-ΔD_obs / (2 s)), i.e. ΔD ~ s * chi2_2, then multiplied by the number
  of independent frequencies 79.5 * delta_ell / (2 pi), about 27.
