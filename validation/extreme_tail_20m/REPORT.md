# Fe II log-periodic scan: 20,000,000-trial extreme-tail validation

## Bottom line

1. **The frozen Poisson null is rejected.** 0 of 20,000,000 null scans reached the
   observed statistic at 120, 160 or 200 bins: p = 5.0e-8 (5.327σ), with a one-sided
   95% upper bound of 1.50e-7 (5.124σ). This is conditional on that null.
2. **That null does not describe the data**, with or without the harmonic. The counts
   have 4.3 times the Poisson variance after the harmonic is fitted and residual
   autocorrelation of 0.52 (160 bins). The same null is also "rejected" by other,
   separate peaks (k ≈ 9.8, 17.4, 22.0, 35.4, 48.3 at 160 bins).
3. **Under the two nulls that reproduce the data's other properties, the scan maximum
   is not extreme.** 160 bins, scan-adjusted: log-Gaussian Cox process p = 0.056
   (1.59σ); strongest catalogue-completeness field p = 0.0049 (2.58σ). Any of the
   three binnings: p = 0.16 (1.01σ) and p = 0.027 (1.93σ).
4. **This is not evidence that the harmonic is absent.** Those two nulls have little
   power: an injected harmonic of the observed size passes their 99.9% fixed-frequency
   threshold only 24% and 55% of the time.
5. **No physical signal is identified.** Rejecting a Poisson model shows the spectrum
   is not independent Poisson counts around a smooth envelope. It does not show that
   the excess structure is periodic in ln(wavenumber), that k = 31.33 is special, or
   that any particular mechanism produces it.

## 1. What was run

[`PROTOCOL.md`](PROTOCOL.md) was committed (`bbc7e46`) before the extended run and has
not been edited. It is **not blind**: the 5,000-null results, the observed scan curves
and the overdispersion were already known.

| Item | Frozen value |
|---|---|
| Data | `data/Fe_lines.csv`, Fe II, 9,447 unique wavenumbers, sha256 `2303acc19fcfa13b611de521a316321db9f935e69a91bba52e7f1d047f997330` |
| Coordinate, bins | ln(wavenumber); 120, **160 (primary)**, 200 |
| Baseline, drift | Gaussian σ = 6 bins; degree 1 |
| Frequency grid, statistic | 2,500 points on [0.5, 80]; max over k of the deviance improvement ΔD |
| Reference frequency | k = 31.3265306122449 |
| Observed ΔD | 355.744 (120), 315.728 (160), 259.179 (200) |

The canonical scanner `scripts/nist_wct_log_spectral_scan_FIXED.py` was not modified.

**Engine.** A float32 AVX-512 C++ kernel ([`kernel/scan_kernel.cpp`](kernel/scan_kernel.cpp))
with Newton fitting, about 4,100 complete trials per second (all three binnings, full
2,500-point scan each) on 4 vCPUs of an Intel Xeon at 2.10 GHz. No GPU was available.

**Dependence between binnings.** Each primary realization is one synthetic point
process read at all three resolutions, so the three results are not independent
experiments. Their null scan maxima have correlations 0.77 (120/160), 0.74 (120/200)
and 0.84 (160/200).

**Seeds.** `PCG64DXSM(SeedSequence(entropy=20261222, spawn_key=(stream, batch)))`.
Streams: 1 primary, 7 parity, 50 LGCP fit, 99 benchmark, 100–117 alternative nulls,
300+ sensitivity baselines, 600 adequacy, 700/800/900 injection. Canonical reruns use
the scanner's seed 20260517.

## 2. Reproduction, parity and integrity

- **Canonical reproduction.** ΔD and best k match the committed values at all three
  resolutions. Fresh 5,000-null CPU runs give 0/5,000 each (p = 0.0002); their null
  distributions are compatible with the committed CuPy runs (two-sample KS p = 0.85,
  0.08, 0.47). See `reproduction/`.
- **Kernel against canonical float64 code** (`artifacts/parity.json`): worst difference
  in scan maximum 3.4e-4, in any point of a curve 1.5e-3. One best-k mismatch in 723
  comparisons was an exact near-tie (canonical values differ by 6.4e-7).
- **GPU against CPU.** The committed CuPy 13.4.1 observed scan curves agree with CPU
  curves to 6.8e-13 over all 2,500 frequencies. This checks the earlier GPU artifacts,
  not a GPU run of this kernel.
- **Joint generator.** The canonical 5,000-null samples fit the 20M null histograms
  (chi-square p = 0.996, 0.85, 0.86; `artifacts/marginal_consistency.csv`).
- **Primary-run integrity** (`artifacts/verify_run_kernel.json`): batches 0–3999 each
  present once; trial count exactly 20,000,000; histograms hold all trials;
  three mid-run committed checkpoints are exact prefixes of the final ledger.
- **Deterministic regeneration.** 40 of 40 sampled primary batches reproduce their
  checksums. The 30 largest null maxima recomputed with the canonical code differ by
  at most 1.5e-5. Interrupted-and-resumed and 1-worker-versus-3-worker test runs are
  identical. Two alternative nulls rerun with 3 workers instead of 4 gave identical
  counts and histograms.
- Combined batch checksum:
  `3454f265ec38547a82b49a08015298ff4117579c1447cfbb2584264c9f3f7d69`.
- Tests: 19 passed (12 existing, 7 new in `tests/test_extreme_tail.py`).

## 3. Primary result

N = 20,000,000. No early stopping and no extension.

| Quantity (each of 120, 160, 200 bins gives the same) | Exceedances | p = (r+1)/(N+1) | σ | 95% upper bound (σ) | 99% upper bound (σ) |
|---|---|---|---|---|---|
| Conditional: fixed k and fixed binning | 0 | 5.0e-8 | 5.327 | 1.498e-7 (5.124) | 2.303e-7 (5.042) |
| Scan-adjusted: max over k | 0 | 5.0e-8 | 5.327 | 1.498e-7 (5.124) | 2.303e-7 (5.042) |
| Any of the three binnings (also: all three) | 0 | 5.0e-8 | 5.327 | 1.498e-7 (5.124) | 2.303e-7 (5.042) |
| Also × 1,200 for documented historical choices | – | 6.0e-5 | **3.846** | 1.80e-4 (3.568) | 2.76e-4 (3.454) |

Bounds are exact one-sided Clopper–Pearson; two-sided interval ends are in
`artifacts/primary_significance.csv`. The zero counts make the conditional and
scan-adjusted rows identical: N, not the data, sets the value.

| | 120 bins | 160 bins | 200 bins |
|---|---|---|---|
| Observed ΔD | 355.7 | 315.7 | 259.2 |
| Null median / 99% / 99.9999% | 9.0 / 18.25 / 38.0 | 9.0 / 18.25 / 38.0 | 8.75 / 18.25 / 37.75 |
| Largest of 20M nulls | 49.6 | 45.8 | 47.6 |

**Selection.** The requested targets (5.327σ, 5.123σ bound) are met for this null
before historical selection and are **not** met after it. The 1,200 factor (10 datasets
× 10 bin counts × 4 baseline widths × 3 drift degrees) covers documented choices only;
a factor of only 1.9 would already bring the nominal value below 5σ, 211 below 4σ.

An exponential extrapolation of the null tail (`primary_results.json`,
`tail_extrapolation_exploratory`) gives log10 p of −72, −62, −51. It is exploratory,
assumes the rejected Poisson law, and is not a result of this validation.

## 4. What the Poisson rejection means

Under the primary null the observed scan exceeds the largest of 20,000,000 maxima at
seven separate peaks at 120 bins, six at 160 and four at 200:

| Bins | Peaks above the largest null maximum: k (ΔD) |
|---|---|
| 120 | 9.7 (257), 14.4 (115), 17.4 (126), 22.0 (163), **31.3 (356)**, 35.4 (52), 48.3 (70) |
| 160 | 9.8 (116), 17.4 (75), 22.0 (114), **31.3 (316)**, 35.4 (48), 48.3 (69) |
| 200 | 9.9 (58), 21.9 (75), **31.3 (259)**, 48.3 (79) |

At 160 bins 27% of the whole frequency grid lies above that level. A test that is
passed this easily at many frequencies is measuring a departure from the noise model.
k = 31.33 is the tallest peak under the frozen settings; the Poisson p-value does not
establish that it is a periodicity.

## 5. Alternative nulls

All use the same scan and statistic. Definitions are in `PROTOCOL.md`. N = 1,000,000,
or 100,000 for the completeness grid. `frozen_poisson` is the primary.

- `resmooth`: Poisson with the baseline re-estimated from each dataset.
- `nb_h0`, `nb_h1`: negative-binomial bins, dispersion from the fit without / with the harmonic.
- `lgcp`: log-Gaussian Cox process, correlated intensity (fitted s = 0.40, length 0.07 in ln wavenumber).
- `multiplet`: whole multiplets displaced together.
- `level_<d>`: energy levels perturbed by d cm⁻¹ and transitions recomputed.
- `complete_L<L>_s<s>`: smooth random catalogue-completeness field.

### 5.1 Scan-adjusted significance, per binning

Each cell: **exceedances · p · σ (σ from the 95% upper bound on p)**. Adequacy is
explained in section 6. A zero count shows only the resolution of N (4.75σ at 1M,
4.26σ at 0.1M), not a measured significance.

| Null | N | Adequacy | 120 bins | 160 bins (primary) | 200 bins |
|---|---|---|---|---|---|
| `frozen_poisson` | 20M | 5/33 | 0 · 5.0e-08 · 5.33σ (5.12σ) | 0 · 5.0e-08 · 5.33σ (5.12σ) | 0 · 5.0e-08 · 5.33σ (5.12σ) |
| `resmooth` | 1M | 10/33 | 0 · 1.0e-06 · 4.75σ (4.53σ) | 0 · 1.0e-06 · 4.75σ (4.53σ) | 0 · 1.0e-06 · 4.75σ (4.53σ) |
| `nb_h0` | 1M | 14/33 | 10 · 1.1e-05 · 4.24σ (4.15σ) | 0 · 1.0e-06 · 4.75σ (4.53σ) | 0 · 1.0e-06 · 4.75σ (4.53σ) |
| `nb_h1` | 1M | 13/33 | 0 · 1.0e-06 · 4.75σ (4.53σ) | 0 · 1.0e-06 · 4.75σ (4.53σ) | 0 · 1.0e-06 · 4.75σ (4.53σ) |
| `lgcp` | 1M | 33/33 | 150,391 · 0.15 · 1.03σ (1.03σ) | 55,537 · 0.056 · 1.59σ (1.59σ) | 36,298 · 0.036 · 1.80σ (1.79σ) |
| `multiplet` | 1M | 12/33 | 0 · 1.0e-06 · 4.75σ (4.53σ) | 0 · 1.0e-06 · 4.75σ (4.53σ) | 0 · 1.0e-06 · 4.75σ (4.53σ) |
| `level_500` | 1M | 15/33 | 0 · 1.0e-06 · 4.75σ (4.53σ) | 0 · 1.0e-06 · 4.75σ (4.53σ) | 0 · 1.0e-06 · 4.75σ (4.53σ) |
| `level_1000` | 1M | 12/33 | 0 · 1.0e-06 · 4.75σ (4.53σ) | 0 · 1.0e-06 · 4.75σ (4.53σ) | 0 · 1.0e-06 · 4.75σ (4.53σ) |
| `level_2000` | 1M | 9/33 | 0 · 1.0e-06 · 4.75σ (4.53σ) | 0 · 1.0e-06 · 4.75σ (4.53σ) | 0 · 1.0e-06 · 4.75σ (4.53σ) |
| `level_4000` | 1M | 5/33 | 0 · 1.0e-06 · 4.75σ (4.53σ) | 0 · 1.0e-06 · 4.75σ (4.53σ) | 0 · 1.0e-06 · 4.75σ (4.53σ) |
| `complete_L0.05_s0.1` | 0.1M | 12/33 | 0 · 1.0e-05 · 4.26σ (4.01σ) | 0 · 1.0e-05 · 4.26σ (4.01σ) | 0 · 1.0e-05 · 4.26σ (4.01σ) |
| `complete_L0.05_s0.2` | 0.1M | 22/33 | 39 · 4.0e-04 · 3.35σ (3.29σ) | 0 · 1.0e-05 · 4.26σ (4.01σ) | 0 · 1.0e-05 · 4.26σ (4.01σ) |
| `complete_L0.05_s0.3` | 0.1M | 30/33 | 2,645 · 0.026 · 1.94σ (1.92σ) | 489 · 0.0049 · 2.58σ (2.56σ) | 270 · 0.0027 · 2.78σ (2.75σ) |
| `complete_L0.1_s0.1` | 0.1M | 11/33 | 0 · 1.0e-05 · 4.26σ (4.01σ) | 0 · 1.0e-05 · 4.26σ (4.01σ) | 0 · 1.0e-05 · 4.26σ (4.01σ) |
| `complete_L0.1_s0.2` | 0.1M | 18/33 | 99 · 1.0e-03 · 3.09σ (3.04σ) | 0 · 1.0e-05 · 4.26σ (4.01σ) | 0 · 1.0e-05 · 4.26σ (4.01σ) |
| `complete_L0.1_s0.3` | 0.1M | 27/33 | 2,777 · 0.028 · 1.91σ (1.90σ) | 136 · 0.0014 · 3.00σ (2.95σ) | 36 · 3.7e-04 · 3.37σ (3.30σ) |
| `complete_L0.2_s0.1` | 0.1M | 11/33 | 0 · 1.0e-05 · 4.26σ (4.01σ) | 0 · 1.0e-05 · 4.26σ (4.01σ) | 0 · 1.0e-05 · 4.26σ (4.01σ) |
| `complete_L0.2_s0.2` | 0.1M | 14/33 | 61 · 6.2e-04 · 3.23σ (3.17σ) | 0 · 1.0e-05 · 4.26σ (4.01σ) | 0 · 1.0e-05 · 4.26σ (4.01σ) |
| `complete_L0.2_s0.3` | 0.1M | 23/33 | 1,673 · 0.017 · 2.13σ (2.11σ) | 16 · 1.7e-04 · 3.58σ (3.49σ) | 1 · 2.0e-05 · 4.11σ (3.90σ) |

### 5.2 Combined binnings, historical bound and fixed frequency

Fixed-k values condition on a frequency that was chosen from these data. They are not
a preregistered test. † Negative-binomial binnings are simulated independently, so
"any of 3" is not a joint statement for them.

| Null | Any of 3 resolutions | ×1200 historical bound | Fixed k, 120 bins | Fixed k, 160 bins | Fixed k, 200 bins |
|---|---|---|---|---|---|
| `frozen_poisson` | 0 · 5.0e-08 · 5.33σ (5.12σ) | p=6.0e-05 · 3.85σ | 0 · 5.0e-08 · 5.33σ (5.12σ) | 0 · 5.0e-08 · 5.33σ (5.12σ) | 0 · 5.0e-08 · 5.33σ (5.12σ) |
| `resmooth` | 0 · 1.0e-06 · 4.75σ (4.53σ) | p=0.0012 · 3.04σ | 0 · 1.0e-06 · 4.75σ (4.53σ) | 0 · 1.0e-06 · 4.75σ (4.53σ) | 0 · 1.0e-06 · 4.75σ (4.53σ) |
| `nb_h0` | 10 · 1.1e-05 · 4.24σ (4.15σ) † | p=0.013 · 2.22σ | 0 · 1.0e-06 · 4.75σ (4.53σ) | 0 · 1.0e-06 · 4.75σ (4.53σ) | 0 · 1.0e-06 · 4.75σ (4.53σ) |
| `nb_h1` | 0 · 1.0e-06 · 4.75σ (4.53σ) † | p=0.0012 · 3.04σ | 0 · 1.0e-06 · 4.75σ (4.53σ) | 0 · 1.0e-06 · 4.75σ (4.53σ) | 0 · 1.0e-06 · 4.75σ (4.53σ) |
| `lgcp` | 155,225 · 0.16 · 1.01σ (1.01σ) | p=1 · none | 5,031 · 0.005 · 2.57σ (2.57σ) | 5,513 · 0.0055 · 2.54σ (2.53σ) | 5,364 · 0.0054 · 2.55σ (2.54σ) |
| `multiplet` | 0 · 1.0e-06 · 4.75σ (4.53σ) | p=0.0012 · 3.04σ | 0 · 1.0e-06 · 4.75σ (4.53σ) | 0 · 1.0e-06 · 4.75σ (4.53σ) | 0 · 1.0e-06 · 4.75σ (4.53σ) |
| `level_500` | 0 · 1.0e-06 · 4.75σ (4.53σ) | p=0.0012 · 3.04σ | 0 · 1.0e-06 · 4.75σ (4.53σ) | 0 · 1.0e-06 · 4.75σ (4.53σ) | 0 · 1.0e-06 · 4.75σ (4.53σ) |
| `level_1000` | 0 · 1.0e-06 · 4.75σ (4.53σ) | p=0.0012 · 3.04σ | 0 · 1.0e-06 · 4.75σ (4.53σ) | 0 · 1.0e-06 · 4.75σ (4.53σ) | 0 · 1.0e-06 · 4.75σ (4.53σ) |
| `level_2000` | 0 · 1.0e-06 · 4.75σ (4.53σ) | p=0.0012 · 3.04σ | 0 · 1.0e-06 · 4.75σ (4.53σ) | 0 · 1.0e-06 · 4.75σ (4.53σ) | 0 · 1.0e-06 · 4.75σ (4.53σ) |
| `level_4000` | 0 · 1.0e-06 · 4.75σ (4.53σ) | p=0.0012 · 3.04σ | 0 · 1.0e-06 · 4.75σ (4.53σ) | 0 · 1.0e-06 · 4.75σ (4.53σ) | 0 · 1.0e-06 · 4.75σ (4.53σ) |
| `complete_L0.05_s0.1` | 0 · 1.0e-05 · 4.26σ (4.01σ) | p=0.012 · 2.26σ | 0 · 1.0e-05 · 4.26σ (4.01σ) | 0 · 1.0e-05 · 4.26σ (4.01σ) | 0 · 1.0e-05 · 4.26σ (4.01σ) |
| `complete_L0.05_s0.2` | 39 · 4.0e-04 · 3.35σ (3.29σ) | p=0.48 · 0.05σ | 0 · 1.0e-05 · 4.26σ (4.01σ) | 0 · 1.0e-05 · 4.26σ (4.01σ) | 0 · 1.0e-05 · 4.26σ (4.01σ) |
| `complete_L0.05_s0.3` | 2,708 · 0.027 · 1.93σ (1.91σ) | p=1 · none | 31 · 3.2e-04 · 3.41σ (3.34σ) | 31 · 3.2e-04 · 3.41σ (3.34σ) | 31 · 3.2e-04 · 3.41σ (3.34σ) |
| `complete_L0.1_s0.1` | 0 · 1.0e-05 · 4.26σ (4.01σ) | p=0.012 · 2.26σ | 0 · 1.0e-05 · 4.26σ (4.01σ) | 0 · 1.0e-05 · 4.26σ (4.01σ) | 0 · 1.0e-05 · 4.26σ (4.01σ) |
| `complete_L0.1_s0.2` | 99 · 1.0e-03 · 3.09σ (3.04σ) | p=1 · none | 0 · 1.0e-05 · 4.26σ (4.01σ) | 0 · 1.0e-05 · 4.26σ (4.01σ) | 0 · 1.0e-05 · 4.26σ (4.01σ) |
| `complete_L0.1_s0.3` | 2,778 · 0.028 · 1.91σ (1.90σ) | p=1 · none | 1 · 2.0e-05 · 4.11σ (3.90σ) | 1 · 2.0e-05 · 4.11σ (3.90σ) | 1 · 2.0e-05 · 4.11σ (3.90σ) |
| `complete_L0.2_s0.1` | 0 · 1.0e-05 · 4.26σ (4.01σ) | p=0.012 · 2.26σ | 0 · 1.0e-05 · 4.26σ (4.01σ) | 0 · 1.0e-05 · 4.26σ (4.01σ) | 0 · 1.0e-05 · 4.26σ (4.01σ) |
| `complete_L0.2_s0.2` | 61 · 6.2e-04 · 3.23σ (3.17σ) | p=0.74 · none | 0 · 1.0e-05 · 4.26σ (4.01σ) | 0 · 1.0e-05 · 4.26σ (4.01σ) | 0 · 1.0e-05 · 4.26σ (4.01σ) |
| `complete_L0.2_s0.3` | 1,673 · 0.017 · 2.13σ (2.11σ) | p=1 · none | 1 · 2.0e-05 · 4.11σ (3.90σ) | 1 · 2.0e-05 · 4.11σ (3.90σ) | 1 · 2.0e-05 · 4.11σ (3.90σ) |

The three fixed-k counts coincide in several completeness rows because one catalogue
is read at three binnings: ΔD(k_ref) divided by its observed value correlates above
0.99 between binnings.

All counts, p-values, σ and 95%/99% bounds: `artifacts/significance_by_null.csv`.
Full distributions: `artifacts/alt/`. Figure: `artifacts/fig_null_ranges.png`.

## 6. Are the alternative nulls adequate?

This check was **added after the protocol**. For each null, 500 datasets went through
the pipeline, and 11 statistics at each binning (33 in all) were compared with the
data. "Consistent" means the observed value lies in the central 95% of the simulated
ones. The frozen harmonic and its neighbourhood (|k − k_ref| < 2.9) are excluded from
the ΔD statistics. Each cell below: null median [95% range]; ✗ and bold mark failure.

| 160 bins | Observed | `frozen_poisson` | `nb_h1` | `multiplet` | `complete_L0.05_s0.3` | `lgcp` |
|---|---|---|---|---|---|---|
| line count | 9,447 | 9,455 [9,258, 9,637] | 9,435 [9,098, 9,817] | 9,447 [9,447, 9,447] | 9,422 [8,084, 10,874] | 9,254 [7,302, 11,908] |
| dispersion, base model | 6.43 | **1.00 [0.78, 1.24]** ✗ | **4.29 [3.34, 5.45]** ✗ | **1.94 [1.61, 2.38]** ✗ | **3.60 [2.53, 5.42]** ✗ | 4.64 [2.99, 7.39] |
| dispersion, harmonic model | 4.33 | **1.01 [0.78, 1.24]** ✗ | 4.30 [3.38, 5.45] | **1.91 [1.55, 2.34]** ✗ | 3.42 [2.37, 5.09] | 4.36 [2.86, 7.02] |
| residual ACF lag 1 | 0.52 | **-0.02 [-0.17, 0.12]** ✗ | **-0.02 [-0.18, 0.14]** ✗ | **0.29 [0.17, 0.43]** ✗ | 0.48 [0.33, 0.62] | 0.54 [0.36, 0.68] |
| residual ACF lag 2 | 0.25 | **-0.02 [-0.18, 0.13]** ✗ | **-0.02 [-0.17, 0.13]** ✗ | 0.17 [0.05, 0.30] | 0.24 [0.07, 0.40] | 0.27 [0.08, 0.45] |
| residual ACF lag 3 | 0.14 | **-0.02 [-0.16, 0.14]** ✗ | **-0.01 [-0.17, 0.13]** ✗ | 0.12 [-0.02, 0.26] | 0.09 [-0.09, 0.27] | 0.10 [-0.11, 0.29] |
| median ΔD, k 0.5–8 | 6.20 | **1.55 [0.13, 6.14]** ✗ | 6.56 [0.87, 26.9] | 4.58 [2.78, 7.89] | 5.76 [1.71, 13.9] | 6.67 [1.20, 23.1] |
| median ΔD, k 8–20 | 56.2 | **1.46 [0.41, 4.21]** ✗ | **6.15 [1.81, 16.6]** ✗ | **13.0 [5.27, 25.3]** ✗ | 25.1 [6.18, 94.4] | 32.1 [8.10, 166] |
| median ΔD, k 20–45 | 36.1 | **1.42 [0.54, 2.98]** ✗ | **6.02 [2.03, 13.9]** ✗ | **5.18 [1.75, 13.1]** ✗ | 20.0 [5.94, 67.3] | 30.7 [9.17, 121] |
| median ΔD, k 45–80 | 8.14 | **1.40 [0.61, 2.96]** ✗ | 5.97 [2.72, 12.2] | 3.49 [1.28, 8.36] | 8.83 [3.38, 27.2] | 12.3 [4.05, 40.4] |
| largest ΔD away from k_ref | 116 | **8.48 [4.72, 15.6]** ✗ | **37.4 [19.9, 71.1]** ✗ | **48.9 [35.9, 64.2]** ✗ | 93.0 [44.7, 229] | 136 [53.2, 388] |

- **Overdispersion.** Poisson is off by a factor of 6.4 in variance.
- **Correlation.** Independent-bin nulls (`frozen_poisson`, `nb_*`) cannot produce the
  autocorrelation, however their variance is set. Negative-binomial nulls therefore
  understate the low-frequency noise (median ΔD at k 8–45 about 6, observed 36–56).
- **Background fidelity** (`artifacts/fig_background_fidelity.png`). `lgcp` is
  consistent in 33/33 and `complete_L0.05_s0.3` in 30/33; next best
  `complete_L0.1_s0.3` (27/33).
- **Caveats on "adequate".** This is a descriptive screen, not a formal goodness-of-fit
  test; the statistics are correlated. The LGCP's two parameters were fitted to the
  harmonic-model dispersion, so those rows are not independent checks. Wide ranges pass
  easily: the LGCP's line count spans 7,302–11,908, far looser than a fixed catalogue.
  A better-constrained correlated model could give a different p-value in either
  direction.

## 7. Do the alternative nulls absorb the frozen harmonic?

Also added after the protocol, at the requester's direction. The frequency is fixed at
k_ref throughout (`injection.py`).

**Baseline transfer.** The fraction of an injected harmonic surviving baseline
re-estimation at σ = 6 bins is 0.99 (120), 0.95 (160), 0.86 (200). At σ = 3 it is
0.75, 0.55, 0.40; at σ = 12 about 1.00 (`artifacts/injection_transfer.csv`).

**Per null, 160 bins:**

| Null | Frozen harmonic retained | Extra injected harmonic retained | Fixed-k 99.9% threshold: original → harmonic removed | Scan exceedances of 20,000: original → removed | Power at amplitude 0.26 (fixed k / scan) |
|---|---|---|---|---|---|
| `frozen_poisson` | 0.1% | 0.2% | 13.4 → 13.5 | 0 → 0 | 1.00 / 1.00 |
| `resmooth` | 7.4% | 5.4% | 20.6 → 14.1 | 0 → 0 | 1.00 / 1.00 |
| `nb_h0` | 0.4% | 0.5% | 87.7 → 61.9 | 0 → 0 | 1.00 / 0.99 |
| `nb_h1` | 0.1% | 0.4% | 57.8 → 57.5 | 0 → 0 | 1.00 / 1.00 |
| `lgcp` | 7.8% | 5.2% | 446.5 → 466.3 | 1,117 → 1,119 | 0.24 / 0.05 |
| `multiplet` | 7.4% | 4.6% | 47.1 → 40.8 | 0 → 0 | 1.00 / 1.00 |
| `level_500` | 45.6% | 54.5% | 165.2 → 43.2 | 0 → 0 | 0.74 / 0.73 |
| `level_1000` | 22.0% | 28.5% | 92.5 → 52.8 | 0 → 0 | 0.99 / 0.94 |
| `level_2000` | 9.4% | 4.9% | 58.6 → 52.5 | 0 → 0 | 1.00 / 1.00 |
| `level_4000` | 5.2% | 0.1% | 49.1 → 49.2 | 0 → 0 | 1.00 / 1.00 |
| `complete_L0.05_s0.1` | 7.3% | 5.3% | 46.1 → 39.2 | 0 → 0 | 1.00 / 1.00 |
| `complete_L0.05_s0.2` | 7.2% | 5.1% | 122.6 → 108.3 | 0 → 0 | 0.98 / 0.89 |
| `complete_L0.05_s0.3` | 8.0% | 4.9% | 281.8 → 257.9 | 99 → 76 | 0.55 / 0.30 |
| `complete_L0.1_s0.1` | 7.5% | 5.1% | 36.8 → 30.8 | 0 → 0 | 1.00 / 1.00 |
| `complete_L0.1_s0.2` | 7.2% | 5.3% | 96.3 → 87.5 | 0 → 0 | 1.00 / 0.94 |
| `complete_L0.1_s0.3` | 7.1% | 5.4% | 207.7 → 181.4 | 31 → 32 | 0.78 / 0.39 |
| `complete_L0.2_s0.1` | 7.3% | 5.1% | 29.6 → 23.1 | 0 → 0 | 1.00 / 1.00 |
| `complete_L0.2_s0.2` | 7.1% | 5.2% | 58.9 → 51.5 | 0 → 0 | 1.00 / 0.99 |
| `complete_L0.2_s0.3` | 7.5% | 5.2% | 113.3 → 109.3 | 3 → 3 | 0.99 / 0.63 |

- `level_500` and `level_1000` **do absorb the signal** (46% and 22% retained). Their
  non-exceedance says little, and they should not be read as independent nulls.
- Most other refitting nulls retain about 5–10% of the amplitude; the fixed-baseline
  Poisson and negative-binomial nulls under 0.5%.
- **The two adequate nulls do not owe their result to absorption.** Rebuilt from data
  with the fitted harmonic divided out, the LGCP gives 1,119 scan exceedances of 20,000
  (before: 1,117) and the strongest completeness field 76 (before: 99).
- **Their power is low.** At the observed amplitude (0.26), detection above the 99.9%
  level is 24% at fixed k and 5% by scan under the LGCP, and 55% / 30% under the
  completeness field. A real harmonic of this size could easily go unnoticed against
  such backgrounds. Figure: `artifacts/fig_injection.png`.

## 8. Sensitivity of the observed statistic

None of these replaces the primary test.

### 8.1 Baseline

| Baseline | 120: ΔD at k_ref / best k | 160: ΔD at k_ref / best k | 200: ΔD at k_ref / best k |
|---|---|---|---|
| `gauss_bins_3` | 193 / 31.36 | 101 / 31.39 | 54 / 31.36 |
| `gauss_bins_4` | 288 / 31.36 | 192 / 31.36 | 120 / 31.36 |
| `gauss_bins_5` | 335 / 31.33 | 268 / 31.33 | 195 / 31.33 |
| `gauss_bins_6` | 356 / 31.33 | 316 / 31.33 | 259 / 31.33 |
| `gauss_bins_7` | 366 / 9.73 | 342 / 31.29 | 305 / 31.29 |
| `gauss_bins_8` | 372 / 9.69 | 355 / 31.29 | 334 / 31.29 |
| `gauss_bins_10` | 379 / 9.66 | 369 / 9.69 | 362 / 31.29 |
| `gauss_bins_12` | 382 / 9.66 | 376 / 9.66 | 374 / 9.69 |
| `gauss_ell_0.05` | 165 / 31.39 | 164 / 31.36 | 166 / 31.33 |
| `gauss_ell_0.065` | 255 / 31.36 | 255 / 31.33 | 259 / 31.33 |
| `gauss_ell_0.081` | 316 / 31.33 | 315 / 31.33 | 321 / 31.29 |
| `gauss_ell_0.108` | 355 / 31.33 | 355 / 31.29 | 362 / 31.29 |
| `gauss_ell_0.15` | 373 / 9.69 | 373 / 9.66 | 380 / 9.66 |
| `poly_3` | 472 / 9.60 | 470 / 9.60 | 476 / 9.60 |
| `poly_4` | 415 / 9.85 | 414 / 9.82 | 419 / 9.85 |
| `poly_5` | 307 / 7.75 | 304 / 7.75 | 308 / 7.75 |
| `poly_6` | 277 / 9.63 | 275 / 9.60 | 279 / 9.63 |
| `poly_7` | 257 / 11.00 | 253 / 11.00 | 258 / 10.97 |
| `poly_8` | 257 / 11.09 | 254 / 11.13 | 258 / 11.09 |

All 57 baseline × binning combinations have 0 of 100,000 Poisson exceedances. But
k = 31.33 is the best frequency only while the baseline is narrow. All three binnings
agree up to a Gaussian width of 0.108 in ln wavenumber (6 bins at 120); wider
Gaussians start to favour k ≈ 9.7, and every polynomial baseline favours k ≈ 7.8–11. ΔD at k_ref falls to 54 at the narrowest
setting. Figure: `artifacts/fig_sensitivity_baselines.png`.

### 8.2 Line subsets

| Subset | Lines | 120: ΔD at k_ref / best k | 160 | 200 |
|---|---|---|---|---|
| `all_lines` | 9,447 | 356 / 31.33 | 316 / 31.33 | 259 / 31.33 |
| `drop_weakest_10pct` | 8,580 | 369 / 31.33 | 329 / 31.33 | 268 / 31.33 |
| `drop_weakest_25pct` | 7,250 | 212 / 9.34 | 186 / 31.29 | 148 / 31.26 |
| `drop_weakest_50pct` | 5,053 | 129 / 8.99 | 108 / 23.56 | 86 / 23.60 |
| `dominant_reference_only` | 5,868 | 384 / 31.14 | 338 / 31.14 | 283 / 31.17 |
| `all_other_references` | 3,579 | 35 / 10.33 | 29 / 10.36 | 23 / 32.25 |
| `ritz_air_wavelength` | 9,858 | 389 / 31.33 | 346 / 31.33 | 283 / 31.33 |
| `observed_air_wavelength` | 8,994 | 354 / 31.33 | 315 / 31.33 | 259 / 31.33 |

**The peak is carried mainly by one reference's lines.** `L18349c139` supplies 5,868 of
9,447 lines (62%). The other 3,579 lines give ΔD(k_ref) of 35, 29, 23 and their best
peak is elsewhere. Dropping the weakest 25–50% of lines also moves the best peak at
some or all binnings. An effect of one source's selection or analysis is therefore a
live explanation that this study cannot exclude.

### 8.3 Frequency-local noise calibration

Treats ΔD near other frequencies as scaled chi-square noise (about 27 independent
frequencies). It is a heuristic.

| Noise window | Bins | Scale s | p, single frequency | p, scan-adjusted | σ |
|---|---|---|---|---|---|
| k 20–45 | 120 | 27.9 | 1.7e-03 | 0.047 | 1.68 |
| k ≥ 8 | 120 | 14.5 | 4.9e-06 | 1.3e-04 | 3.65 |
| k 20–45 | 160 | 26.0 | 2.3e-03 | 0.063 | 1.53 |
| k ≥ 8 | 160 | 11.5 | 1.1e-06 | 3.0e-05 | 4.01 |
| k 20–45 | 200 | 23.3 | 3.9e-03 | 0.11 | 1.25 |
| k ≥ 8 | 200 | 11.8 | 1.8e-05 | 4.8e-04 | 3.30 |

The answer depends strongly on which frequencies count as noise.

## 9. Deviations from the protocol

1. **Added diagnostics:** adequacy (section 6) and injection-recovery (section 7).
   Both came after the protocol; adequacy was prompted by a small smoke test.
2. **LGCP fit grid** was extended (correlation lengths 0.1–0.3 added) after the first
   fit hit the grid edge. The final minimum is interior.
3. **Near-threshold recheck.** The protocol says values within 1.0 of the threshold are
   recomputed with the canonical float64 code. The primary run had none. Alternative
   nulls rechecked them with the float64 *kernel* instead, and fixed-k values were
   rechecked only when the scan maximum was also near the threshold.
4. **Parity pass rule:** a best-k mismatch is accepted if the two canonical values
   differ by less than 1e-3 (one case, reported above).
5. **Kernel changed after the primary run** (commit `3333aff`, portability: the
   AVX-512 square root is now guarded). The run used kernel sha256
   `2f43e6ac…9bc9b7` (commit `754ed34`); re-checked batches are bit-identical with the
   new one. The checkpoint fingerprint includes the kernel hash, so `run_primary.py`
   will refuse to "resume" the finished checkpoint with the new kernel.
6. **Memory fix** in `sensitivity.py`/`etv.py` after a worker was killed for lack of
   memory. The stage was rerun from the start; already written tables came out
   unchanged.
7. `primary_run_log.txt` reports "1 vCPU" (`nproc` obeyed `OMP_NUM_THREADS`); the
   machine has 4 and 4 workers ran.

## 10. Outstanding limitations

- Not blind, and the frequency was found in the data it is tested on. Only new,
  independent data can test k = 31.33 as a prediction.
- No alternative null is a physical model of Fe II. The adequate ones are statistical
  descriptions with few parameters, chosen after seeing the overdispersion.
- Completeness and instrumental response are not measured from source metadata; they
  are represented by random fields.
- One dominant reference; no per-source analysis of calibration or line selection.
- Alternative nulls have 10–200 times fewer trials than the primary.
- The historical-selection factor cannot include undocumented choices.
- No GPU run in this environment.
- Earlier audit results in `tables_r/statistical_audit/` (no held-out transfer of the
  one-mode model; other best k in folds) stand and were not revisited.

**What would identify a signal:** a frequency stated in advance, found in an
independently compiled line list, against a background model that reproduces that
list's correlations, and a physical account of why it is periodic in ln(wavenumber).

## 11. Reproduction

From the repository root (Python 3.13.18, numpy 2.5.5, scipy 1.18.1, pandas 3.1.2,
matplotlib 3.11.2, g++ 13.3.0):

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python -m pytest -q

# canonical 5,000-null reruns
for b in 120 160 200; do
  python scripts/nist_wct_log_spectral_scan_FIXED.py --csv data/Fe_lines.csv --ion 2 \
    --bins $b --null-n 5000 --out-dir validation/extreme_tail_20m/reproduction/fe_ion2_$b
done

cd validation/extreme_tail_20m
python parity.py
# 20M primary from scratch: move the finished checkpoint aside, then run.
# If interrupted, the same run_primary.py command resumes it.
mv checkpoints/primary_state.npz /path/to/safe/place/
python run_primary.py
python analyze.py
python verify.py             # integrity, batch regeneration, canonical recheck
python alt_nulls.py          # skips nulls whose JSON exists
python sensitivity.py
python adequacy.py
python injection.py          # skips nulls saved in artifacts/injection/
python compare.py && python figures.py
```

To recompute alternative nulls or injection results rather than skip them, move
`artifacts/alt/` or `artifacts/injection/` aside first (keep `alt/lgcp_fit.json` to
reuse the fit).

| Stage | Wall time, 4 vCPUs |
|---|---|
| Canonical 5,000-null reruns | 36 min |
| Primary, 20,000,000 trials (2026-12-22 06:09:52–07:30:44 UTC) | 81 min |
| 18 alternative nulls, 9,900,000 trials | 66 min |
| Sensitivity, adequacy, injection | about 15 min |

Artifact checksums (sha256): `checkpoints/primary_state.npz`
`483d7ad0a82c4ce6285a921b416a445270a94dede06d3878fd5cb9ba6bbc2d1b`;
`artifacts/primary_batch_ledger.csv.gz`
`0ce35935c6f44cc8ad24c482487f744f8b22b70be56a3a2d78331fdc064b0a55`.
