# Fe II spectral structure: six figures

Six publication figures of the Fe II log-wavenumber result and its validation. Each is
written as PNG (200 dpi) and vector PDF to [`out/`](out/), and each is drawn from the
repository's own data and committed validation artifacts.

This directory is self-contained. It imports the canonical scanner
(`scripts/nist_wct_log_spectral_scan_FIXED.py`) and the frozen validation modules
(`validation/extreme_tail_20m/etv.py`, `alt_nulls.py`) read-only. It does not write to,
regenerate or replace any frozen analysis, historical output or validation artifact.

## What kind of statement each element is

The figures keep six kinds of statement apart. Each caption below lists the kinds it shows.

| Tag | Meaning | How it is drawn |
|---|---|---|
| **observed** | the NIST line list itself | data marks: ticks, points, counts |
| **retrospective fit** | k, φ, A fitted to those same lines | labelled in orange as retrospective |
| **frozen model** | the protocol's Poisson null and its 20M trials | blue, committed counts only |
| **alternative background** | the 18 correlated or rebuilt nulls of the extended audit | gold, violet, grey |
| **hypothesis** | a WCT mechanism | fig 6 only, in a dashed box, text only, never as data |
| **future test** | what an independent test would need | fig 6 only, in a dotted box |

Artistic elements are limited to layout, colour and the tier boxes in fig 6. Every curve,
point, band, count and number is computed from the data or read from a committed file.
Simulated values appear only in fig 5, Layer 1. Those are three illustrative draws from the
validation's own generators, labelled as such (see *Seeds*).

## Captions

**Figure 1. 9,447 lines, stacked turn by turn** (`fig1_log_echelle`).
The ln-wavenumber axis is cut into segments of length 2π/k and stacked. Structure that
repeats every factor λ = 1.2221 in wavenumber therefore falls into one column. Each tick is
one Fe II transition. The colour behind it is observed ÷ expected line density, where
"expected" is the frozen smooth model μ0. The lower panels fold all turns onto one cycle
(about 1.3× expected at the crest, 0.75–0.8× in the trough) and give each turn's preferred
phase. *observed; retrospective fit.*

**Figure 2. One turn, one multiplication by 1.2221** (`fig2_multiplicative_spiral`).
Each line is plotted at radius σ (its wavenumber) and angle kℓ + φ, which turns the fitted
period into a rotation. The guiding curve r = e^((θ−φ)/k) is an equiangular spiral: each
turn is a copy of the last, scaled by λ = e^(2π/k). The inset marks every peak of the
observed scan that exceeds the largest of the 20M null maxima. k = 31.33 is the tallest of
these peaks, not the only one. The precision note shows how λ moves with grid spacing and
baseline choice. *observed; retrospective fit; frozen model.*

**Figure 3. Where k = 31.33 lives in the frequency landscape** (`fig3_frequency_landscape`).
Top: the observed ΔD(k) recomputed for Gaussian baselines of 3–14 bins, drawn as a surface.
k ≈ 31.3 is the highest point only for narrow baselines (3–9 bins). From 9.5 bins on, a
ridge at k ≈ 9.7 takes over. Bottom: the frozen 160-bin fit splits the counts into smooth
background, one fitted harmonic and the residual structure that remains.
*observed; retrospective fit.*

**Figure 4. Twenty million chances, none came close** (`fig4_twenty_million`).
The ridges are the complete committed histograms of the largest ΔD in each of 20,000,000
frozen-Poisson trials, at 120, 160 and 200 bins. Nothing beyond the measured distribution is
drawn. The observed values (356, 316, 259) are 5.4–7.2× the largest null maximum. Zero exceedances
give p = 1/(N+1) = 5.0×10⁻⁸ (5.327σ), with an exact one-sided 95% bound of 5.124σ. With zero
exceedances, N alone sets that number. The lower panel shows that 27% of all frequencies
also beat the null's largest maximum. The test therefore measures a departure from the noise
model, not something specific to k = 31.33. *observed; frozen model.*

**Figure 5. The significance lives in the background model** (`fig5_background_layers`).
- Layer 1: observed counts ÷ smooth baseline, beside one illustrative draw each from the frozen
  Poisson model, the best completeness field (L 0.05, s 0.3) and the fitted Cox process
  (s 0.40, L 0.07).
- Layer 2: each null's pointwise 95% ΔD(k) range. The k_ref peak is 47× the Poisson upper
  edge but only 2.6× and 1.5× the correlated ones.
- Layer 3: all 33 adequacy checks (11 statistics × 3 binnings) for all 19 nulls. The frozen
  Poisson model passes 5.
- Layer 4: scan-adjusted σ falls as adequacy rises, from ≥ 5.33σ to 2.58σ and 1.59σ. The
  right panel shows the cost: at the observed amplitude, the two adequate nulls detect an
  injected harmonic only 55% and 24% of the time. A low σ against them is therefore not
  evidence that the harmonic is absent.

*observed; frozen model; alternative background.*

**Figure 6. Where in the atom the k = 31.33 harmonic sits** (`fig6_atomic_origin`).
- A: every line placed by lower-level energy E_i and ln-wavenumber, over the crest bands of
  the fitted harmonic. Columns are lines that share a lower level.
- B: an exact additive split of the harmonic's in-phase excess U (equation below):
  - One NIST reference table, L18349c139, supplies 62% of the lines and 82% of U.
  - The 4p→4d, 4d→4f and 4f→5g families, and lines with J1K-coupled terms, carry more than
    their share.
  - 4s→4p (14% of lines) carries 2%.
- C: the committed sensitivity table. That reference alone gives ΔD = 338. The remaining
  3,579 lines give 29, with best k 10.3 / 10.4 / 32.2.
- D: four tiers, kept visually separate: measured, fitted, hypothetical (WCT, not derived or
  tested here) and the conditions for an independent test. The ion strip shows exploratory
  scans of five neighbouring ions from the same database. Their k was chosen by scan; only
  Co II (30.2) peaks near 31.33.

*observed; retrospective fit; frozen model; alternative background; hypothesis; future test.*

## Equations and frozen parameters

Coordinates: ℓ = ln(σ / cm⁻¹) for the 9,447 unique Fe II wavenumbers, σ = 5,721–49,991 cm⁻¹.
The lines are histogrammed into *n* = 120, 160 or 200 equal bins over [ℓ_min, ℓ_max]
(primary 160).

Models, as in `etv.py` and the canonical scanner (Poisson log-linear):

```
B   = G6[y]                                  Gaussian smooth of the counts, width 6 bins (mode "nearest")
M0: log μ_b = log B_b + β0 + β1 z_b          z = standardised ℓ (degree-1 drift)
M1: log μ_b = log B_b + β0 + β1 z_b + a cos(k ℓ_b) + b sin(k ℓ_b)
            = ... + A cos(k ℓ_b + φ),        A = √(a² + b²),  φ = atan2(−b, a)
ΔD(k) = D(M0) − D(M1),                       D = 2 Σ_b [ y_b ln(y_b/μ_b) − (y_b − μ_b) ]
```

| Quantity | Value | Source |
|---|---|---|
| k grid | 2,500 values on [0.5, 80] | `etv.K_GRID` |
| k_ref | 31.3265306122449 | `etv.K_REF` (scan maximum, all three binnings) |
| λ = e^(2π/k_ref) | 1.22210 | computed |
| A, φ (160 bins) | 0.2613, −0.7256 rad | frozen fit, `common.harmonic_fit` |
| observed ΔD(k_ref) | 355.744 / 315.728 / 259.179 | `artifacts/primary_results.json` |
| largest null maximum (20M) | 49.6 / 45.8 / 47.6 | `artifacts/primary_largest_maxima.csv` |
| p (add-one) | (r + 1)/(N + 1) = 5.0×10⁻⁸ for r = 0, N = 2×10⁷ | `artifacts/primary_results.json` |
| σ | Φ⁻¹(1 − p) = 5.327 | same |
| exact 95% bound | 1 − 0.05^(1/N), Clopper–Pearson one-sided: 5.124σ | same |

Figure 6 in-phase excess, for any group g of lines (160 bins):

```
U_g = Σ_b ( y_gb − G6[y_g]_b ) · cos(k_ref ℓ_b + φ)
```

G6 is linear, so the U_g of any partition sum exactly to U = Σ_b (y_b − B_b) cos(k_ref ℓ_b + φ)
= 1,210 for the full list. The script asserts this. U is a descriptive projection
computed for this figure. It carries no p-value and was not part of any protocol.

Transition labels in fig 6 come from the NIST metadata columns:
- family: outer-electron parts of conf_i → conf_k, e.g. `3d6.(5D).4d` → `4d`.
- ΔS: from LS term multiplicities.
- "non-LS": a term without an LS spin, such as J1K terms like `2[7/2]*`.
- forbidden: `Type` M1/E2.
- E1 parity change is checked: 100% of E1 lines change parity.

Figure 5 Layer 1 draws use `alt_nulls.cox_counts`:
λ_fine = envelope · exp(X − s²/2), with X an Ornstein–Uhlenbeck field in ℓ of standard
deviation s and correlation length L, Poisson counts on the fine grid, then rebinned. The
frozen Poisson draw uses `etv.JointPoisson`.

## Provenance, figure by figure

| Figure | Recomputed here from data | Read from committed files |
|---|---|---|
| 1 | binned counts, μ0, harmonic fit, per-turn Fourier moments | none |
| 2 | observed scan, crest positions, spiral | `primary_largest_maxima.csv` (null maximum); the baseline-range note quotes `sensitivity_baselines.csv` / `REPORT.md` §8 |
| 3 | ΔD(k) for 23 baseline widths (`landscape.py`, cached in `cache/landscape.npz`; reproduces `sensitivity_baselines.csv` to < 1e-8) | none |
| 4 | observed scan | `primary_null_histogram.csv` (all 20M trials per binning), `primary_largest_maxima.csv`, `primary_results.json` |
| 5 | observed counts and scan; three illustrative null draws | `null_curve_bands.npz`, `null_adequacy.csv`, `summary_by_null.csv`, `injection_recovery.csv`, `alt/lgcp_fit.json` |
| 6 | line labels, U_g decomposition, atlas | `sensitivity_subsets.csv`, `outputs/batch_neighbors/batch_results.csv` |

The artifacts are in `validation/extreme_tail_20m/artifacts/` unless a path says otherwise.
The data is `data/Fe_lines.csv`, cleaned by the unchanged canonical scanner (`ion = 2`,
duplicate wavenumbers dropped).

## Regenerating

From the repository root:

```bash
pip install -r requirements.txt
```

```bash
python visualizations/fe2_structure/make_all.py
```

`--fresh` recomputes the fig 3 landscape instead of reading `cache/landscape.npz`. A fresh
run reproduces the cache bit for bit and takes about 30 s on one core. Each figure can also
be run on its own, e.g. `python visualizations/fe2_structure/fig5_background_layers.py`.
No compiled kernel is needed: everything goes through the float64 Python path. The figures
were rendered with Python 3.13.18, numpy 2.5.3, scipy 1.18.1, pandas 3.0.5 and matplotlib
3.11.2, using the Inter font (matplotlib falls back to its default font if Inter is missing).

Seeds:
- Fig 5 Layer 1 uses `etv.rng_for(4000, i)` for i = 0, 1, 2. No validation stage uses
  stream 4000. Those stages use streams 1, 7, 50, 100–118, 300+, 600, 700, 800 and 900.
- Figs 1 and 2 use `numpy.random.default_rng(1)` and `(2)` for display jitter only.

## Files

| File | Role |
|---|---|
| `common.py` | data access, frozen constants, style, save helpers |
| `fig1_log_echelle.py` … `fig6_atomic_origin.py` | one script per figure |
| `landscape.py` | fig 3 baseline-width surface (cached) |
| `make_all.py` | regenerate everything |
| `out/` | PNG and PDF outputs |

## Limits the figures do not hide

- k, φ and A were fitted to the same lines the figures display (orange labels).
- The 5.327σ is conditional on the frozen Poisson null, which passes 5 of 33 adequacy checks.
  Backgrounds that reproduce the spectrum's correlations give 1.59σ and 2.58σ, and they have
  little power at the observed amplitude.
- k = 31.33 is the best frequency only for narrow baselines (fig 3). 62% of the lines and 82%
  of the in-phase excess come from one reference table (fig 6).
- No figure shows a physical mechanism. The WCT tier in fig 6 is a labelled hypothesis.
- The adequacy screen was added after the protocol (`REPORT.md`).
