# Fe II spectral structure in six figures

9,447 catalogued Fe II lines crowd together at wavenumbers separated by a nearly constant
ratio, about 1.2221. The pattern is far stronger than independent lines on a smooth
background would produce. It is not unusual once the background is allowed to be as uneven
as the spectrum itself. These figures show both facts, and what is still unknown.

Everything drawn as data comes from the files in this repository. Nothing in the frozen
analysis, historical results or validation artifacts was changed.

## What each colour means

| Colour | Status | Examples |
|---|---|---|
| Ivory | Observed | the 9,447 lines and statistics computed from them |
| Gold, solid | Fitted afterwards to these same data | k, amplitude, phase, crest positions |
| Blue | Frozen statistical model | Poisson lines on the frozen background |
| Green, orange | Alternative backgrounds | completeness field, correlated Cox process |
| Violet, hatched | Hypothesis, not data | WCT statement (Figure 6 only) |
| Gold, dashed | Prediction, not tested | crests beyond the end of the file (Figure 6 only) |

Figure 6 also uses cyan for Fourier-transform lines and magenta for grating lines. In
Figures 1 and 3, gold and blue threads only mark which half of a step a line falls in.

## The figures

Each is a 300 dpi PNG and a PDF in [`figures/`](figures). In the PDFs, text, axes and curves
are vectors; layers with thousands of overlapping lines are embedded images.

### 1. Spectral loom

![Figure 1](figures/preview/fig1_spectral_loom.jpg)

Every line in the catalogue file (top) is followed as a thread to its position within one
logarithmic step of 2π/k = 0.2006 (bottom, one dot per line). Half a step around the fitted
crest receives 5,447 lines; the smooth background alone predicts 4,625. No single line shows
this. Because k and the phase were chosen from the same lines, some excess is guaranteed, so
this figure describes the structure and does not test it. The small steps in the two curves come
from the incomplete pieces at the ends of the file.

### 2. Scale horn

![Figure 2](figures/preview/fig2_scale_horn.jpg)

Each ring is one line at its wavenumber ν, with radius proportional to ν times the local line
density over background. If the density repeated exactly under ν → λν, with λ = exp(2π/k) =
1.2221, the horn would map onto itself when enlarged from ν = 0. Below, segment m is reduced
by λᵐ. Eight of the ten full segments bulge at the crest by at least about two standard
errors. Two do not: the segments around 28,347 and 34,643 cm⁻¹ (−0.10 ± 0.16 and 0.00 ± 0.05).
The recurrence is approximate and incomplete.

### 3. Logarithmic mirror

![Figure 3](figures/preview/fig3_log_mirror.jpg)

Top: lines travel up from a linear wavenumber axis and are reflected by the curve ln ν, which
turns crests of growing spacing into an even ladder. The density then separates into a smooth
background, the fitted harmonic and a remainder; the remainder is often larger than the
harmonic. Dials show the phase of each step (up: in phase; rim: amplitude 0.5; hollow dot: below
two standard errors). Bottom: ΔD for every k and every background width. The k = 31.33 ridge
stays between 336 and 383 for all widths above 0.09. It is the tallest only while the
background may follow features narrower than about 0.12; with a smoother background, a peak near
k = 9.7 is taller.

### 4. The empty space

![Figure 4](figures/preview/fig4_void.jpg)

The highest peak of each of 20,000,000 Poisson spectra at each resolution, by frequency and
strength, with the observed scan on the same axis. The largest simulated values are 49.6, 45.8
and 47.6; the observed ones are 355.7, 315.7 and 259.2. No tail is extrapolated. Zero
exceedances give p = 1/20,000,001 (5.327σ), a value set by the number of trials, and an exact
one-sided 95% bound of 5.124σ. Allowing for 1,200 documented earlier analysis choices leaves
3.846σ. The same peak has 2.58σ against the completeness field and 1.59σ against the Cox
background. Other observed peaks also rise above every simulated value, which shows that the
Poisson background itself is a poor description of this spectrum. **5.327σ rejects that model;
it does not establish a physical discovery.**

### 5. Three ideas of ordinary

![Figure 5](figures/preview/fig5_backgrounds.jpg)

Top: the same observed scan over the range that holds 95% of simulated spectra at each k, for
three models without a harmonic. The bars at the right are the distribution of the highest peak
anywhere, which is what the significance uses. Independent lines almost never cluster, so their
peaks stay tiny; correlated density makes tall peaks common. The Cox bars are cut at ΔD = 360.
Bottom left: smoothed line density for the real spectrum and for the first draw of each model
(simulated). Centre: 33 checks (11 statistics at 3 resolutions) of whether each model
resembles the data: Poisson passes 5, completeness 30, Cox 33. Right: a harmonic of the observed
strength, injected into each background, is detected in 100%, 30% and 5% of cases. The Cox
result is therefore weak evidence in both directions: it does not need a harmonic, and it could
rarely reveal one. The Cox parameters were tuned to this spectrum's own scatter.

### 6. Origins

![Figure 6](figures/preview/fig6_origins.jpg)

Lines on the plane of lower and upper level energy, where equal wavenumber is a diagonal.

* **Transitions.** Among the 12 largest transition arrays, the harmonic differs in strength and
  phase. Removing 4d–4f and 4f–5g (872 lines) lowers the peak from 316 to 199; removing as many
  at random leaves 269 to 304.
* **Selection rules.** The in-phase amplitude is similar for spin-conserving and spin-changing
  lines (0.27 each) and lower for ΔJ = −1 (0.15) and forbidden lines (0.18).
* **Sources.** In the same spectral region, Fourier-transform lines have amplitude 0.29 ± 0.08
  and grating lines 0.02 ± 0.06. The difference is about 2.3σ, was found after looking, and
  the two lists do not sample the same lines. It is a lead to test, not a result.
* **Neighbouring ions.** None of five other ions peaks at the same k. Co II is closest, at 30.2.
* **Prediction.** If the harmonic is a property of Fe II, the next crests should lie near
  51,740, 63,231, 77,275 and 94,438 cm⁻¹. The file ends at 50,000 cm⁻¹. Lines beyond it were not
  examined for this work. Shaded bands reflect the uncertainty of k only.
* **Hypothesis.** See "What WCT contributes" below.

## Equations and parameters

| Quantity | Definition | Value |
|---|---|---|
| Coordinate | ℓ = ln(ν / cm⁻¹) | 8.652 to 10.820 |
| Background B | counts in 160 equal bins of ℓ, Gaussian smoothing with s.d. 6 bins | s.d. 0.081 in ℓ |
| Null model | log μ₀ = log B + c₀ + c₁ℓ | frozen |
| Harmonic model | log μ₁ = log B + c₀ + c₁ℓ + A cos(kℓ − φ) | A = 0.2613, φ = 0.7256 rad |
| Statistic | ΔD = deviance(μ₀) − deviance(μ₁), maximized over 2,500 values of k in [0.5, 80] | 355.744 / 315.728 / 259.179 |
| Fitted frequency | k at the maximum, all three resolutions | 31.32653 (95% bootstrap interval 31.151 to 31.486) |
| Ratio | λ = exp(2π/k) | 1.22210 (1.2209 to 1.2235) |
| Crests | ν_n = exp((φ + 2πn)/k) | 5,697 … 42,337 cm⁻¹ |
| Nominal p | (r + 1)/(N + 1), r = 0, N = 20,000,000 | 5.0 × 10⁻⁸, 5.327σ |
| Exact 95% bound | 1 − 0.05^(1/N) | 1.498 × 10⁻⁷, 5.124σ |
| Cox background | log density follows an Ornstein–Uhlenbeck process | s = 0.40, length 0.07 in ℓ |
| Completeness field | same process, not tuned | s = 0.30, length 0.05 in ℓ |

Standard errors in Figures 2, 3 and 6 are quasi-Poisson: Poisson errors enlarged by the
observed scatter. They do not include correlation between neighbouring bins, so they are somewhat
optimistic. Group comparisons in Figure 6 are exploratory and not corrected for the number of
comparisons.

## Provenance

| Used in | Source |
|---|---|
| All | `data/Fe_lines.csv`, SHA-256 `2303acc19fcfa13b611de521a316321db9f935e69a91bba52e7f1d047f997330` (NIST Atomic Spectra Database) |
| All | frozen model code `validation/extreme_tail_20m/etv.py`, `fixedk.py` at commit `502e3ea` |
| 2, 6 | `tables_r/statistical_audit/peak_confidence_intervals.csv` |
| 4 | `derived/null_plane.npz`, `primary_significance.csv`, `primary_results.json`, `primary_largest_maxima.csv` |
| 4, 5 | `significance_by_null.csv` |
| 5 | `null_curve_bands.npz`, `null_adequacy.csv`, `injection_recovery.csv`, `primary_null_histogram.csv`, `alt/*_hist.npz`, `alt/lgcp_fit.json` |
| 6 | `outputs_r/batch_neighbors/*_ion2_160_full/`, `outputs_r/fe_ion2_160/` |

Files without a path are in `validation/extreme_tail_20m/artifacts/`. `derived/` also holds
the numbers printed in Figure 6.

**`null_plane.npz`.** The validation stored the null peaks' strengths and frequencies
separately. Figure 4 needs them together, so `regenerate_null_plane.py` draws the same 20
million trials again from their recorded seeds. Each of the 4,000 batches is accepted only if
its SHA-256 matches the committed ledger, and both committed histograms are reproduced exactly.
These are not new random trials.

**Simulated spectra in Figure 5** use seed 20261222 and are the first draw of each model.

### Correction: the "62%" reference

The validation report says one reference supplies about 62% of the lines. That is a
subset, not a whole reference. The codes L18349c139, c142, c143, c145, c146 and c148 all point
to one publication: G. Nave and S. Johansson, "The Spectrum of Fe II", *ApJS* 204, 1 (2013),
[doi:10.1088/0067-0049/204/1/1](https://doi.org/10.1088/0067-0049/204/1/1). The number after
"c" is a NIST comment about the measurement:

| Code | Lines | NIST comment, summarized |
|---|---|---|
| c139 | 5,868 | measured in Fourier-transform spectra (the "62%") |
| c148, c145 | 752, 315 | Fourier transform, excluded from the level fit; c145 also has a doubtful classification |
| c143, c142 | 981, 835 | grating line lists of S. Johansson (iron–neon, iron–argon) |
| c146 | 20 | not looked up; counted as "other" here |

Comments are served by NIST at addresses of the form
`https://physics.nist.gov/cgi-bin/ASBib1/get_ASBib_ref.cgi?db=el&db_id=18349&comment_code=c139&element=Fe&spectr_charge=2&ref=18349&type=L`.

That publication therefore supplies 8,771 lines, 93%. Splitting the catalogue by these codes
compares measuring methods within one work, not independent sources. The report itself has not
been edited.

### What WCT contributes

This repository contains no derivation of k, λ or the amplitude from Wave Confinement Theory.
The published statement "log-periodic ghost modulation" (equation G1 in the public repository
`rickyjreyes/rickyjreyes.github.io`, commit `bbd6819`), δ(E) = A cos(k ln(E/E₀) + φ), has the same
form as the fitted harmonic but leaves k, A and φ free, and it is listed there as not
empirically tested. The reference winding numbers in the scan code are 10, 15 and 20. The
file spans 10.8 steps of 2π/k, but that number depends on where the file is cut, so it is not
a property of iron. Figure 6 marks the hypothesis as such; no figure depicts a mechanism.

## Results that weaken the case for a universal harmonic

* Two of ten segments show no harmonic (Figure 2).
* With a smoother background, k ≈ 9.7 beats k = 31.33 (Figure 3).
* 5.327σ falls to 3.846σ after earlier analysis choices are counted (Figure 4).
* A background that matches the data on all 33 checks produces a peak this high in 5.6% of
  spectra at 160 bins, and at one or more of the three resolutions in 15.5% (Figure 5).
* The harmonic is uneven across transition arrays and measuring methods (Figure 6).
* No neighbouring ion shares the frequency (Figure 6).

## Regenerating the figures

Needs Python 3, `g++` and the packages below. The figures were made with Python 3.13,
NumPy 2.5.5, SciPy 1.18.1, pandas 3.1.2 and Matplotlib 3.11.2. They use the Inter
typeface if it is installed and DejaVu Sans otherwise, which changes text widths slightly.

```bash
pip install numpy scipy pandas matplotlib pillow
cd visualizations/fe2_spectral_structure
python make_all.py                 # all six figures, about a minute
python fig3_log_mirror.py          # or one at a time
python regenerate_null_plane.py    # optional: rebuild derived/null_plane.npz, about 80 minutes
```

`make_all.py` stops if the data file is not the frozen one. `fe2.py` holds the shared
calculations and `style.py` the shared appearance.
