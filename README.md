# NIST Atomic Spectra Log-Cosine Spectral Scan

This repository contains a reproducible log-cosine spectral-density scan over
**public NIST Atomic Spectra Database** line lists for transition metals
(Fe, Ni, Co, Cr, Mn, Ti). The initial reference observation is a bin-stable Fe II log-cosine mode in the specified original line window.
Its later regional continuation and realistic-null limitations are reported below. Fe II is not privileged as a universal reference.

## Scope of the cross-domain research

Read [RESEARCH_SCOPE.md](RESEARCH_SCOPE.md) before interpreting the investigations below. The central question is whether
**a common predictive relationship governs different characteristic scales**, not whether all spectra have the same k.
The fixed-frequency and single-ratio tests below are specific model restrictions, not general WCT requirements.
Their negative results stand. No common physical mechanism or WCT-specific predictive improvement has been established.

## What the scanner does

For each line list (e.g. `data/Fe_lines.csv`) the scanner reads
wavenumber `wn(cm-1)` (handling NIST/Excel-style cells such as `="49998.80"`),
optionally filters by ionization stage `sp_num`, converts to the logarithmic
coordinate

```
ell = ln(wavenumber_cm^-1)
```

bins line counts on `ell`, and fits a one-mode Poisson log-linear model:

```
log mu(ell; k, a, b, c) = log mu0(ell) + c + a cos(k ell) + b sin(k ell)
```

against a Gaussian-smoothed baseline `mu0`. The scan statistic is the
deviance improvement

```
DeltaChi^2_star = max_k ( D[y || mu0] - D[y || mu(k)] )
```

over a `k` grid. The active-domain winding is

```
n = k * Delta_ell / (2 pi)
```

where `Delta_ell = ell_max - ell_min`. The null is a parametric Poisson
bootstrap from `mu0`, scanned with the same `k` grid; the empirical p-value is

```
p_hat = (1 + tail_count_ge) / (1 + null_n)
```

## Primary result (Fe II, ion = 2, n_unique_lines = 9447)

| Bins | k_best              | n_obs      | DeltaD       | null (tail/N) | p_hat                |
|---:|---|---:|---:|---|---|
| 120  | 31.3265306122449    | 10.717134  | 355.7443     | 0 / 5000      | 1/5001 ≈ 0.00019996  |
| 160  | 31.3265306122449    | 10.739649  | 315.7277     | 0 / 5000      | 1/5001 ≈ 0.00019996  |
| 200  | 31.3265306122449    | 10.753158  | 259.1788     | 0 / 5000      | 1/5001 ≈ 0.00019996  |

The headline observation is **bin-stability of `k_best = 31.3265306122449`
across 120 / 160 / 200 histogram bins**, with `n_obs` stable near `10.7` and
zero null exceedances at 5000 nulls per bin setting. The PASS/FAIL gate
encoded in `scripts/make_verdict.py` enforces this.

## Extreme-tail validation (20,000,000 nulls)

[`validation/extreme_tail_20m/REPORT.md`](validation/extreme_tail_20m/REPORT.md)
extends the Poisson bootstrap to 20,000,000 trials (0 exceedances) and audits it.
**Read it before quoting the p-value above.** The Poisson null does not describe the
counts, and under correlated-background nulls that do, the Fe II scan maximum is not
extreme. No physical signal is identified.

## Six spectra with 20,000,000 simulations each

[`validation/high_precision/REPORT.md`](validation/high_precision/REPORT.md) tests Fe II, Co I, Cu II, Ag II, Co II and
Ti I against three kinds of simulated spectra and asks what sets them apart.

| | k | p, any frequency | σ | Corrected for 94 spectra |
|---|---|---|---|---|
| Fe II | 31.33 | 0.055 | 1.60 | 1 |
| Co I | 47.96 | 0.00061 | 3.24 | 0.057 |
| Cu II | 29.74 | 0.28 | 0.57 | 1 |
| Ag II | 29.64 | 0.0062 | 2.50 | 0.59 |
| Co II | 30.24 | 0.24 | 0.72 | 1 |
| Ti I | 39.06 | 0.0027 | 2.78 | 0.26 |

- **None survives the frozen rules.** The p-values are for the highest peak anywhere, against randomly clumped lines.
  A better calibrated version of this test gives 0.04 to 0.36 for all six.
- **Fe II stands out because it has 9,447 lines.** With as few lines as the other spectra its peak is not unusual
  (median p = 0.08 to 0.33).
- **Cu II and Ag II:** 13 pairs of the 94 spectra agree this closely, chance gives 17. The agreement disappears when lines
  beyond 50,000 per cm are included.
- **All 94 spectra:** [`leaderboard.csv`](validation/high_precision/leaderboard.csv), ranked by significance and by
  research priority.

## Survey of all 255 eligible NIST spectra

[`validation/full_survey/REPORT.md`](validation/full_survey/REPORT.md) scans every NIST spectrum with at least 200
catalogued lines (230,219 usable lines, 161 spectra never scanned before) and tests five predictions that were
frozen before those lists were downloaded.

- **No spectrum is validated.** Pt VIII exceeds 5 sigma against clumped lines (0 of 20,000,000 trials), but Pt VI to
  Pt VIII come from the spacing of three ordinary groups of lines, and their waves fail to predict lines held back. Zr I (k = 45.2, p = 0.041 after correction) is open.
- **Failed:** the fixed-frequency candidate k* = 30.99 for all atoms, and each atom keeping its own frequency
  beyond 50,000 per cm. Both tests had the power to find such waves.
- **Passed:** isoelectronic ions have weakly similar frequency curves, and the strength and coherence of a wave follow
  from ordinary addition of transition arrays. Neither needs new physics.
- **Correction:** the clumping test of `atomic_signatures` and `configuration_selection` was too lenient. In the same
  window the p-value of Fe II is 0.23 (was 0.061) and that of Co I 0.066 (was 0.0006).

Paper-style account: [`MANUSCRIPT.md`](validation/full_survey/MANUSCRIPT.md).

## What sets the recurrence frequency

[`validation/scaling_law/REPORT.md`](validation/scaling_law/REPORT.md) asks whether k follows a law of atomic structure.

- **Conventional atomic structure predicts part of the observed pattern.** The lines of an ion form groups, one for each pair of electron
  configurations. Their shapes and energy ratios contribute to k. For narrow symmetric groups a pairwise phase closure gives a candidate k;
  the collective maximum is not necessarily fixed by one pair. This model explains the falling series of Pt IV to Pt VIII.
- **Tested in advance on 335 more NIST lists.** The predictions knew which groups a list contains and how many lines each
  has, but no wavelength. Predicted and listed curves correlate at 0.58, against 0.08 for exchanged predictions (164
  lists never used here before). From charge and number of lines alone it is only 0.20 against 0.06. Many of these lists contain calculated wavelengths; with
  measured ones only it is 0.44 against 0.04 (97 lists). The best k is right within 3% in 32% (measured only: 20%) of
  the lists, by chance in 4%.
- **Limits:** the prediction is poor for neutral and singly charged atoms, Fe II among them. One of nine frozen
  endpoints failed.
- **Not supported:** 4 pi / ln(3/2), whole numbers of turns, harmonics, confinement conditions, and power laws in
  nuclear charge, ion charge, radius or ionization energy.
- **For further use:** a [table of all 255 spectra](validation/scaling_law/DATABASE.md) and frozen predictions for 108 ions
  with few or no known lines (`validation/scaling_law/predictions/open.csv`).

Paper-style account with the derivation: [`MANUSCRIPT.md`](validation/scaling_law/MANUSCRIPT.md).

## Curvature and torsion of electron orbits

[`validation/curvature_torsion/REPORT.md`](validation/curvature_torsion/REPORT.md) tests the operator
H = -d^2/ds^2 + (2/3)(kappa^2 + tau^2) with E = hbar c sqrt(lambda) and k = 4 pi n / |ln(lambda2/lambda1)|. Curvature and
torsion were calculated for the electron orbits of 4,278 atoms and ions. Nothing was fitted and no integer was chosen.

- **The tested electron-orbit mapping does not explain k.** The predicted k is within 10% for 9% of the lists; predictions for other ions do that in 10%.
  Hartree-Fock theory reaches 31%. Whole curves, phase and harmonics fail as well.
- **The tested electron-orbit mapping does not give the energies.** The gap is 296 times too large for neutral atoms, and 2s and 2p of hydrogen come out
  425 eV apart.
- **It does sort the lines.** 72% of the pairs of transition arrays are in the right order (guessing: 50%). The plain size of
  the same orbit gives 91%, Hartree-Fock 96%.
- **Frozen test on 420 NIST lists that nobody had opened:** one of 16 endpoints passed, the comparison with guessing.
- **Open lead, neutral atoms:** there the geometry sorts the lines nearly as well as Hartree-Fock and adds a little to it. A
  frozen test on new energy levels confirmed one endpoint of four, and three atoms (Co, Ni, Pt) carry most of the gain.

Paper-style account with the derivation: [`MANUSCRIPT.md`](validation/curvature_torsion/MANUSCRIPT.md)
([PDF](validation/curvature_torsion/MANUSCRIPT.pdf)).

## Do transition groups realize the scale-winding relation?

[`validation/physical_closure/REPORT.md`](validation/physical_closure/REPORT.md) asks whether atoms supply the inputs of
k = 2 pi n / |beta ln(lambda2/lambda1)|. All 1,072 available NIST line lists are in it once; 807 of them, from 98 elements,
can be scanned.

- **The relation has a counterpart in atoms.** For two narrow symmetric groups of lines with mean energies E1 and E2, the pairwise phase-closure candidate is
  k = 2 pi n / |ln(E2/E1)|; the actual maximum also depends on group shapes, weights and other groups.
  n counts turns of phase, and beta cannot be measured alone.
- **One ratio with one integer does not predict k.** Blind test on 74 ions whose frequency nobody had calculated: 4.1% within
  3%, chance 3.1%. Measured energies do not help.
- **All ratios of an ion together do, in part:** 23.0%, chance 4.6%. The bar set in advance for "across the periodic table"
  was 50%. Neutral atoms do worst (3 to 10%).
- **No progression.** The groups are spaced as irregularly as random ones.
- **k depends on the list.** Only a third of the frequencies survive a change of the binning, and only a quarter of those stay
  when all allowed lines are used.

Paper-style account with the derivation: [`MANUSCRIPT.md`](validation/physical_closure/MANUSCRIPT.md)
([historical PDF; pre-clarification wording](validation/physical_closure/MANUSCRIPT.pdf)).

## Is there a common law behind atoms, black holes and particle spectra?

[`validation/collective_closure/REPORT.md`](validation/collective_closure/REPORT.md) treats every recurrence as a
collective sum over groups and tests selected candidate physical mappings and cross-domain invariants. None of those tests established a shared physical mechanism beyond standard Fourier structure. This is not a proof that no common governing relationship can exist.

| Frozen before the data were opened | Value | Chance | |
|---|---|---|---|
| Hartree-Fock curves of 14 unopened ions | 0.79 | 0.14 | passed |
| Their k within 3% | 9 of 14 | 3% | passed |
| Fe II keeps k = 31.33 beyond 50,000 cm⁻¹ | -211 | needed > 0 | failed |
| Spectrum of one curvature-torsion loop | p = 0.33 | | failed |
| Auxiliary candidate: atomic k are multiples of the GWTC value 9.7 | p = 0.37 | | failed |

Ordinary mass peaks describe later black hole mergers better than the frozen wave k = 9.7 (score 29 and 34 against 15.5).
With its newly opened lines Fe II has k = 9.69. That is a coincidence found afterwards, not evidence (section 1 of the report).
Densities for GWTC-7 are frozen in `validation/collective_closure/predictions`.

Paper-style account: [`MANUSCRIPT.md`](validation/collective_closure/MANUSCRIPT.md)
([historical PDF; pre-clarification wording](validation/collective_closure/MANUSCRIPT.pdf)). The tested models and endpoints that did not pass:
[`NEGATIVE_RESULTS.md`](validation/collective_closure/NEGATIVE_RESULTS.md).

## How different scales are related

[`validation/scale_relations/REPORT.md`](validation/scale_relations/REPORT.md) asks the question of
[`RESEARCH_SCOPE.md`](RESEARCH_SCOPE.md): not whether k is equal, but whether one relation explains why it differs.

- **Molecules, frozen in advance:** one number, the ratio of vibration to rotation (ω/B), orders the recurrence curves of
  102 molecules; the size of the energies does not. C₂ and Na₂ differ by a factor 11.7 in energy, have equal ω/B and the
  same curve. Seven of eight endpoints passed.
- **Atoms, examined data:** the relation predicts how a recurrence moves from ion to ion, peak by peak. One stretch factor
  for a whole curve fails.
- **The inputs are conventional quantum mechanics.** Nothing here is specific to WCT, and no new law is shown.
- **Between atoms, black holes, CMS and LHCb** no transformation has been derived. That is unresolved, not disproved.

## Complete results and final verdict

[`validation/complete_results/CONCLUSIONS.md`](validation/complete_results/CONCLUSIONS.md) closes the investigation: all frozen
tests run, every p-value accounted for, main numbers repeated by a second program.

- **Conventional physics predicts the recurrences.** 88 ions and 86 molecules that were not seen before, predictions frozen first.
- **Fe II:** the author's frozen test on Kurucz's list passes (p = 0.0002, independent lines). With clumped lines p = 0.34, in lines
  NIST does not list 0.48. The peak stays in place in all ten binnings, and so does the peak of 93% of clumped lists without a wave.
- **No statement specific to WCT survives** against conventional physics. One pair of energies with a whole number does not predict k,
  and the WCT loop fails on the new molecules.
- **The scale-winding map cannot be tested yet:** the theory does not say which curve, modes, exponent and winding number belong to a system.

Reports: [molecules](validation/complete_results/MOLECULAR_BLIND_VALIDATION_REPORT.md),
[Fe II and Kurucz](validation/complete_results/FEII_KURUCZ_NULL_AND_POWER.md),
[bin stability](validation/complete_results/BIN_STABILITY_FROZEN_RESULT.md),
[all p-values](validation/complete_results/FREQUENTIST_SIGNIFICANCE_REPORT.md),
[conventional against WCT](validation/complete_results/CONVENTIONAL_VS_WCT_COMPARISON.md),
[across domains](validation/complete_results/CROSS_DOMAIN_MECHANISM_STATUS.md),
[what failed](validation/complete_results/NEGATIVE_RESULTS.md),
[inventory of all studies](validation/complete_results/COMPLETE_SPECTRAL_RESULTS_INVENTORY.md).

## Repository layout

```
README.md
RESULTS.md
requirements.txt
data/
  Fe_lines.csv  Ni_lines.csv  Co_lines.csv
  Cr_lines.csv  Mn_lines.csv  Ti_lines.csv
scripts/
  nist_wct_log_spectral_scan_FIXED.py    # canonical CPU scanner
  nist_wct_log_spectral_scan.py          # legacy one-shot Fe splitter
  nist_wct_log_spectral_scan_CUPY.py     # optional GPU mirror (CuPy)
  nist_batch_run_neighbors.py            # neighbor-ion batch runner
  run_feii_bin_stability.py              # Fe II 120/160/200 ladder + master CSV
  make_verdict.py                        # PASS/FAIL from master CSV
outputs/
  fe_ion2_120/  fe_ion2_160/  fe_ion2_200/   # canonical Fe II runs
  batch_neighbors/                            # canonical neighbor batch (written on demand)
tables/
  nist_master_results.csv
  nist_verdict.csv
tests/
  test_nist_scanner.py  test_*.py             # one file per study in validation/
validation/                                   # start with the REPORT.md of each folder
  extreme_tail_20m/  high_precision/          # 20,000,000-trial runs
  full_survey/                                # all 255 spectra
  scaling_law/                                # what sets k, frozen predictions
  curvature_torsion/                          # curvature-torsion operator on electron orbits
  physical_closure/                           # scale-winding relation and transition groups, all NIST lists, blind test
  collective_closure/                         # atoms, black holes, particle spectra: collective law, reserved data, GWTC-7
  scale_relations/                            # why scales differ: molecules (frozen test), ions, what is missing between domains
  complete_results/                           # final verdict: frozen molecule test, Kurucz, bin stability, registry of all p-values
  expanded_spectra/  atomic_signatures/  configuration_selection/   # earlier studies
```

### CPU canonical script vs optional CuPy script

- `scripts/nist_wct_log_spectral_scan_FIXED.py` is the **canonical** scanner.
  It is pure NumPy/SciPy and produces the values in the table above. The
  PASS/FAIL verdict is built off this script's output.
- `scripts/nist_wct_log_spectral_scan_CUPY.py` is an **optional** GPU mirror
  using CuPy. It is faster for large `null_n` but is not required for
  reproduction. If CuPy is not installed, ignore this script.

## Commands

Quick single-bin run (Fe II, bins=160, 500-null preview):

```bash
python scripts/nist_wct_log_spectral_scan_FIXED.py \
    --csv data/Fe_lines.csv --ion 2 --bins 160 \
    --null-n 500 --min-lines 100 \
    --out-dir outputs/fe_ion2_160
```

Bin-stability ladder (quick, 500 nulls per bin):

```bash
python scripts/run_feii_bin_stability.py --null-n 500
```

Full run (5000 nulls per bin) plus verdict:

```bash
python scripts/run_feii_bin_stability.py --null-n 5000
python scripts/make_verdict.py
```

Tests:

```bash
pytest -q
```

Neighbor batch (Ni / Co / Cr / Mn / Ti, ion=2) — exploratory:

```bash
python scripts/nist_batch_run_neighbors.py --preview-null 500 --no-promote
```

## Canonical vs legacy outputs

- The canonical Fe II outputs live in `outputs/fe_ion2_{120,160,200}/`.
  Only these (or whatever rows are listed in `tables/nist_master_results.csv`)
  feed the PASS/FAIL verdict.
- Older / exploratory runs at the repo root (for example
  `outputs_fe_ion2_120_cupy_full/`, `outputs_ni_ion2_160_preview/`,
  `outputs_nist_wct/`, etc.) are **preserved as provenance**. They are
  legacy, non-canonical, and are intentionally **not used** by the verdict
  unless they are explicitly referenced in `tables/nist_master_results.csv`.
  Do not delete them.

## Analysis scope

- The analysis operates on **line density** rather than flux spectra.
- The data are public NIST Atomic Spectra Database CSV exports; line
  completeness varies by species across `ell`.
- The null is a parametric Poisson bootstrap from a Gaussian-smoothed
  baseline. Baseline-sigma sensitivity is documented for extensions beyond Fe II.

## R implementation

An independent **R computational reproduction** of the canonical Python
scanner lives under `R/`. It mirrors the scientific definitions, scan grid,
output schema, and PASS/FAIL gate. The deterministic pipeline (read → clean →
bin → Gaussian baseline → IRLS Poisson fit → deviance scan) reproduces the
Python reference to machine precision; see `R/README.md` for the numerical
conventions and the one documented Python/R RNG difference (the parametric
Poisson bootstrap).

> **Status:** Python remains the currently established **canonical**
> implementation until parity tests pass. The committed R outputs already pass
> the parity checks below (deterministic quantities agree with the Python
> reference to ≤ ~1e-11 relative). The R port provides an **independent computational
> reproduction** of the same public dataset and declared analysis pipeline.

### Required R version and packages

- R ≥ 4.1.0.
- Packages: `jsonlite`, `gmp` (the `gmp` package needs system `libgmp`), and
  `testthat` for the test suite.

```bash
# system dependency for gmp (Debian/Ubuntu)
sudo apt-get install -y libgmp-dev

# R packages
Rscript -e 'install.packages(c("jsonlite", "gmp", "testthat"), repos="https://cloud.r-project.org")'
```

(`DESCRIPTION` in the repo root lists the same dependencies.)

### Single-bin example (Fe II, bins = 160, 500-null preview)

```bash
Rscript R/nist_wct_log_spectral_scan.R \
    --csv data/Fe_lines.csv --ion 2 --bins 160 \
    --null-n 500 --min-lines 100 \
    --out-dir outputs_r/fe_ion2_160
```

### Full 5000-null example

```bash
Rscript R/nist_wct_log_spectral_scan.R \
    --csv data/Fe_lines.csv --ion 2 --bins 160 \
    --null-n 5000 --min-lines 100 \
    --out-dir outputs_r/fe_ion2_160
```

### Bin-stability ladder (Fe II 120 / 160 / 200)

```bash
Rscript R/run_feii_bin_stability.R --null-n 500
# aggregates into tables_r/nist_master_results_r.csv
```

### Verdict

```bash
Rscript R/make_verdict.R
# writes tables_r/nist_verdict_r.csv (same gate as scripts/make_verdict.py)
```

### Tests

```bash
Rscript tests/testthat.R
# or: Rscript -e 'testthat::test_dir("tests/testthat")'
```

### Python-versus-R comparison

```bash
Rscript R/compare_python_r.R \
    --py outputs/fe_ion2_160 \
    --r  outputs_r/fe_ion2_160
```

R outputs are written under `outputs_r/` and `tables_r/` so the canonical
Python results under `outputs/` and `tables/` are never modified.
