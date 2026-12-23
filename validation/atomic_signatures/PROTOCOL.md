# Protocol: individual frequency and phase signatures of atomic spectra

Written before any statistic below was computed and before any new line list was downloaded.

**Question.** Does each spectrum have its own log-periodic signature (k, phase, amplitude) that is stable, predictive
in withheld data, and related across spectra? A different k in each spectrum is allowed and is not counted against the hypothesis.

## 0. Already known when this was written

* The best k at 120/160/200 bins, peak heights and Cox p-values of the 17 spectra (`../expanded_spectra/RESULTS.md`).
* An exploratory phase check of those 17: phases relative to 20,000 per cm, agreement of the two halves of each
  spectrum at the full-data k (best: Fe II, p = 0.07), and no common phase at k = 31.33 (p = 0.54).
* The number of lines NIST holds for every ion (`data/nist_holdings_counts.json`); no line lists beyond those already in use.

So for the 17 spectra the tests in sections 3 and 4 are new, but the data are not. Only the new spectra in section 7 are fresh.

## 1. Model and phase convention

    rho(x) = rho0(x) exp[A cos(k ln(x/x0) + phi)],  x = wavenumber in 1/cm

This is the repository's exponential link; for small A it is the 1 + A cos form.

* phi is in (-pi, pi]. A crest lies at x = x0 exp(-phi/k). The GWTC repository uses cos(k ln x - phi), so
  phi here = -phi(GWTC).
* Changing x0 to x1 changes phi by k ln(x1/x0). Two spectra with different k therefore have no
  reference-independent phase difference. Phases are quoted at three references:
  * x0 = 20,000 1/cm, near the middle of the data, where phi is best measured;
  * x0 = R_inf = 109,737.316 1/cm, a universal atomic scale;
  * x0 = the spectrum's own ionization energy (NIST), a scale set by the atom itself.
* Reference-independent quantities: k, A, lambda = exp(2 pi/k), and phase differences between subsets at the same k.

## 2. Inventory

160 bins, Gaussian background sigma = 6 bins, linear drift, 2,500 k in [0.5, 80] (all unchanged).
Uncertainties: 1,000 simulated spectra with the fitted harmonic injected into the tuned Cox background, refitted with k
free within 3 of the fitted value. 68% intervals. They are conditional on the peak being real.

## 3. Primary test: joint frequency and phase in withheld data

Four contiguous blocks in ln(x) with equal line counts. For each block: choose k, phi and A by a full scan of the
other three blocks, freeze them, and score the withheld block with

    T = 2 [log L(baseline x frozen harmonic, same total) - log L(baseline)].

T4 is the sum over the four blocks. The entire procedure, search included, is repeated on every simulated spectrum:

* **Cox** (primary): the tuned correlated background;
* **completeness-aware**: slowly varying efficiency, Cox with s = 0.2, L = 0.1;
* **Poisson**: smooth background, independent lines.

10,000 simulations each. One p-value per spectrum, Cox, T4. Holm correction at 0.05 over all Tier A spectra.
A signature is **individually supported** only if it passes. All other tests are secondary and cannot rescue it.

The background is smoothed from the whole spectrum before splitting, in data and simulations alike.

## 4. Secondary tests

1. Frequency only: maximum of the scan.
2. Frozen-phase recovery: C4 = mean over blocks of cos(phase from the other blocks - phase refitted in the withheld block), at the frozen k.
3. Two halves: train on one, score the other, both ways.
4. Random halves of the lines, 5 splits, 2,000 Cox simulations. Random halves share the same clumps, so this measures
   persistence of the pattern, not periodicity; the simulations show how often clumps alone pass.
5. Multiplet halves: as 4, but a whole multiplet goes to one side. No simulation is available; descriptive.
6. Phase at the frozen k for: bins 120/160/200; sigma = 4, 6, 9, 12 bins; polynomial backgrounds of degree 5 and 7;
   the two largest line references; up to four lower configurations; delta J = -1, 0, +1. Groups need 200 lines.
   Phase errors use the overdispersed Poisson covariance.
7. Power of T4 for A = 0.26 (Fe II) and A = 0.5, at uniformly drawn k in [15, 60] and phase, 500 simulations, at p < 0.05
   and at the first Holm threshold.
8. Background sensitivity: T4 p under the five best-fitting Cox settings (2,000 simulations each).

Frequency, phase and joint statistics are computed from the same data. Their correlation under Cox is reported and
their p-values are never multiplied.

## 5. Relationships between atoms (Tier A)

* Spearman correlation of k and of A with: Z, ion charge, electron number, ionization energy, d electrons + f electrons
  in the ground configuration, principal quantum number of the valence shell, ground-state J, median wavenumber, spread of
  ln(x), number of lines. For the phase at the ionization-energy reference: circular-linear correlation with the same quantities.
  20,000 permutations; Holm over all of these tests.
* Same element, different charge, and equal electron number (isoelectronic): is the mean |k_i - k_j| of related pairs smaller
  than when k is shuffled among spectra?
* Control: the same procedure's k values when every spectrum is replaced by its Cox simulation.

## 6. Harmonics and WCT structure

Everything is fixed here; there is no further search over integers or constants.

* **Harmonic pairs.** k_i/k_j within 1% of p/q for coprime p, q <= 4. The number of matching pairs is compared with
  k values drawn from each spectrum's own Cox simulations.
* **Toroidal spectrum.** Flat torus with R^2/r^2 = 2: N(a,b) = a^2 + 2 b^2 = 1, 2, 3, 4, 6, 8, 9, 11, 12, ... A mode frequency is
  proportional to sqrt(N), so lambda = sqrt(N'/N). Only ratios of consecutive N up to 12 are allowed. In the scanned range these
  give k = 18.13 (sqrt 2), 30.99 (sqrt 3/2), 43.68 (sqrt 4/3), 62.62 (sqrt 11/9). Statistic: mean distance |k_i - nearest|, against
  the same Cox-simulated k values. Reported with and without Fe II, whose k was compared with sqrt(3/2) after it was known.
* **sqrt(3/2) alone.** Fixed-k test at k = 30.99 in every spectrum; and for Fe II, whether 30.99 lies inside the interval for k.
* Ideas that allow any k (projection by a free angle, free curvature) make no prediction. They are listed, not tested.

## 7. Survey

* **Download:** every ion for which NIST holds at least 1,000 lines.
* **Tier A:** at least 1,000 distinct lines between 200 and 2,000 nm. Enters all tests above.
* **Tier B:** 200 to 999 lines in that range, among ions downloaded for the rule above or already downloaded for
  `../expanded_spectra`. Includes H I, He I, Li I, Na I, Mg I and Ca I as simple controls. Same analysis, 2,000 simulations; reported, not counted in the
  Holm family or in sections 5 and 6.
* Ions already in `data/` use the repository's files.
* Fe II beyond 50,000 per cm is not downloaded or examined.

## 8. Gravitational-wave comparison

Frozen GWTC values: k = 9.7, phase 1.0982 (cosine-minus convention, x0 = 1 solar mass), lambda = 1.9112, amplitude 0.385.

* k = 9.7 tested in every spectrum at fixed k. The 6-bin background absorbs much of such a slow wave, so a miss means little.
* The solar mass is not a scale of the binary, so the GWTC phase is a unit choice in the same sense as x0 = 20,000 per cm.
  A V-test asks whether atomic phases (own ionization energy as reference) cluster at the GWTC value. It is reported as descriptive.

## 9. Predictions

A frozen prediction file is written for every spectrum that passes section 3, and for Fe II whatever the outcome, because its
region beyond 50,000 per cm is still untouched. The file fixes k, phase, amplitude, statistic and threshold.

All results are reported, including misses and underpowered spectra.
