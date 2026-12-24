# Protocol: does electronic configuration select the frequency?

Committed before any statistic below was computed and before any new line list was downloaded.
Starts from the corrected survey in `../atomic_signatures` (PR 14), which is not modified.

**Hypothesis.** Atoms have different notes, and one physical law, set by electronic configuration, says which note each has.
It is not assumed that atoms share a frequency.

Three claims are kept apart: (1) log-periodic structure exists; (2) its frequency depends on configuration; (3) WCT predicts that dependence.

## 0. Already seen

* Best k, phase and p-value of all 79 spectra. In particular the pattern that prompted this study: Ti I (3d2) 39.06, Fe II (3d6) 31.33, Co II (3d8) 30.24.
* PR 14 found no correlation of best k with d + f electrons, Z, charge, electron number or ionization energy (25 spectra).
* The stable 3d spectra are Ti I, Fe II, Co II and Cu II (3d10, 29.74), so the pattern is known to continue to Cu II. The unstable 3d spectra are
  known not to follow it by eye (for example Cr I 15.5, Mn I 68.1, Fe I 50.9).
* **Correction to PR 14.** Its report says every eligible NIST spectrum was used. That holds only for its own download rule (1,000 lines at NIST).
  About 80 more ions of stages I to IV have 200 to 999 lines at NIST and were never downloaded. Ni I is in `data/` and was not analysed. They are used below as blind targets.
* Ni II was scanned in the repository's older batch output, so it is not blind.

Fe II beyond 50,000 per cm stays unseen. Its frozen prediction is untouched. No frozen Ti I prediction exists in this repository or in `math`.

## 1. Spectra

* **d-block set:** elements 21-30, 39-48, 57 and 72-80, all scanned ions. n_d is the occupancy of the outermost d subshell in the NIST ground configuration (0 if none).
* **Discovery trio:** Ti I, Fe II, Co II. They suggested the pattern and are left out of the primary test.
* **Blind d-block targets:** Ni I, Co I, Zn I, Ti III, V IV, Fe IV, Ni IV, Sc IV, Y I, Zr III, Nb IV, Tc I, Ag II, La I, La II, W IV, Re IV, Pt I, Hg I, Hg II.
  Eligible with at least 200 distinct lines between 200 and 2,000 nm. Downloaded only after the predictions of section 6 are committed.
* **Reserve:** all other undownloaded ions (O I, N II, Si I, ...) are not touched.

## 2. Law test

Only the *best* k of a weak spectrum is mostly noise, and keeping only bin-stable spectra selects. So the test uses the whole curve of every spectrum.

For spectrum i let p_i(k) be the Cox p-value of the fixed-k statistic (4,000 simulations, 160 bins, tuned Cox background from PR 14) and x_i(k) = -2 ln p_i(k).

* **Linear law** in a property X: k = a + b X. Score T = max over (a, b) of the sum of x_i(a + b X_i), with k at both ends of X on a unit grid in [5, 79].
* **Harmonic law:** k = k0 n/j with integers n and j read off the configuration, k0 fitted (0.5% grid). A spectrum outside 5 to 79 scores 2, its expected value under noise.
* **p_structure:** the same maximization on Cox simulations. Claim 1 and 2 together.
* **p_config:** the same maximization with X shuffled among spectra, 4,000 shuffles. Claim 2: the law needs the right configurations.
* **Out of sample:** all ions of one element are left out, the law is fitted to the rest and scored on them. The same with one configuration family left out (rows 3d, 4d, 5d for the d-block; n_d group for the 3d row). p from Cox simulations.

**Primary test:** linear law in n_d, d-block set without the trio, p_config < 0.05 and p_structure < 0.05.

**Properties** (each one linear law, d-block set with the trio; and all 79 where defined; Holm over properties for p_config):
n_d; hole symmetry min(n_d, 10 - n_d); distance from half filling |n_d - 5|; ground L, S, J; multiplicity; Z; charge; electron number; ionization energy;
Slater effective charge of the outermost d or valence electron; hydrogenic spin-orbit scale Z_eff^4 / (n^3 l (l + 1/2)(l + 1)); d-line fraction (share of lines in which the d count changes);
share of spin-changing lines; mean d count of the lower levels.
**Catalogue controls**, same test: number of lines, median ln x, spread of ln x.

**Harmonic laws:** n from {Z, electrons, electrons outside the noble-gas core, n_d, 2S + 1, 2L + 1, 2J + 1}; j from {1, valence n, charge + 1, 2S + 1, L + 1}, only j <= 6 as in `_map.py`,
n and j not the same quantity. A spectrum with n = 0 or j > 6 scores 2. The best of all these laws is compared with the best on Cox simulations and on shuffled spectra.

Simple rank correlations of best k with every property are also reported (20,000 permutations), for all spectra and for stable ones only, with the selection caveat.

## 3. Phase

* **Common origin.** If different notes start from one point, some x0 exists at which all phases agree. Statistic: the largest resultant of phi_i + k_i ln x0 over x0 in [1e3, 1e6] per cm.
  Null: uniform random phases with the same k_i, 20,000 draws. Sets: d-block; the 25 main spectra; stable spectra.
* Fixed references: 20,000 per cm, R_inf, R_inf (charge + 1)^2, own ionization energy. Rayleigh tests, Holm.
* **The only element phase rule found in WCT code:** a phase linear in Z (dated 2026-02-06, its constants set there from nuclear data). Its source is not public; name and constants were removed from this file on 2026-12-24, nothing else was changed. Tested as written, at the first, second and fourth reference (V-test).

## 4. Conventional explanations

* **Structure-preserving null.** Every (configuration, term) of a spectrum is shifted by a normal random energy, sd 2,000 per cm, and all listed lines are recomputed. Multiplets, fine structure and
  selection rules stay; exact term energies are scrambled. 1,000 draws, spectra with levels for at least 80% of lines. If the observed peak is ordinary under this null, ordinary atomic structure is enough to make it.
* **Unlisted lines.** All E1-allowed transitions (parity change, delta J = 0, +-1, not 0-0) between the levels seen in the list, inside 5,000 to 50,000 per cm, without the listed ones. If their best k equals the observed one (within 2 sigma),
  the note sits in the level positions and not in the choice of listed lines.
* **Transition arrays.** Share of the peak's score contributed by each configuration change, for Ti I, Fe II, Co II, Cu II.

## 5. WCT derivation

The repositories are searched for any equation that turns a configuration into n, j, curvature, torsion, winding or phase. A rule found is tested as written. If none is found this is reported and nothing is invented.
Curvature, torsion, chirality and entropy enter only if an equation gives their value for an atom.

## 6. Predictions

Before the blind lists are downloaded, `predictions/` fixes for every blind target:

* **L1:** the straight line through the trio in n_d (least squares). This is the observation that prompted the study.
* **L2:** the best-scoring linear or harmonic law of section 2 on the whole d-block set, whatever its p-value. Exploratory.

Score: sum of x_i(predicted k) over the eligible targets, p from Cox simulations. **Validated** if p < 0.01. Also listed: hits, |best k - predicted| <= 2 sigma_k. One evaluation, no revision.
L2 is a prediction of a law only if it passed section 2; otherwise its test is reported as a check of an unsupported law.

## 7. Power

Waves with A = 0.26 and 0.5 following a random linear law in n_d (k at both ends uniform in [15, 60]) are injected into Cox simulations of the primary set and of the blind set. 200 sets each.

## 8. Classification, first that applies

1. `PROSPECTIVE_PREDICTION_VALIDATED`: L1 or a supported L2 validated on blind targets.
2. `WCT_SPECIFIC_SELECTION_DERIVED`: a rule derived from an existing WCT equation passes at p < 0.01.
3. `HARMONIC_SELECTION_SUPPORTED`: harmonic laws pass globally at p_config < 0.01 and p_structure < 0.01, and out of sample at p < 0.05.
4. `CONVENTIONAL_ATOMIC_EXPLANATION`: a configuration property passes (Holm) and a catalogue control does as well, or the structure-preserving null reproduces the peaks that carry it.
5. `CONFIGURATION_CORRELATION_ONLY`: a configuration property passes (Holm) and out of sample at p < 0.05.
6. `NO_CONFIGURATION_DEPENDENCE`: none, and power for A = 0.26 is at least 80%.
7. `INSUFFICIENT_EVIDENCE`: otherwise.
