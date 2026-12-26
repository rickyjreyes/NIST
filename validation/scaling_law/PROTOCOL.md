# Prospective test: protocol

Frozen before any of the lists below was opened. The commit that adds `predictions/tier_a.json` is the time stamp. Later changes are listed in `REPORT.md`, not here.

## 1. What is tested

**The law.** The recurrence frequency of an atomic spectrum is the interference frequency of its transition arrays. With N_a lines, mean m_a and width s_a of ln E in array a,

    D(k)  ~  | sum_a N_a exp(i k m_a - k^2 s_a^2 / 2) |^2 (1 - exp(-k^2 q^2 / 2))^2 ,      k* = argmax D,   lambda = exp(2 pi / k*)

q = 0.0863 is the width of the smooth background that the survey subtracts. For two arrays this is k* = 2 pi (m + d) / ln(E2/E1). The energies m_a follow from the
nuclear charge, the number of electrons and the configurations through the Schroedinger equation (Hartree-Fock with relativity; code in `atom.py`, `terms.py`). **No constant of the law is fitted to k.**
The full version replaces the Gaussian arrays by the calculated lines of each array. It is the primary version; the closed form is tested as well.

This is conventional atomic physics. The test asks whether it predicts k in advance. It is not a test of a new interaction.

## 2. Data

* The 335 lists of natural elements with 60 to 199 catalogued lines in `full_survey/inventory_small.csv`. Until the freeze only their line **counts** are used.
* **Only lists of which no line was ever in this repository count.** A search of all commits found parts of other lists: `data/<element>_lines.csv` (from the start of the project) holds some lines of every stage of Ti, Cr, Mn, Fe, Co and Ni, and Nb II, Nd I, Pd I, Pd II, Sm I and Ta II were downloaded for an earlier study. They are predicted as well, but reported apart and never part of an endpoint.
* Left out: elements beyond uranium (no ground state in the NIST table used here).
* **The reserved Fe II lines beyond 50,000 per cm stay reserved.** For singly charged ions the error of the theory (7% in E) limits predictions to k below about 14, and the k of Fe II is 31. The law makes no claim there, so there is no applicable protocol and the lines are not requested.
* Cleaning is that of the survey (`full_survey/fs_data.py`): no wavenumber, repeated wavenumber, outer 0.5% at each end. At least 50 usable lines and a range of at least 0.3 in ln E, else "too short".
* Scan: `fs_engine.Spectrum`, unchanged: 160 bins per decade, at least 3 cycles, k up to 80.

## 3. Two sets of predictions

**Tier A: the list is not used at all.** Known: Z, charge, number of lines. Arrays by rule for d-shell ions (nd^N, 3 <= N <= 9, charge >= 2), otherwise those of the nearest isoelectronic spectrum of the survey (`transfer.py`). Frozen: k, lambda, the curve, 68% and 90% sets for every list.

**Tier B: the names of the configurations are used, positions are not.** After tier A is committed the lists are downloaded. `prospective.py labels` reads the two configuration columns only, calculates the lines (`model.predict`) and writes k, curve and sets for every list whose arrays cover at least half of it. These are committed before `prospective.py evaluate` reads a wavenumber.

The sets come from p(k) ~ p0(k) exp(b s(k)): s = theoretical curve divided by its maximum, p0 = distribution of k over the survey, b = weight, one value for charge 0-1 and one for charge 2 and more.
**p0 and b come from short lists.** The highest peak of a list with 100 lines is noisier than that of a list with 1,000. Every survey list was therefore thinned at random, four times, to line counts drawn from those of the new lists (`thin.py`); p0 and all weights are the ones that do best there.

What this rehearsal leads us to expect (`thinned.json`; every element predicted from the others):

| | mean match, own | shuffled | gain per list, nats | 68% sets hold | 90% sets hold |
|---|---|---|---|---|---|
| neighbour (tier A) | 0.135 | 0.045 | 0.06 | 65% | 90% |
| d-shell rule (tier A) | 0.34 | 0.15 | 0.32 | 58% | 79% |
| names (tier B) | 0.206 | 0.039 | 0.17 | 68% | 91% |

For charge 0 and 1 the best weight in tier A is 0: from Z, charge and line count alone the theory knows nothing about the best k of neutral and singly charged atoms. Their sets are those of p0.

## 4. Endpoints

| | Endpoint | Test | Passes if |
|---|---|---|---|
| **A1** | Tier A: mean correlation of the observed curve with the predicted curve of the same spectrum | 20,000 random pairings of predictions and lists | p < 0.01 |
| **B1** | Tier B: the same | the same | p < 0.01 |
| A2, B2 | The match exceeds that of smooth lists with the same envelope and range | sign flips over spectra | p < 0.01 |
| A3, B3 | The best k: gain = sum of ln p(k)/p0(k) | k drawn from p0 | gain > 0 and p < 0.05 |
| A4, B4 | 90% sets hold the observed k | binomial | share between 0.80 and 1 |
| B5 | The match rises with the charge, because the error of the theory falls | permutation | p < 0.05 |

A1 and B1 are primary. **The law is rejected as a predictive law if B1 fails, and rejected as a prediction from Z, charge and line count if A1 fails.** If A3 or B3 fails, the curve is predicted but the single best k is not, and the report has to say so. If A4 or B4 fails, the intervals are wrong.

## 5. Rivals, with constants fixed on the survey

The laws of `candidates.py` are applied to the new lists with the constants in `tier_a.json`: the WCT frequency 4 pi / ln(3/2), whole turns in the range of the list, confinement between shell radii or between nucleus and atom, harmonics of one base frequency, one free frequency for all, coverage, power laws in Z, charge, electron number, ionization energy, effective charge and radius, neighbours, hydrogen and Slater arrays, Hartree-Fock energies without widths, the closed form.
Not repeated: two variants of the main law (strongest lines overall; average over the energy error) and the closed form with measured means and widths, which uses positions and is a description, not a prediction.
On the survey none of the WCT forms gained more than 0.3 nats over 242 spectra. So that they and all other rivals get a fair chance, every law is also scored with the best weight in hindsight, with the same choice allowed in the simulated lists.
A rival counts as supported if its gain is positive with p < 0.01 after Holm correction.

## 6. Rules

One evaluation. No list is dropped after its positions are read. Failures are reported like successes. `prospective.py` refuses to download before tier A is committed, and to evaluate before tier B is committed; it checks the hashes of the code and of the predictions. The whole chain was rehearsed on survey lists before the freeze.
