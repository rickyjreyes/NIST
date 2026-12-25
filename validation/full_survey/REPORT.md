# All 255 NIST spectra: result

> **Reading note, 25 December 2026.** P1 (one frequency for all atoms) and P2 (one lasting frequency per atom) are auxiliary hypotheses of this study. They are not claims of the author of WCT, whose relation gives every system its own k. Their failure says nothing about that relation. See [`HYPOTHESES.md`](../HYPOTHESES.md). Numbers are unchanged.

**No spectrum is validated. No universal frequency was found, and no atom's own frequency carries over to new lines.**
Two rules did pass on spectra nobody here had scanned, and both are ordinary physics: ions with the same electrons have slightly similar frequency curves, and the strength and
coherence of a wave follow from how the groups of lines happen to add up.

Protocol outcomes: `FREQUENCY_LAW` through P4 alone, which the protocol labels ordinary atomic scaling, and `COHERENCE_LAW`. The rules, the data cuts and the five predictions were frozen in
[`PROTOCOL.md`](PROTOCOL.md) before any unseen list was downloaded. A paper-style account is in [`MANUSCRIPT.md`](MANUSCRIPT.md).

## 1. What was analysed

| | |
|---|---|
| NIST holdings | 118 elements, 110 with lines, 1,079 spectra, 296,998 lines (300,833 with 14 isotope lists) |
| Eligible, at least 200 catalogued lines | 255 spectra, 249,880 lines |
| Retrieved | 246,789. The 3,087 missing Fe II lines are the reserved ones; 4 more are missing in Be III |
| Excluded | 14,476 at a wavenumber already listed, 2,094 in the outer 0.5% at each end |
| Analysed | 255 spectra, 230,219 lines. 13 have fewer than 200 usable lines and are left out of every test, which leaves **242** |
| Simulated spectra | 38.4 million, none rejected; 194,600 checked against a full-resolution scan, no mismatch |

Every spectrum is listed in [`inventory.csv`](inventory.csv), and the 824 with too few lines and the 14 isotope lists in [`inventory_small.csv`](inventory_small.csv).

## 2. The five frozen predictions

![predictions](figures/fig5_predictions.png)

| Prediction, on unseen data | Result | p | Passes (p < 0.01) |
|---|---|---|---|
| **P1** One frequency for all atoms, k* = 30.99248 (auxiliary) | 147 spectra, beats 63% of other frequencies, 95% needed | 0.29 | **no** |
| **P2** Each atom's own frequency and phase go on beyond 50,000 per cm | 35 spectra, not one below p = 0.05 | 0.33 | **no** |
| **P3** Higher peaks than clumping gives | 148 spectra, 14 below 0.05 | 0.034 | **no** |
| **P4** Ions with the same electrons have similar curves | 150 pairs, mean correlation 0.12 against 0.05 | 0.0001 | **yes** |
| **P5** Strength of the wave from random addition of transition arrays | 128 spectra, rank correlation 0.57 with line count removed, median ratio 0.92 | 0.00005 | **yes** |
| **P5b** The same number says which spectra are coherent | 63 spectra, rank correlation 0.37 | 0.0015 | **yes** |

**Could the failures have been successes?** Yes, these tests had power (`fs_checks.py`, written after the result):

* P1 would have passed in 86% of trials if every spectrum carried a wave of A = 0.15 at k*, in 31% at A = 0.10, and hardly ever at 0.05. A universal wave weaker than about 0.1 is not excluded.
* P2 would have passed in all trials if the frozen waves went on at full strength, and in 90% at half strength.

**Is P4 real?** The wave-free copies do not show it (p = 0.78 and 0.35). It stays when labels are shuffled only among ions with windows of similar length (p = 0.0002) and without the helium-like ions (p = 0.003). It is a weak
similarity, and it is what the nuclear charge does to energy levels: multiplying all energies by one factor moves the pattern along ln x without changing k.

## 3. Significance of single spectra

![significance](figures/fig1_significance.png)

Against the clumped (Cox) background, 21 of 242 spectra are below p = 0.05 and 9 below 0.01. The wave-free copies, put through the same procedure, give 5.5% and 1.9%, or about 13 and 5. The small excess is P3, which missed its threshold.
Eight stable spectra are candidates; **none meets all conditions**:

| Spectrum | Lines | k | Cycles | Cox p | Corrected for 242 | Holdout p | Cox model adequate | Remark |
|---|---|---|---|---|---|---|---|---|
| Pt VIII | 353 | 15.93 | 3.4 | below 1.8 x 10^-7 (0 of 20,000,000) | 1.2 x 10^-5 | 0.95 | no | three groups of lines |
| Pt VII | 759 | 17.04 | 3.6 | 4.1 x 10^-5 (80 of 2,000,000) | 0.0098 | 0.99 | no | three groups of lines |
| Zr I | 455 | 45.23 | 9.5 | 0.00017 (33 of 200,000) | 0.041 | 0.001 | yes | open, see below |
| Pt VI | 1,387 | 18.70 | 3.8 | 0.00053 (105 of 200,000) | 0.13 | 0.22 | no | three groups of lines |
| Hg II | 546 | 32.89 | 13.0 | 0.0018 (35 of 20,000) | 0.43 | 0.01 | yes |  |
| Nb I | 505 | 25.89 | 5.5 | 0.002 (39 of 20,000) | 0.47 | 0.88 | no | no level assignments |
| Ca III | 667 | 30.98 | 19.0 | 0.0055 (10 of 2,000) | 1 | 0.44 | yes | partly from line groups |
| Kr III | 838 | 17.68 | 8.1 | 0.0055 (109 of 20,000) | 1 | 0.016 | yes |  |

**Against clumping, Pt VIII is above 5 sigma, and Pt VII, Zr I and Pt VI are above 3.** None of 20,000,000 clumped spectra had a peak as high as that of Pt VIII (p below 1.8 x 10^-7, 95% bound). **This is not a detection of a wave.** For the three platinum ions the clumping
model fails its adequacy check, so the numbers say only that these lists are not random clumps. The next section shows what they are. The waves also fail to predict lines held back (p = 0.22, 0.99 and 0.95).
**Under an adequate clumping model only Zr I passes 3 sigma, and nothing passes 4.** The historical test against independent lines puts 159 of 242 spectra above 3 sigma. It says that lines come in groups, which is true of nearly every atom.

### Platinum is explained by its shells

![platinum](figures/fig11_platinum.png)

Pt IV to VIII have two groups of lines, 6s to 6p and 5d to 6p, with an almost empty gap between them, and the first group is double. Replace each group by one or two smooth bumps, with nothing repeating in them, and the scan returns the same k in
89 to 100% of simulations, at full height for Pt V to VIII (0.93 to 1.20 of the real one) and about half for Pt IV. The distance between the two halves of the first group grows overall with charge, from 14,600 to 30,900 per cm, as fine-structure splitting of the 6p electron
would. The wave is a ruler laid on three bumps, over fewer than five cycles. It fails the holdout for that reason. The same check returns the k of Ag II in 86% of simulations at full height.
It does not reproduce Fe II, Co I, Hg II or Kr III, and gives Ca III the right k (63%) at 40% of the height. This check was designed after seeing the platinum lists and describes them; it is not a prediction.

### Zr I is the one open case

k = 45.23 at all three binnings, unchanged when any eighth of the lines is removed, the same in the lower and upper half (11 degrees apart in phase), holdout p = 0.001, and p below 0.0002 under every model that applies, all of them adequate (sources: 64 of 2,000,000).
Corrected for 242 spectra it is **0.041, so it is not established**; the cautious p is 0.05. All 455 lines come from one source and carry no configurations, so the shell explanation cannot be tested here. An independent, labelled Zr I line list would settle it.

## 4. Frequency stability and coherence

![coherence](figures/fig3_coherence.png)

* **Fe II is not the most coherent spectrum.** Two random sets of 200 lines agree on the frequency in 6% of cases in Fe II, against 100% in Pr II, 99% in Pt VII, 97% in Zn I and 94% in Ga IV. Fe II reaches 99% at 4,000 lines because it has so many.
* **Th I never settles:** 2 to 7% at any size up to 6,000 lines.
* Clumped copies of a spectrum also agree with themselves. 22 of 242 spectra agree more than their copies at p < 0.05, where 12 are expected. For Fe II p = 0.21.
* **One mechanism covers both ends.** Few narrow groups of lines give one strong frequency; many broad ones cancel. That is P5b, ordinary wave addition. Fe II is 1.7 times as strong as the rule says, and the typical scatter is a factor of 1.4. Th I has too few labelled lines for a prediction; Th II fits (0.090 against 0.079).

![interference](figures/fig4_interference.png)

## 5. Physical properties

![correlations](figures/fig8_correlations.png)

Most correlations with atomic properties also appear in the wave-free copies, so they come from the size and span of the lists. After line count and span are removed, three of them stay below 0.05 corrected, all with k and all exploratory:

| Best frequency against | rho | rho, line count and span removed | p corrected | rho in wave-free copies |
|---|---|---|---|---|
| effective number of transition arrays | +0.44 | +0.35 | 0.037 | -0.02 |
| effective number of configurations | +0.41 | +0.37 | 0.041 | -0.03 |
| fine-structure splitting | -0.46 | -0.34 | 0.045 | -0.17 |

More groups of lines lie closer together and give a higher frequency. That fits the mechanism of section 4. It has not been tested on new data, and no unseen NIST spectrum with 200 lines is left to test it on.

**Ions.** The best frequency of one ion does not predict that of its neighbours: within 1.0 of each other in 5% of same-element pairs (4% by chance) and 9% of same-electron pairs (4%, p = 0.03). Matrices: [`matrices/`](matrices).

![ions](figures/fig7_ions.png)
![isoelectronic](figures/fig10_isoelectronic.png)
![periodic](figures/fig6_periodic.png)
![response](figures/fig2_response.png)

## 6. Correction to the earlier studies

![calibration](figures/fig9_calibration.png)

**The clumping test of pull requests 12, 14 and 15 was too lenient.** On simulated spectra without a wave it gave false alarms in 12 to 23% of cases at a nominal 5%. The version used here gives 5 to 8%. Same window (5,000 to 50,000 per cm) and same lines (for Fe II 533 more, between 5,003 and 5,720 per cm, which the first data file did not hold), new test:

| | Fe II | Co I | Cu II | Ag II | Co II | Ti I |
|---|---|---|---|---|---|---|
| Earlier p | 0.061 | 0.0006 | 0.28 | 0.011 | 0.24 | 0.0031 |
| **Corrected p** | **0.23** | **0.066** | **0.047** | **0.041** | **0.36** | **0.21** |

None is below 0.01, before any correction for the number of spectra. The "weak lead" at k* in PR 14 (p = 0.008) used the same lenient test, and did not return in 147 new spectra (P1). The earlier files are unchanged. The 5.327 sigma of Fe II stands as what it always was:
a rejection of independent lines, not evidence of a physical wave.

## 7. WCT

* k* = 4 pi/ln(3/2) fails its test (P1).
* **Obstruction.** An equation without a scale has a solution x^(ik) for every k. Boundaries select k = n pi/ln(b/a), so each atom needs a physical ratio b/a. The WCT repositories supply none for atoms, and any k can be reached by choosing b/a afterwards. Torus modes give
  sqrt(3/2) only once two modes are picked by hand. Curvature, winding and chirality fail at the same step: none names the quantity that tells iron from thorium.
* What works, P4 and P5, needs no WCT. Five identities behind them are checked in Lean (`lean/Coherence.lean`); they are about sums of waves, not atoms.
* What would change this: an equation that gives b/a, or k, from known atomic numbers, written down before looking.

## 8. Limits

* **One weak spectrum can hide.** For a wave of A = 0.40 the median chance of a detection at p = 0.01 is 10%. "Not validated" does not mean "no wave" for a single atom. The population tests are the strong ones.
* NIST lists are what people measured and classified. Coverage differs by element and range.
* The copies were run 2,000 times each, so their p-values stop at 0.0005.
* Random halves of one list are not independent evidence.

## 9. Changes after the freeze

* **Repeated header rows.** NIST repeats the column names inside a list where it changes from vacuum to air wavelengths. They were first read as lines at 1 per cm. Fixed before any scan.
* **Test script.** `fs_prospective.py` stopped with an error before giving any result, because electron counts were read as column names. Two lines were changed, this one and the table of ionization energies, which lacked the highly charged ions. No rule or threshold changed.
* **Ga VII** spans 0.12 decades and holds a single independent frequency. The adequacy check failed on it and was fixed. Its frequency is not resolvable.
* **Deep runs.** The frozen rule gives 20 million trials only to spectra that reach 200,000 with an adequate Cox model, and none did with fewer than 10 exceedances. The platinum ions and the source model of Zr I were run further as an addition (`fs_deep.py`).
* **Correction for 242, not 255.** The 13 spectra with fewer than 200 usable lines are not tested, so they are not counted. With 255 the corrected p of Zr I is 0.043 and that of Pt VII 0.0103. No verdict changes.
* Written after the scans: `fs_properties.py`, `fs_summary.py`, `fs_matrices.py`, `fs_figures.py`, `fs_bumps.py`, `fs_checks.py`, `fs_old_window.py`, `fs_deep.py`. The controlled correlations in section 5 are additions.
* Before the freeze, 681 rows of Be II were fetched as a download test and three were seen.
* **The Fe II lines beyond 50,000 per cm were not requested, seen or used.**

## 10. Files

| Deliverable | File |
|---|---|
| Inventory | `holdings.csv`, `inventory.csv`, `inventory_small.csv` |
| Ranking and significance under every null | `ranking.csv`, raw counts in `simulations.json`, `deep.json` |
| Coherence ranking | `coherence.csv` |
| Frequency-response curves | `curves/<ion>.npz` (k; 120, 160, 200 bins; local p) |
| Full result of a spectrum | `results/<ion>.json`, copies in `twins/<ion>.json` |
| Ion matrices | `matrices/` |
| Properties and correlations | `properties.csv`, `correlations.csv`, `relations.json` |
| Predictions and their result | `PROTOCOL.md`, `predictions/own_notes.json`, `prospective.json`, `checks/` |

Reproduce:

```
python holdings.py; python fetch.py --all; python fs_data.py        # inventory and lists
python fs_calibrate.py; python fs_freeze.py                          # tuning and frozen notes
python fs_run.py; python fs_twins.py; python fs_deep.py              # about 4 hours on 4 cores, resumable
python fs_prospective.py; python fs_checks.py; python fs_bumps.py; python fs_old_window.py
python fs_properties.py; python fs_summary.py; python fs_matrices.py; python fs_figures.py
```
