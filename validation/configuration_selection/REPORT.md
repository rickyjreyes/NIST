# Does electronic configuration select the frequency?

> **Reading note, 25 December 2026.** A shared or a constant frequency is an auxiliary hypothesis, not a claim of the author of WCT. See [`RESEARCH_SCOPE.md`](../../RESEARCH_SCOPE.md). Numbers are unchanged.

**Outcome: `NO_CONFIGURATION_DEPENDENCE`** (first rule of `PROTOCOL.md` section 8 that applies).

The fall from Ti I to Fe II to Co II does not extend to the other transition metals. No configuration property, harmonic assignment or phase rule
tested here predicts the frequencies, and a blind test on 15 spectra not analysed before found no match.

**Limit of this result.** It covers laws that are a straight line in one property, or k = k0 n/j. The test finds a d-electron line 92% of the time if every spectrum carries a wave
as strong as A = 0.26, 80% if half do, and 21% if a quarter do. A law obeyed by only a few atoms would be missed. So this does not show that no law exists.

## The three claims

| Claim | Result |
|---|---|
| 1. Log-periodic structure exists | Not settled here. PR 14 stands: `INSUFFICIENT_EVIDENCE`, a few spectra stand out, none is conclusive after correction |
| 2. Its frequency depends on configuration | Not found |
| 3. WCT predicts the dependence | No WCT equation gives a prediction to test, except one phase rule, which fails |

## 1. The pattern in d electrons

![d occupancy](figures/fig1_d_occupancy.png)

| Test, linear in n_d | Spectra | p, any structure | p, right configurations |
|---|---|---|---|
| **Primary: d-block without Ti I, Fe II, Co II** | 32 | 0.54 | **0.91** |
| 3d row | 17 | 0.72 | 0.83 |
| 3d row without the trio | 14 | 0.66 | 0.06 |
| d-block with the trio | 35 | 0.16 | 0.53 |

The 3d row without the trio gives the smallest value, 0.06. Its best line also falls, but from 77 to 30, about 3.4 times as steeply as the line through the trio.
The spectra do not support it either: structure p = 0.66, and p = 0.74 on elements left out.

Ti I, Fe II, Co II and Cu II are the four 3d spectra of the original survey whose peak stays put when the binning changes. Among the others are Cr I 15.5, Mn I 68.1 and Fe I 50.9.
Three points falling in order is common: any three different numbers are in falling order one time in six.

## 2. Other properties

Fifteen properties were tested on the d-block and thirteen on all 79 spectra: shell filling, electron-hole symmetry, distance from half filling, L, S, J, Z, charge, electron count, ionization energy, screened charge,
spin-orbit scale, and three properties of the actual transitions. Multiplicity is 2S + 1, the same linear law as S, so it is not counted twice.

* After correction for the number of properties, **none passes** (smallest corrected p = 0.24, ground-state J on all 79; uncorrected 0.018).
* That J law was written down before the blind download, as an extra. On the blind spectra it gives p = 0.45.
* The strongest rank correlation is with the **catalogue, not the atom**: spectra with more listed lines have lower best k (rho = -0.34, p = 0.002, all 79). No atomic property passes.
* Spin-orbit scale has a held-out p of 0.02 on the d-block, uncorrected. Shuffling the spin-orbit values does as well (p = 0.41), so that score reflects a shared frequency near 31, not spin-orbit coupling.
* Same outer configuration in different rows (for example Cu II 29.7 and Ag II 29.6): over 92 such pairs, no closer than shuffled (p = 0.29). Post hoc.

![periodic table](figures/fig3_periodic_table.png)
![Z and stage](figures/fig2_Z_and_stage.png)
![hole symmetry](figures/fig4_hole_symmetry.png)

## 3. The harmonic map

`geometry_of_resonance/SM_Spectrum/_map.py` (at 9c7664f) computes a **particle mass** for each h = n/j, with n = 1 to 123 and j = 1 to 6, from three fitted formulas with 29 constants.
Its curvature, topology, entropy, chirality and inertia terms are functions of n alone. Each Standard Model particle is then placed at the nearest mass. It contains no atom, no configuration, no wavenumber and no phase.
Using n/j as a ratio of log frequencies is therefore an added assumption.

With n and j read from quantum numbers (33 laws, one fitted k0 each, no free choice of integers):

| Set | Best law | p, right configurations | p, elements left out |
|---|---|---|---|
| d-block | n = electrons, j = 1 | 0.59 | 0.34 |
| All 79 | n = 2J + 1, j = 2S + 1 | 0.17 | 0.20 |

Isoelectronic pairs are no closer to simple ratios than shuffled spectra (p = 0.18, 40 pairs, post hoc). N(a, b) = a^2 + 2b^2 was not searched again: no rule was found that gives a and b for an atom.

![harmonic map](figures/fig6_harmonic_map.png)
![isoelectronic](figures/fig5_isoelectronic.png)

## 4. Is there a WCT rule for atoms?

The `geometry_of_resonance`, `wct-lean`, `wct-sympy` and `math` repositories and unpublished WCT code were searched for an equation that turns a configuration into n, j, curvature, torsion, winding or phase. **None was found.**

* `geometry_of_resonance/docs/cross_domain/SECTOR_ASSIGNMENT_AUDIT.md` states that element and ionization stage alone do not select the winding.
* Unpublished code has a phase linear in Z, with constants set from nuclear data. Tested as written it fails (smallest corrected p = 0.30). Its constants are not given here.

Curvature, torsion, chirality, entropy, Möbius holonomy, double cover and winding therefore have no value for an atom that could be tested, and none was invented.
Scalar winding, Möbius reversal and spinor rotation are not identified with each other here. That is the missing step: **without such an equation the data cannot test WCT on this question.**

## 5. Phase

No common starting point aligns the phases (p = 0.66 d-block, 0.22 main 25, 0.50 stable). At fixed references the smallest corrected p is 0.11 (d-block at 20,000 per cm).
Since neither k nor phase follows the configuration, no joint relation for k, phase and amplitude was derived.

![phase](figures/fig8_phase.png)

## 6. Ordinary atomic structure

![models](figures/fig9_model_comparison.png)

* **Shifted terms.** Moving every term by about 2,000 per cm while keeping fine structure and selection rules reproduces the observed peak in 37 of 57 spectra. It does **not** in 20,
  including Fe II, Co II, Cu II (p = 0.001 each, the smallest possible) and Ti I (0.007). Moving whole configurations as blocks (post hoc) leaves 12, among them Fe II, Co II and Ti I. Cu II is then ordinary (0.20).
  So those peaks depend on the exact term energies. That is still atomic structure, not evidence for another mechanism.
* **Unlisted transitions.** Allowed lines missing from the list have the same best k in only 2 of 57 spectra (Ti I and O IV), about the 2.3 expected by chance.
  For Fe II and Co II the unlisted lines peak elsewhere (24.2 and 14.1), so their notes depend on which lines are in the catalogue. Ti I is the one tested case among the trio where the note is also in the unlisted lines.
* **Transition arrays.** In Fe II and Co II the largest contributions come from 4p to 4d, 4d to 4f and 4f to 5g lines, in which the number of 3d electrons does not change.
  In Ti I the largest is 4d to 4f, followed by lines in which a 3d electron moves to 4p, or 4s to 4p.

WCT and the standard properties were compared with the same spectra, the same held-out elements and one or two fitted numbers per law. Neither predicts.

## 7. Blind test

![blind test](figures/fig7_blind_test.png)

Predictions for 20 ions were committed in `b956bc2` before 19 of the lists were downloaded (Ni I was already in `data/`, unanalysed). Fifteen had at least 200 lines. One evaluation, no revision.

| Law | Score (noise) | p | Within 2 sigma |
|---|---|---|---|
| **L1**, line through Ti I, Fe II, Co II | 28.5 (30.0) | **0.54** | 0 of 15 (0.9 by chance) |
| L2, best d-block law (J) | 43.5 (30.0) | 0.047, needed 0.01 | Y I, Ag II |
| L3, best law on all 79 (J), extra | 30.4 (30.0) | 0.45 | Ti III, Y I |

If L1 were true with waves of A = 0.26 in all 15, the test would have passed in all of 1,000 simulated cases. L2 is nearly flat (29 to 32); its low p comes from Ag II alone.

**No predictions are registered for further spectra.** No law survived, so there is nothing to predict from. The unseen ions and the Fe II lines beyond 50,000 per cm remain untouched.

### Side results, post hoc

* **Co I** has the clearest peak of the new spectra: k = 47.96, the same at three binnings, p = 0.0006 with 100,000 simulations, holdout p = 0.009. Corrected for 94 spectra it is 0.06.
* **Ag II** peaks at 29.6 (p = 0.011) but fails the holdout (0.68).
* The shared-frequency lead of PR 14 at 30.992 gives p = 0.08 on the 15 new spectra and 0.50 without Ag II. It is not confirmed.

## 8. Lean

`lean/ConfigurationSelection.lean` compiles with Lean 4.23.0 and Mathlib, using only `propext`, `Classical.choice` and `Quot.sound`. It proves limits, not physics:

1. A straight line in d electrons that is also electron-hole symmetric is constant.
2. If two systems share all labels but not the frequency, no function of those labels gives the frequency.
3. Any finite set of frequencies in rational ratio is a set of whole-number harmonics of one base, so an unrestricted assignment always succeeds.
4. Two waves of different frequency always agree in phase at some reference, so one matching pair proves nothing.

Parity and winding theorems for atoms were not written, because no atomic winding is defined.

## 9. Corrections, deviations and gaps

* **Correction to PR 14.** Its report says every eligible NIST spectrum was used. That is true only for its 1,000-line download rule. About 80 more ions of stages I to IV have 200 to 999 lines.
* No frozen Ti I prediction exists in this repository or in `math`; only Fe II has one.
* Harmonic laws used 1,000 shuffles, and 1,000 simulations for left-out elements, instead of 4,000. Their p-values are far from any threshold.
* Power was computed for the primary set as frozen. For the blind set, waves were placed at the L1 frequencies rather than along random lines.
* The block-shift null, partial power, isoelectronic ratios, same-configuration pairs and Co I follow-up were added after seeing results.
* Transition properties need line labels, which NIST lacks for 7 of the 35 d-block spectra.
* Configuration mixing is not quantified: the line lists carry only leading labels, not mixing percentages.
* No manuscript was drafted, because no relation was found. Nothing was sent to Zenodo.

## Files

`PROTOCOL.md` rules, `configuration_inventory.csv` all 79 spectra, `predictions/` frozen registry, `data/` new NIST lists, `laws.json`, `ranks.json`, `phases.json`, `structure.json`, `power.json`,
`blind_targets.json`, `blind_result.json`, `blind_power.json`, `followup.json`.

Rerun in this order: `config.py`, `curves.py`, `laws.py power`, `laws.py`, `phases.py`, `structure.py`, `blind.py tune`, `blind.py evaluate`, `blind_power.py`, `followup.py`, `ranks.py`, `figures_configuration.py`.
