# Do atomic spectra carry their own log-periodic signatures, and are they harmonically related?

> **Reading note, 25 December 2026.** "One frequency 30.99 in every atom" and "one stable frequency per atom" are auxiliary hypotheses, not claims of the author of WCT. See [`RESEARCH_SCOPE.md`](../../RESEARCH_SCOPE.md). Numbers are unchanged.

79 NIST spectra, H to U. Rules: [PROTOCOL.md](PROTOCOL.md) and [PROTOCOL_HARMONICS.md](PROTOCOL_HARMONICS.md), both committed before the
statistics they govern. Corrections: [CORRECTIONS.md](CORRECTIONS.md). All numbers per spectrum: [inventory.csv](inventory.csv).

## Result: `INSUFFICIENT_EVIDENCE`

* **No spectrum has an individually confirmed signature.** Fe II comes closest in the main test (p = 0.016, or 0.41 after correcting for 25 spectra).
* **The registered prediction k = 30.99 is neither confirmed nor refuted.** None of the 62 new spectra has a peak strong enough to count.
* **No harmonic family fits better than clumped noise** (p = 0.21).
* **One weak lead.** Taken together, the 62 new spectra lean towards the predicted frequency (p = 0.006 to 0.008). It is not a confirmation; see below.
* The label is "insufficient" and not "no organization" because the tests could miss real effects. If a typical spectrum carried a wave as
  strong as Fe II's, the main test would notice it (p < 0.05) only about 3 times in 10. The full harmonic map would be detected 47% of the time.

![Best frequency of all spectra](figures/audit1_landscape.png)

## 1. Does each atom have its own frequency and phase?

**Main test.** Learn frequency, phase and strength from three quarters of a spectrum, freeze them, and predict the rest. Repeat
the whole procedure on clumped (Cox) noise. 25 spectra with at least 1,000 lines count.

| Spectrum | k | p | p corrected for 25 |
|---|---|---|---|
| Fe II | 31.33 | 0.016 | 0.41 |
| Ti I | 39.06 | 0.039 | 0.95 |
| C I | 34.70 | 0.082 | 1 |
| Co II | 30.24 | 0.19 | 1 |
| other 21 | | above 0.29 | 1 |

Two of 25 below 0.05 is close to what chance gives (1.25). Against smooth Poisson noise Fe II, Ti I and C I would all pass, which shows
that the answer depends on how clumping is modelled.

![Holdout test](figures/fig1_holdout.png)

**Phase.** Each spectrum does have a fitted phase, but a phase can be compared between spectra only after choosing a reference wavenumber.

* Changing bins or background barely moves it (Fe II: at most 9 degrees). So the fit is stable; that does not make the wave real.
* It does depend on which lines are used. In Fe II the two largest sources differ by about 80 degrees (p = 1e-6 for equal phase), and lower
  configurations differ (p = 0.001). Co II, V II and Cu II show the same. One wave shared by the whole atom would not do that.
* No common phase was found at Fe II's frequency.
* Frequency and phase significance come from the same data and are never multiplied.

![Phases](figures/fig2_phases.png)
![Phase stability](figures/fig6_phase_stability.png)

## 2. The registered prediction, k* = 4π / ln(3/2) = 30.992

A new spectrum counts if its peak is the same at three binnings and has p < 0.0004. **None qualifies.** Kept separate, as registered:

| Question | Result, 62 new spectra |
|---|---|
| Free frequency: any strong peak? | smallest p = 0.020 (Sm II); after correction 1 |
| Fixed frequency: anything at k*? | smallest p = 0.002 (Re I); after correction 0.12 |
| Agreement within 2σ, stable peaks | 2 of 28: Hf II (p = 0.64) and Re I (p = 0.042) |
| Free frequency, all combined (Fisher) | p = 0.015 |
| Fixed frequency, all combined (Fisher) | p = 0.008 |

Fe II is consistent with k* once clumping is allowed for (68% interval 30.88 to 31.61). It cannot confirm k*, since k* was matched to it.

![Prediction](figures/audit5_prediction.png)

### The weak lead near k = 31

The combined fixed-frequency p of 0.008 was a planned number, so it deserves a fair reading. These follow-up checks were added **after** seeing it (`controls.py`):

* For: of all fixed frequencies, the 62 new spectra jointly prefer k = 31.33, the grid point where Fe II peaks. Fe II is not among them.
  Eight of the 31 stable peaks lie between 30 and 35, where noise puts about 2.7 (p = 0.027 allowing for all bins). Two of the eight, Fe II and Co II, were known before.
* Against: scanning every k in noise gives an equally high joint peak somewhere 15% of the time.
* Against: phases at that frequency are not aligned (p = 0.33 and 0.09 in the two groups below).
* Against: 23 of the 62 lists come mainly from one compilation (NIST reference L3475). They give p = 0.014, the other 39 give 0.067. Lists with one source are not
  independent, and combining p-values assumes that they are.
* Against: most stable spectra peak elsewhere. "All at k*" describes them far worse than "each has its own" (log score -90 against 0).

A systematic effect shared by the lists, or a noise model that is slightly too smooth, would look the same. Every NIST spectrum that met the
eligibility rule has now been used, so a fair test needs new data.

![Clustering](figures/audit6_clustering.png)

## 3. Harmonic families

The map h = n/j comes from `geometry_of_resonance/SM_Spectrum/_map.py`, a fitted formula for particle **masses**. It contains no spectral frequency.
Using k = k0 h is an added assumption.

| Family | Fitted k0 | Levels in 5 to 80 | p | Chance to detect if true |
|---|---|---|---|---|
| full map n/j | 14.0 | 57 | 0.21 | 47% |
| harmonics n | 5.6 | 14 | 0.63 | 100% |
| subharmonics 1/j | 63.2 | 6 | 0.05 | 100% |
| odd n | 6.5 | 6 | 0.89 | 100% |
| even n | 5.2 | 7 | 0.14 | 100% |
| half-integer n + 1/2 | 7.0 | 11 | 0.52 | 100% |

Overall p = 0.21, allowing for the choice of family and k0. "If true" means every stable spectrum follows the family.

* **The full map fits because it is dense.** Random level sets of the same size with the same freedom to rescale do as well 18% of the time; the rule asked for 5% or less.
* **Out of sample it fails.** Family and k0 chosen from the other spectra predict the left-out one worse than no pattern (log score -5.6; p = 0.71).
* With the narrower (profile) errors, p = 0.049 and 99% of random sets are beaten. That was a sensitivity check and misses the 0.01 rule.
* With k0 fixed at k*, harmonics give p = 0.0015. This is the same excess near 31 again, and its score is still far below "no pattern" (-62).

![Harmonic map](figures/audit3_harmonic_map.png)

**The proposed mechanisms are not interchangeable**, and the data select none.

| Mechanism | What it would imply | Status |
|---|---|---|
| Toroidal winding | mode numbers N = a² + 2b²; k* from N = 6 and 4 | spectrum proven in `math`; the step to atomic lines is assumed (`math` PR 124: `NOT_ENTAILED`) |
| Möbius sign flip, spinor double cover | half-integer winding | standard mathematics; in no WCT equation found in the public repositories |
| Curvature shift | small offsets from exact ratios | no equation gives a size, so it was not fitted |
| Harmonic, subharmonic | n or 1/n times a base | labelled HYPOTHESIS in the WCT ledger |

Lean proofs of the two identities added here are in [`lean/`](lean/HarmonicScale.lean): multiplying k by h takes the h-th root of λ, and a sign flip after one circuit means half-integer winding.
They are about exponentials, not atoms.

Frequencies of the other tori (18.13, 43.68, 62.62) and whole-number ratios between pairs of atoms are also no closer than noise (p = 0.31 and 0.76).

## 4. Atomic structure

* **Removing electrons.** Ions of one element are no closer in k than random pairs (p = 0.45). Fe I, II, III: 50.9, 31.3, 35.3.
* **Same number of electrons.** No closer either (p = 0.55). Fe II shares 25 electrons with Mn I (68.1) and Co III (41.2).
* **Properties.** Z, charge, electron number, ionization energy, d and f electrons, shell, J, coverage and line count: nothing survives correction. The strongest is amplitude
  against valence shell (corrected p = 0.07).
* **Best single property, tested out of sample** (now including ground-state spin and L): no better than noise (p = 0.59).
* **Selection rules.** Splitting by ΔJ gives the same k in C I and Co II, but not in Fe II (9.4, 31.4, 31.4), Ti I (39.0, 39.0, 31.4) or S II (24.8, 29.2, 32.9). No selection rule was derived.

![Isoelectronic](figures/audit4_isoelectronic.png)
![Element by stage](figures/audit2_element_stage.png)

## 5. The hypotheses side by side

Score: how well each predicts a left-out stable frequency, relative to "every atom has its own k" (0). Higher is better.

| Hypothesis | Score | p against clumped noise |
|---|---|---|
| H1 every atom its own k | 0 | reference |
| H2 all at k* | -89.7 | 0.006 |
| H3 harmonic family | -5.6 | 0.71 |
| H4 one atomic property | -3.1 | 0.59 |
| H0 no signature at all | | not rejected by the main test |

H2 has a low p because stable peaks gather near 31 more than noise does, and a very low score because most of them are not there. On the 28 new spectra alone its p is 0.07.

## 6. Gravitational waves and colliders

The extension was allowed only if a harmonic mechanism survived. None did, so it was not attempted. The phase comparison asked for earlier:

* At the GWTC frequency k = 9.7 the smallest p among 25 spectra is 0.011 (Th II), which does not survive correction.
* The GWTC phase refers to 1 solar mass and the atomic ones to a wavenumber, so equal numbers would mean nothing. With each atom's ionization energy
  as its natural reference, the phases do not gather at the GWTC value (p = 0.33).

## 7. Next test

[`predictions/Fe_II.json`](predictions/Fe_II.json) freezes k, phase and strength for Fe II lines beyond 50,000 cm⁻¹. None has been downloaded or looked at.
Crests are expected near 51,740, 63,231, 77,275 and 94,438 cm⁻¹. The test would detect the wave, if it is real, about 70% of the time. Run `python predict.py evaluate FILE`.

## 8. Deviations and limits

* Data for 17 spectra had been analysed before. Only the 62 others are fresh.
* A first run in single precision was stopped and discarded; its partial results had been seen before the second protocol was written.
* Li I was named in the protocol as a control but has 109 usable lines, below the limit of 200. Pt IV, V and VI have no lines in range. All four are excluded.
* The scanner tolerance of 0.001 was missed (largest difference 0.011); see CORRECTIONS.md.
* The controls in section 2 and the figure on the right of "Clustering" are post hoc.
* 54 spectra have 200 to 999 lines. They count for the registered prediction but not for the main test.
* The noise model has two tuned numbers per spectrum. Fe II's main p ranges from 0.008 to 0.026 across the five best settings.

## Reproduce

    python run.py --out results     # about an hour on 4 cores
    python audit.py && python relations.py && python harmonics.py && python controls.py
    python figures.py && python figures_audit.py
