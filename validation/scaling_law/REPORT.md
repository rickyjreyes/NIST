# Does the recurrence frequency of an atomic spectrum follow a law? Result

> **Reading note, 25 December 2026.** The rows named "WCT" (4π/ln(3/2) for every ion, whole turns, harmonics of one frequency, confinement between shells) are forms chosen for this study from WCT texts. The author does not claim that they hold for every ion. See [`RESEARCH_SCOPE.md`](../../RESEARCH_SCOPE.md). Numbers are unchanged.

**Yes: ordinary atomic structure.** The lines of an ion fall into groups, one for each pair of electron configurations. The energy ratios of these groups set the recurrence frequency k. We calculated the energies of the groups from the nuclear charge and the
configurations, froze the predictions, and then read the wavelengths of 335 new line lists. For 205 lists that had never been used here we had a prediction. Predicted and listed patterns agree far better than chance.

**What the main prediction takes from a list:** which groups it contains and how many lines each has, but no wavelength. Without this knowledge, from charge and number of lines alone, the prediction is weak.

**There is no simple formula in charge or electron number, and no WCT form is supported.** The prediction is good for highly charged ions and poor for neutral and singly charged atoms. Fe II, where this work began, is out of its reach.

| Question | Answer | Section |
|---|---|---|
| Does the configuration determine the pattern? | Yes. New lists: match 0.58, with exchanged predictions 0.08 (164 lists, p = 0.00005, the smallest value this test can give) | 6 |
| Also with measured wavelengths only? | Yes: 0.44 against 0.04 (97 lists). Many lists of highly charged ions are themselves calculated, so this is the number to quote | 7 |
| Is the single best k right? | Within 3% in 32% of the new lists (chance 4%); with measured wavelengths only, 20% (chance 4%) | 6, 7 |
| From Z, charge and number of lines alone? | Weakly: match 0.20 against 0.06, k within 3% in 13% (chance 4%) | 6 |
| Why does k fall along platinum? | Two groups of lines move apart as the charge grows | 2 |
| Do other elements do the same? | Platinum is the only chain of four or more in perfect order, which is what chance gives. Over all chains k drifts down with charge | 3 |
| WCT: 4π/ln(3/2), whole turns, confinement, harmonics | No support in 242 old and 230 new lists | 5, 6, 8 |
| Did every frozen test pass? | No. A3 failed, because one predicted curve was faulty | 6, 7 |

*k* is the frequency of the wave in ln E, *λ* = exp(2π/k) the energy factor after which it repeats. An *array* is the group of all lines between two configurations. The *match* is the correlation, over all frequencies, between the scan of the listed lines and the scan
of the calculated lines: 1 is identical, 0 unrelated.

Sections 1 to 5 and 9 use the 255 lists of the survey, which had been opened before: they are **exploratory**. Section 6 is the **confirmatory** test. Sections 7 and 10 came after it.
The derivations are in [`MANUSCRIPT.md`](MANUSCRIPT.md), the rules of the test in [`PROTOCOL.md`](PROTOCOL.md).

## 1. The law

With N_a lines, mean μ_a and width s_a of ln E in array a:

    D(k)  ∝  | Σ_a N_a exp(i k μ_a − k² s_a² / 2) |² · (1 − exp(−k² q² / 2))²        k* = argmax D        λ = exp(2π / k*)

The second factor is the smooth background that the survey subtracts, q = 0.0863. The energies come from the Schrödinger equation (Hartree-Fock with relativity, spin-orbit and electrostatic splitting). **Nothing is fitted to k.** One conventional constant enters, fixed beforehand:
electrostatic splittings are multiplied by 0.85, the usual correction for neglected correlation. The full version uses every calculated line instead of the bell curves.

What follows from it:

* **Two arrays:** the maxima lie at λ^(m+δ) = E₂/E₁, with a whole number m and a small shift δ from the shapes of the arrays. The recurrence ratio is a root of an energy ratio.
* **Scaling theorem:** if all energies of an ion are multiplied by the same factor g, then k, λ and the amplitude stay the same, and only the phase turns, by k ln g. So no quantity that merely sets the energy scale can set k. Only *ratios* of energies can.
* **Trend with charge:** arrays in which n rises grow faster with charge than arrays in which n stays. Their ratio rises, so k falls.
* **Limit:** an error of the calculated energies by a fraction ε spoils the prediction above k ≈ 1/ε.

![match](figures/fig8_theory_match.png)

On the 198 survey spectra with usable labels the match is **0.38, against 0.07 for exchanged spectra** (25 standard deviations, p = 0.00005). In 28% the own theory fits best of all 198. The two wave-free copies of each spectrum reach only 0.10 and 0.09.
The best k is right within 3% in 21% (chance 3.5%). The match grows with the charge, because the error of the theory shrinks:

| Charge | 0 | 1 | 2 | 3 | 4-5 | 6-8 | 9+ |
|---|---|---|---|---|---|---|---|
| Match, all lines | 0.20 | 0.26 | 0.36 | 0.48 | 0.51 | 0.54 | 0.53 |
| Match, measured lines only | 0.17 | 0.22 | 0.31 | 0.43 | 0.48 | 0.45 | 0.36 (4 lists) |
| Energy error of the theory (68%, measured lines) | 14% | 8.1% | 6.4% | 4.1% | 2.6% | 1.8% | 0.9% |
| Prediction possible up to k ≈ | 7 | 12 | 16 | 25 | 39 | 57 | 111 |

Fe II has k = 31 and charge 1, where theory reaches k ≈ 12. A calculated Fe II list does peak at k = 32.4 in the original window, and Cu II (30.0 against 29.3) and Co II (31.8 against 30.2) come out close as well. But with the energies moved by their known error, the peak of Fe II falls anywhere
from 19 to 33 (68%). The other three atoms of the first study do not agree: Ag II 15.6 against 29.4, Co I 27.2 against 47.6, Ti I 25.0 against 39.0. Over all six the match is 0.32 against 0.16 for exchanged atoms (p = 0.03). For neutral and singly charged atoms this is a hint, not a proof.

![examples](figures/fig9_examples.png)

## 2. Platinum: where the progression comes from

![platinum](figures/fig6_platinum.png)

Pt IV to Pt VIII contain exactly two arrays: 6s-6p, in which n stays 6, and 5d-6p, in which n rises from 5 to 6. 98 to 99.8% of these lines are measured.

| | Electrons | E₁ (6s-6p) | E₂ (5d-6p) | E₂/E₁ | k observed (68%) | k ln(E₂/E₁)/2π | Order m, once array shapes are included | k from the rule |
|---|---|---|---|---|---|---|---|---|
| Pt IV | 75 | 75,394 | 134,598 | 1.79 | 23.50 (22.9 to 24.1) | 2.17 | 2 (off by 0.02) | 23.2 |
| Pt V | 74 | 84,369 | 169,351 | 2.01 | 21.66 (21.2 to 22.1) | 2.40 | 2 (0.04) | 21.3 |
| Pt VI | 73 | 95,627 | 206,349 | 2.16 | 18.70 (18.4 to 19.0) | 2.29 | 2 (0.02) | 18.6 |
| Pt VII | 72 | 108,729 | 244,572 | 2.25 | 17.04 (16.9 to 17.2) | 2.20 | 2 (0.00) | 17.0 |
| Pt VIII | 71 | 114,811 | 281,159 | 2.45 | 15.93 (15.6 to 16.2) | 2.27 | 2 (0.03) | 16.2 |

Energies in cm⁻¹, geometric means of the measured lines. The rule is the formula of section 1 with the measured shapes of the two arrays; it lies within the 68% interval of all five k (for Pt VIII at its edge). The recurrence ratios λ are 1.307, 1.337, 1.399, 1.446 and 1.484.

**Structure.** All five k are the second interference maximum of the two arrays. With charge q, Hartree-Fock gives E₁ ≈ 10,000 (q + 4.3) and E₂ ≈ 37,400 (q + 0.57), so

    λ^2.27 ≈ 3.74 (q + 0.57) / (q + 4.3)

Widening the gap ln(E₂/E₁) by 1% lowers k by 1% (0.8% for Pt IV). Exchanging gaps and shapes among the five ions shows that the gap explains 93% of the change of k and the shapes 7%.
Purely calculated spectra match the listed ones at 0.78, 0.68, 0.91, 0.94 and 0.85; the best calculated k is 22.9, 19.2, 17.4 and 16.3 for Pt IV to VII. For Pt VIII the calculation puts the third maximum (22.5) just above the second (15.4).

**Coverage.** Small. Cutting 2 or 5% of the lines off each end of the lists moves k by at most 3%, other background widths by at most 0.8%. Cutting 10% makes the third maximum the highest in Pt VII and VIII (25.4 and 23.7).

**The scan.** It decides which maximum is reported. The first one lies near 2π / ln(E₂/E₁), between 7 and 11, where the background subtraction and the rule of three cycles suppress it. If one cycle is allowed, Pt IV and Pt V report 10.5 and 8.9. So the *ratio of energies* belongs to platinum; reading its *second* maximum is a
property of the survey.

**Clustering.** The arrays are the clusters. Clumps placed at random do not do this: in 1,500 sets of five wave-free lists, k follows 1/gap as closely as observed in 0.5% (p = 0.005). A falling order alone comes up in 8.5%.

**The significance of Pt VIII** (p = 5 × 10⁻⁸ against random clumps) says that its lines are not random clumps. Against ordinary atomic theory its peak is not high at all: 98% of calculated lists have a higher one (section 9).

Other ions with two arrays behave the same way: Ir IV (order 2), Re V (2), Ni V (3) and Ga VI (4) are off by less than 0.1. Re IV (order 1) is off by 0.2, and W IV, with its broad arrays, fits no single order.

## 3. Progressions in all elements and isoelectronic sequences

![elements](figures/fig4_elements.png)

All 32 elements and all 36 isoelectronic sequences with at least three spectra were tested; significance by shuffling k within each chain.

| | Elements (161 spectra) | Isoelectronic (160 spectra) |
|---|---|---|
| Mean trend of k with charge | −0.25 (p = 0.013) | −0.30 (p = 0.003) |
| Steps between neighbours smaller than shuffled | p = 0.010, but a wave-free copy gives 0.005 | p = 0.003; copies 0.88 and 0.26 |
| Chains of four or more in perfect order | 1 of 22: platinum. Chance gives 0.97 (p = 0.64) | 1 of 17: Sr I, Zr III, Nb IV, Mo V. Chance gives 0.48 |
| Longest run in one direction | 7: platinum and sulfur (p = 0.008); wave-free copies 4 and 5 | 4 (p = 0.99) |
| Theory predicts the direction of a step | 68% of 121 (p = 0.0002) | 61% of 114 (p = 0.005) |

* **Platinum:** Pt I, II, IV to VIII give 66.8, 49.2, 23.5, 21.7, 18.7, 17.0, 15.9. The first two are not stable against the scan settings.
* **Sulfur:** S I to VII give 79.2, 68.0, 59.1, 51.5, 37.9, 26.3, 19.4. No single peak is significant (p = 0.09 to 0.92), four of the seven change with the scan settings, and theory agrees only for S V to VII (0.43, 0.73, 0.78). Then it ends: S VIII has 67.2.
* A drift of k with charge is real but weak. That is what the law says: k follows the ratio of the array energies, and most ions have many arrays.

![isoelectronic](figures/fig5_isoelectronic.png)

## 4. Which atomic properties matter

37 properties against k, amplitude and phase over 242 spectra, 146 tests with Holm correction (`property_tests.csv`). "Survives" means: also when line count and range are held fixed. The recurrence ratio λ = exp(2π/k) falls when k rises, so every entry for k holds for λ with the opposite sign.

| Property | Result |
|---|---|
| Effective number of arrays | k rises (0.38; stable spectra 0.58). Survives. The plain number of arrays survives only in stable spectra (0.53) |
| Share of lines in the two largest arrays | k falls (−0.40; stable −0.58). Survives |
| Range of the list | k rises (0.24; stable 0.39). Survives |
| Share of lines that change the spin | stable spectra: k falls (−0.53). Survives |
| Effective charge from the radius | stable spectra: k falls (−0.46). Survives, corrected p = 0.030 |
| Effective charge after Slater | only visible with the other quantities fixed (−0.35, corrected p = 0.034) |
| Nuclear charge | k falls (−0.24; stable −0.45). Does not survive |
| Electron number, valence electrons, fine structure | visible in stable spectra (−0.43 to −0.46). Do not survive |
| Charge, ionization energy, atomic and ionic radii, electron correlation, spin-orbit constant, S, L, J | no relation to k |
| Amplitude | falls with the line count (−0.54), rises with the range (0.34) and with the electrostatic splitting (0.39); the wave-free copies show the same. It also falls with the ionic radius in the 40 ions for which Shannon gives one (−0.54, corrected p = 0.034; copies −0.41). Its relations to Z, charge, ionization energy and the other radii do not survive |
| Phase | unrelated to all of them (corrected p = 1) |

Block and period of the periodic table explain 10 and 12% of the variance of ln k (chance 1 and 2%). Electron number explains 38%, but a wave-free copy shows 37%.

The pattern of this table is the scaling theorem: what sets the energy scale does not matter, what sets how many arrays there are and how far apart they lie does.

![periodic table](figures/fig1_periodic_frequency.png)

The same maps for λ and for the significance are `figures/fig2_periodic_ratio.png` and `figures/fig3_periodic_significance.png`.

## 5. Candidate laws, ranked on the survey

Every law gives a probability for each k. Its score is the gain in log-likelihood over the plain distribution of k, on elements left out of the fit. The gain is in nats: 2.3 nats is a factor of ten. Leaving out isoelectronic sequences instead gives the same ranking of the laws that gain.

![laws](figures/fig7_laws.png)

| Law | Constants fitted to k | Gain, element left out | Sequence left out | Wave-free copies | p |
|---|---|---|---|---|---|
| **Lines from Hartree-Fock, number of lines per array from the labels** | 0 | **+73.9** | +72.5 | +1.0 | 0.003 |
| The same, averaged over the error of the theory | 0 | +58.8 | +59.3 | +3.0 | 0.003 |
| Lines from Hartree-Fock, strongest overall | 0 | +43.6 | +40.7 | +0.6 | 0.003 |
| Closed form of section 1, Hartree-Fock means and widths | 0 | +36.2 | +33.8 | +2.2 | 0.003 |
| Power law in electron number | 2 | +14.0 | +14.2 | +2.4 | 0.003 |
| Power law in Z | 2 | +11.5 | +11.6 | −4.8 | 0.003 |
| Coverage: k = c / range | 1 | +6.5 | +6.0 | +3.6 | 0.003 |
| Same k as the neighbouring ion | 0 | +4.6 | +5.5 | +3.0 | 0.007 |
| Harmonics of one base frequency (WCT) | 1 | +3.0 | +2.6 | −8.5 | 0.21 |
| Same k as the isoelectronic neighbour | 0 | +2.6 | +1.8 | 0.0 | 0.05 |
| Arrays from the hydrogen formula | 0 | +0.5 | +0.1 | −0.4 | 0.06 |
| Arrays with Slater screening | 0 | 0.0 | 0.0 | −1.1 | 0.59 |
| WCT: 4π/ln(3/2); whole turns in the range; confinement between shells; between nucleus and atom | 0 | 0.0 | 0.0 | 0 to −2.1 | 0.78 to 0.80 |
| Hartree-Fock energies without widths | 0 | −1.3 | −0.7 | 0.0 | 0.97 |
| One free k for all atoms (scale invariance) | 1 | −2.4 | −4.0 | −0.8 | 0.49 |
| Power laws in charge, radius, ionization energy, effective charge | 2 | −3.9 to −12.4 | −0.9 to −11.0 | −8.7 to +6.3 | 0.42 to 0.97 |
| Z, charge, effective charge and radius together | 5 | −7.0 | −3.5 | −0.3 | 0.97 |

0.003 is the floor of 300 simulated sets, so corrected values cannot fall below 0.08 here. The test with power is the next section. With the *measured* means and widths the closed form gains +113.5: that describes the data and predicts nothing, so it is not ranked.

## 6. The frozen test on 335 new lists

![prospective](figures/fig12_prospective.png)

The 335 NIST lists with 60 to 199 lines were not part of any earlier work, apart from the 96 noted below. **Tier A** (118 predictions) was committed before the download and uses Z, charge and the number of lines. **Tier B** (245 predictions) was committed after the download but
before any line position was read; it uses the names of the configurations and how many lines each pair of them has.
331 lists were long enough to scan. Of 96 lists some lines had been in this repository before; they are reported apart and never count. One evaluation was made, with unchanged code.

| Endpoint | Tier A: Z, charge, line count | | Tier B: configuration names | |
|---|---|---|---|---|
| **1. Match of the curves** (primary) | 0.201 against 0.058, p = 0.00005 | **pass** | 0.575 against 0.081, p = 0.00005 | **pass** |
| 2. More than the envelope of the list gives | +0.181, p = 0.00005 | pass | +0.501, p = 0.00005 | pass |
| 3. Probability given to the best k | −1,596 nats | **fail** | +129 nats, p = 0.0002 | pass |
| 4. 90% sets hold the best k | 92 of 102 (90%) | pass | 155 of 164 (95%) | pass |
| 5. The match rises with charge | | | 0.49, p = 0.0002 | pass |
| *Best k within 3%* | *12.7% (chance 3.5%)* | | *31.7% (chance 4.2%)* | |
| *Best k within 10%* | *22.5% (chance 11.7%)* | | *47.6% (chance 12.4%)* | |

By the protocol the law stands as a predictive law (B1), also from Z, charge and line count (A1). **A3 failed and stays failed**; the reason is in section 7.

In tier A the d-shell rule (20 lists) reached 0.36 against 0.17, the isoelectronic neighbour (82 lists) 0.16 against 0.05. The lists with lines held before give 0.30 against 0.12 (tier A, 15 lists) and 0.62 against 0.11 (tier B, 79 lists).

**Rivals, constants fixed on the survey** (`posthoc/laws.csv`). A rival is supported if p < 0.01 after correction for 21 laws.

| Law | Lists | Gain on the new lists | p, corrected | Supported |
|---|---|---|---|---|
| Lines from Hartree-Fock, number of lines per array from the labels | 164 | +100.9 | 0.004 | yes |
| Closed form of section 1 | 164 | +74.3 | 0.004 | yes |
| Hartree-Fock energies without widths | 164 | +23.7 | 0.004 | yes |
| Arrays from the hydrogen formula | 155 | +4.7 | 0.004 | yes |
| Coverage: k = c / range | 230 | +4.5 | 0.020 | no |
| One free k for all atoms | 230 | +1.0 | 0.67 | no |
| Power laws in electron number, Z, radius | 230 | +0.6, +0.3, +0.1 | 1 | no |
| Same k as the neighbouring ion | 86 | +0.4 | 1 | no |
| WCT: 4π/ln(3/2) | 230 | −0.6 | 1 | no |
| WCT: whole turns, both confinement laws, harmonics | 191 to 230 | 0.0 | 1 | no |
| Power laws in charge, effective charge, ionization energy, all together | 230 | −0.2 to −2.4 | 1 | no |

The four supported laws are four grades of the same conventional physics. The power laws in Z and in electron number, which gained on the survey, did not carry over. With the most favourable weight in hindsight the WCT forms gain 0, except harmonics of one base frequency (+4.0, p = 0.24).

## 7. After the evaluation

None of this changes a verdict. Code: `posthoc.py`.

* **Why A3 failed.** The predicted curve of Mo XVII contains numerical garbage: at 863 of 2,500 frequencies the solver of the survey diverged. That one list costs −1,608 nats; the other 101 gain +12.5. With a second, damped solver tier A gains **+12.0 nats (p = 0.0002)**. The prediction for Mo XVII stays wrong
  either way (15.0, observed 10.8). The rehearsal had not shown the problem, and the check for it should have been part of the freeze.
* **The other curves are sound.** The second solver gives the same best k for all 331 new lists and for 241 of the 242 survey spectra (the range of Ga VII is too short for this check), and no other predicted curve is affected.
* **A second implementation agrees.** A separate short script uses only the raw lists and the frozen curves, without bins and without the scan code of this study. It gives 0.56 against 0.09 for exchanged predictions in tier B, and 0.21 against 0.06 in tier A (`independent_check.py`).
  Its best k is right within 3% as often (32% and 12%), but it is the best k of this report in only 65% of the lists. In many short lists several maxima are similarly high, and details of the scan decide which one wins.
* **Many lists are themselves calculated.** NIST gives calculated wavelengths for many highly charged ions. In tier B 38 of 164 lists have no measured line at all. There, theory is compared with better theory. With measured lines only:

| | Lists | Match | Exchanged | Best k within 3% (chance) | Within 10% (chance) |
|---|---|---|---|---|---|
| Tier A | 90 | 0.18 | 0.05 | 8.9% (3.8%) | 18.9% (12.0%) |
| Tier B | 97 | 0.44 | 0.04 | 19.6% (3.6%) | 37.1% (11.7%) |
| Survey | 178 | 0.31 | 0.06 | 16.9% (3.4%) | 26.4% (11.1%) |

  All matches keep p = 0.00005. None of the 97 lists is hydrogen- or helium-like.
* **The match is not just similarity of similar ions.** If predictions are exchanged only within a charge class, tier B falls from 0.58 to 0.11; within charge class and equal range to 0.21; within the element to 0.22 (all p = 0.00005).
* **Does the order of the rows leak in?** No. NIST sorts its lists by wavelength, and tier B read the names row by row. Predicted again from shuffled rows, the match is 0.575 against 0.575 and the best k is right as often (32%).
* **The scaling theorem in the data.** The new lists hold 35 ions with one electron. Nine of them, He II to P XV, list the same transitions (136 to 140 lines) while their energies grow by a factor of 56. Their curves agree at 0.97 to 1.00. At a fixed k their phases follow −2k ln Z within
  0.2 rad, while the whole turn from He II to P XV is 313 rad. The *best* k is 77.6 in five and 71.6 in four of them: two maxima of similar height, whose balance is moved by the fine structure, which grows faster than Z². Again the curve is the reliable quantity and the best k is not.
  The 24 heavier ions, S XVI to Y XXXIX, list other lines; they agree with each other at 0.93 on average. Li III and Na XI have lists of their own. All these lists are calculated, so this checks the scan, not nature.

## 8. Comparison with WCT

Sources: the WCT papers on Zenodo and the public WCT repositories. What they offer for atoms:

| Statement | What it says about k | Result |
|---|---|---|
| Phase closure, k ΔL = 2πn (doi 10.5281/zenodo.22665914) | An exact translation between k and a number of turns. The paper itself says that it does not predict its inputs and that the interval must be fixed independently | With the range of the list as interval, whole numbers of turns are not preferred (gain 0). Pt IV to VIII have 4.0, 4.0, 3.7, 3.4 and 3.4 turns |
| The same with the distance of the two arrays as interval | k ln(E₂/E₁) = 2πn. This is also the textbook condition for interference of two groups | Holds in platinum once the array shapes are included, for reasons that need no WCT. It cannot tell the two apart |
| k* = 4π/ln(3/2) = 30.99 | One frequency for all atoms | Failed in the survey (p = 0.29), no gain here |
| Harmonics k_m = m k₁ | A common base frequency | Survey p = 0.21, new lists p = 0.24 |
| Filament modes, E ~ n²/R² + f(m) (doi 10.5281/zenodo.22666758) | Energies, but no rule for which transitions an atom has, and R is not given | No prediction of k |

Discrete scale invariance does occur in conventional physics, for example for an electron bound to a dipole. It needs an attraction that falls exactly as 1/r². The levels of ordinary atoms converge to a limit instead; they do not repeat by a constant factor.

**What WCT would need** to be tested on atoms: an interval or an energy for each ion, calculated from its own equations without looking at the lines, written down before the test. `predictions/open.csv` names 101 ions whose lines are not in the NIST database; a WCT prediction for them could be compared with ours.

## 9. Are the peaks higher than ordinary theory makes them?

![heights](figures/fig11_heights.png)

The survey compared the peaks with random clumps. Here they are compared with calculated spectra: 200 versions of each of 198 lists, energies moved by the known error of the theory, strengths scattered.

| | p, independent lines | p, random clumps | Corrected for 242 | p, holdout | Share of ordinary spectra with a higher peak |
|---|---|---|---|---|---|
| Pt VIII | 0.00005 | 5 × 10⁻⁸ | 1.2 × 10⁻⁵ | 0.95 | 0.98 |
| Pt VII | 0.00005 | 4.1 × 10⁻⁵ | 0.0098 | 0.99 | 0.68 |
| Zr I | 0.00008 | 0.00017 | 0.041 | 0.001 | no labels |
| Pt VI | 0.00005 | 0.00053 | 0.13 | 0.22 | 1.00 |
| Hg II | 0.0001 | 0.0018 | 0.43 | 0.010 | 0.055 |
| Nb I | 0.00005 | 0.0020 | 0.47 | 0.88 | no labels |
| Ca III | 0.00005 | 0.0055 | 1 | 0.44 | 0.025 |
| Kr III | 0.0010 | 0.0055 | 1 | 0.016 | 0.82 |
| Fe II | 0.00005 | 0.31 | 1 | 0.47 | 1.00 |

The five kinds of significance answer different questions and are kept apart, here and in the database. **The strongest case of the survey, Pt VIII, is an ordinary spectrum.** So is Fe II: calculated Fe II lists have *higher* peaks than the listed one.

Over all 198 spectra 7% lie below 0.05 and 3% below 0.01. With 20,000 versions, four stay below 0.05 after correction. For each we found a probable ordinary reason, but only by looking for one. The p-values in the right column are for a single test:

| | p, corrected | Reason |
|---|---|---|
| Ga I | 0.010 | Its arrays are Rydberg series, whose members move together. With that p = 0.044, and without the 24 lines that the theory does not cover (states up to n = 34) 0.22 |
| Cs IV | 0.049 | The arrays have other shapes than calculated, most are wider. With their measured shapes p = 0.47, without 3 lines that the theory does not cover 0.19 |
| Zn I | 0.049 | All 106 arrays from the ground state lie 1.6 eV too low, because Hartree-Fock misses the correlation of the 4s pair. With the measured positions p = 0.16, without 78 lines that the theory does not cover (mostly forbidden ones) 0.45 |
| He I | 0.049 | The theory is 80 times better for helium than for other neutral atoms (0.0035 eV). With this error p = 0.036, without 470 lines that the theory does not cover (l > 4) 0.22 |

Zr I and Nb I stay open: their lists name no configurations, so there is nothing to calculate.

## 10. New predictions, frozen

![map](figures/fig10_dshell_map.png)

For ions with 1 to 9 d electrons and charge 2 to 8 the two array energies follow a formula in charge q and number of d electrons N, E = a + b q + c N + d q N + e q² (`dshell_formula.json`). It reproduces the Hartree-Fock ratio E₂/E₁ to 0.6% on average, 2.5% at worst. In 23 ions with measured arrays the logarithm of the ratio agrees with a
correlation of 0.99 and a scatter of 0.05.

`predictions/open.csv`, committed on 24 December 2026, gives k, λ, 68% and 90% sets for **108 ions with fewer than 60 lines in the database; 101 of them have none.** For 42 the prediction hardly depends on how many lines will be found:

| | | | | |
|---|---|---|---|---|
| Au VI 24.7 | Au VII 23.3 | Au VIII 22.0 | Au IX 21.2 | Os IV 25.4 |
| Hg V 26.4 | Hg VI 24.4 | Hg VII 22.6 | Hg VIII 21.7 | Hg IX 20.8 |
| Tl VI 23.7 | Tl VII 22.5 | Tl VIII 21.3 | Tl IX 20.6 | Os VI 19.2 |
| Ru IV 20.9 | Ru V 18.4 | Ru VI 17.0 | Pd IV 19.1 | Pd V 17.3 |
| Rh IV 19.9 | Rh V 17.9 | Rh VI 16.5 | Rh VII 15.5 | Cd V 16.3 |

Same scan as in the survey. **Rejected if**, with at least 20 new measured lists of 60 or more lines, the mean match does not exceed that of exchanged predictions with p < 0.01, or fewer than 70% of the 90% sets hold.

**Fe II beyond 50,000 cm⁻¹ was not touched.** The law makes no claim there (section 1), so no protocol for it could be frozen.

## 11. Limits

* The best k itself is often wrong. In a list with many arrays several maxima compete, and small shifts exchange them. The curve is predicted better than its highest point.
* Tier B knows which transitions are in the list and how many lines each has. That is part of what has been observed, not pure theory. Tier A does without it and is much weaker.
* Lines are treated one by one. Lines that share a level are correlated; the tests exchange whole spectra, so this does not affect their p-values.
* Lists are incomplete. The scan of a list thinned to 60 to 199 lines gives the k of the full list within 3% in only 26% of cases (`thinned.json`).
* Hartree-Fock with one configuration at a time neglects most of the correlation. Better codes would extend the reach to lower charges. Multiconfiguration calculations for Fe II would need energies good to 3% in *every* important array.
* 44 of the 242 spectra were not calculated: 43 lists name the configurations of fewer than half of their lines, and the range of Ga VII is too short.

## 12. Files

| | |
|---|---|
| `atomic_scaling_database.csv`, [`DATABASE.md`](DATABASE.md) | all 255 spectra, 78 columns |
| `atom.py`, `terms.py`, `terms.cpp`, `model.py`, `run_theory.py` | Hartree-Fock atoms, levels and lines, calculated lists |
| `agreement.py`, `candidates.py`, `property_tests.py`, `progressions.py`, `platinum.py`, `ordinary.py`, `old_window.py`, `errors.py` | sections 1 to 5 and 9 |
| `transfer.py`, `thin.py`, `prospective.py`, `PROTOCOL.md`, `predictions/`, `prospective/`, `prospective.json`, `prospective.csv` | section 6 |
| `posthoc.py`, `independent_check.py`, `posthoc/` | section 7 |
| `dshell_map.py`, `open_predictions.py`, `predictions/open.*` | section 10 |
| `sl_figures.py`, `figures/`, `figures/pdf/` | 12 figures |
| `../../tests/test_scaling_law.py` | tests |

**Reproduce**, in this folder, with numpy, scipy, pandas, matplotlib and g++ (all inputs are in the repository; results in `match/` are rebuilt):

    python run_theory.py 4 && python observed_theory.py 4
    python agreement.py && python errors.py && python candidates.py 300 && python property_tests.py && python progressions.py && python platinum.py
    python ordinary.py 4 && python ordinary.py deep 4 && python ordinary.py excess && python old_window.py && python database.py
    python prospective.py evaluate          # the frozen test, from the stored predictions and lists
    python posthoc.py repair 4              # and the other parts of section 7
    python independent_check.py             # 10 seconds, needs numpy only
    python sl_figures.py

Commits: `d7dc584` tier A, `4f13262` tier B and raw lists, `bab342e` the evaluation, `04e6458` the open predictions.
