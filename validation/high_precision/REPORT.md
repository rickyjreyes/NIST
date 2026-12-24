# Six spectra, 20 million simulations each, and what sets Fe II apart

**None of the six recurrences survives the frozen rules.** Against random clumps of lines, the main test, Co I, Ag II and Ti I are unusual for a single spectrum, but not after correction for the 94 spectra that were searched. Fe II is not unusual even alone (p = 0.055).

**Fe II stands out by its number of lines.** With as few lines as the other spectra its peak is not unusual (median p = 0.08 to 0.33). Its zero exceedances in 20,000,000 simulations come from tests that the data do not obey.

| Question | Answer | Section |
|---|---|---|
| Does any recurrence survive all checks? | No. Three candidates (Co I, Ag II, Ti I), three not distinguished from clumping (Fe II, Cu II, Co II) | 1 |
| Is the main test strict enough? | No, it is too lenient. A better calibrated version gives p = 0.04 to 0.36 for all six | 1 |
| Why is Fe II so strong against independent lines? | It has 9,447 lines, and they are clumped. At equal numbers of lines its peak ranks 34th of 77, 8th of 25 and 4th of 16 by height | 2 |
| Do the selection rules make the recurrences? | Only in Ti I. In the other five it belongs to the particular lines that were observed and listed | 2 |
| Does the ionization state matter? | No. No property of the 94 spectra explains which are significant | 2 |
| Do Cu II and Ag II share a frequency? | Most likely a coincidence. Chance gives 17 pairs this close among 94 spectra, 13 were found, and the agreement holds only below 50,000 cm⁻¹ | 3 |
| Is any of the 94 spectra significant after correction? | No. Co I comes closest, 0.057 | 4 |

This study was **not blind**: all six frequencies come from the lines they are tested on ([`PROTOCOL.md`](PROTOCOL.md), committed before the runs). Fe II lines beyond 50,000 cm⁻¹ were not opened.

## 1. Significance

![significance](figures/fig1_significance.png)

**Main test: random clumps** (`cox`). The simulated lists keep the envelope of the real one and the size and width of its clumps. *Scan* counts simulations whose highest peak anywhere reaches the observed one. *Fixed* looks only at the frozen k; that is too optimistic, because k was chosen from the same data.

| Scan | k | Simulations as high | p (95% interval) | σ | Corrected for 94 spectra | For 564 searches | Holdout p | Verdict |
|---|---|---|---|---|---|---|---|---|
| Fe II | 31.33 | 1,099,463 | 0.05497 (0.05487 to 0.05507) | 1.60 | 1 | 1 | 0.016 | not distinguished |
| Co I | 47.96 | 12,123 | 0.0006062 (0.0005954 to 0.0006170) | 3.24 | 0.057 (1.58 σ) | 0.34 | 0.0055 | candidate |
| Cu II | 29.74 | 5,671,150 | 0.2836 (0.2834 to 0.2838) | 0.57 | 1 | 1 | 0.49 | not distinguished |
| Ag II | 29.64 | 124,473 | 0.006224 (0.006189 to 0.006258) | 2.50 | 0.59 | 1 | 0.69 | candidate |
| Co II | 30.24 | 4,717,255 | 0.2359 (0.2357 to 0.2360) | 0.72 | 1 | 1 | 0.19 | not distinguished |
| Ti I | 39.06 | 54,270 | 0.002714 (0.002691 to 0.002736) | 2.78 | 0.26 (0.66 σ) | 1 | 0.039 | candidate |

| Fixed k | Simulations as high | p (95% interval) | σ |
|---|---|---|---|
| Fe II | 109,026 | 0.005451 (0.005419 to 0.005484) | 2.55 |
| Co I | 921 | 4.61 (4.31 to 4.91) × 10⁻⁵ | 3.91 |
| Cu II | 704,747 | 0.03524 (0.03516 to 0.03532) | 1.81 |
| Ag II | 1,360 | 6.80 (6.44 to 7.17) × 10⁻⁵ | 3.82 |
| Co II | 1,399,467 | 0.06997 (0.06986 to 0.07009) | 1.48 |
| Ti I | 1,208 | 6.04 (5.70 to 6.39) × 10⁻⁵ | 3.84 |

**The other two tests**, 20,000,000 simulations each, highest peak anywhere:

| | Independent lines: as high | p | σ | Describes the list? | Moved terms: as high | p | σ | Describes the list? |
|---|---|---|---|---|---|---|---|---|
| Fe II | 0 | < 1.8 × 10⁻⁷ | > 5.1 | no | 0 | < 1.8 × 10⁻⁷ | > 5.1 | no |
| Co I | 0 | < 1.8 × 10⁻⁷ | > 5.1 | no | 38,482 | 0.0019 | 2.89 | yes |
| Cu II | 0 | < 1.8 × 10⁻⁷ | > 5.1 | no | 148 | 7.4 × 10⁻⁶ | 4.33 | no |
| Ag II | 169,536 | 0.0085 | 2.39 | yes | 355,223 | 0.018 | 2.10 | yes |
| Co II | 0 | < 1.8 × 10⁻⁷ | > 5.1 | no | 0 | < 1.8 × 10⁻⁷ | > 5.1 | no |
| Ti I | 0 | < 1.8 × 10⁻⁷ | > 5.1 | no | 39,027 | 0.0020 | 2.89 | no |

Zero of 20,000,000 means p < 1.8 × 10⁻⁷ (95% bound). The 5.33 sigma often quoted for Fe II is nothing but (0 + 1) / 20,000,001; the same number comes out for every spectrum that is not reached once.

* **Independent lines.** This test fails its own check in five of six spectra: real lines come in multiplets and arrays, not one by one. Zero exceedances reject independence and nothing else. In Ag II, where the test does describe the list, p = 0.0085.
* **Moved terms.** Every energy term is shifted at random, typically by 2,000 cm⁻¹, all transitions stay. Fe II and Co II are never reached and Cu II only 148 times, so their patterns depend on the actual term energies, as atomic structure implies. The test describes only Co I and Ag II well.

![nulls](figures/fig2_null_distributions.png)

**The main test is too lenient.** The survey of all NIST spectra later checked the clumping test on lists without a wave: it raised false alarms in 12 to 23% of cases at a nominal 5% ([`../full_survey/REPORT.md`](../full_survey/REPORT.md)). A corrected version gives 5 to 8%. In the same window, with the same lines (for Fe II 533 more, between 5,003 and 5,720 cm⁻¹):

| | Fe II | Co I | Cu II | Ag II | Co II | Ti I |
|---|---|---|---|---|---|---|
| p here (20,000,000) | 0.055 | 0.0006 | 0.28 | 0.0062 | 0.24 | 0.0027 |
| p, corrected test (2,000 to 20,000) | 0.23 | 0.066 | 0.047 | 0.041 | 0.36 | 0.21 |

More simulations make a p-value more precise. They cannot repair the model behind it. The spread between the two rows is much larger than any error from counting.

**Other settings of the model.** The size and width of the clumps were estimated from the same lists. With the four next-best settings (1,000,000 simulations each):

| | p, frozen setting | p, four next-best settings |
|---|---|---|
| Fe II | 0.055 | 0.074 to 0.12 |
| Co I | 0.00061 | 0.00017 to 0.0030 |
| Cu II | 0.28 | 0.11 to 0.36 |
| Ag II | 0.0062 | 0.0061 to 0.010 |
| Co II | 0.24 | 0.16 to 0.32 |
| Ti I | 0.0027 | 0.00091 to 0.031 |

For Co I and Ti I the result depends on the setting: p moves by a factor of 17 and 34. Two of the four would let Co I pass the correction for 94 spectra (0.016 and 0.017), two would not (0.19 and 0.28). Fe II, Cu II and Co II stay above 0.05 with all of them. This uncertainty, too, is far larger than the counting error.

**Checks.** Of each run 200,000 simulations were scanned a second time at all 2,500 frequencies: no mismatch in any of the 18 runs, and no invalid simulation. The runs were stopped by time limits and resumed from checkpoints; every batch has its own random stream, so this changes nothing.
The earlier p of Ag II was 0.011 (43 of 4,000). The same simulator with new random numbers gives 0.0059 (353 of 60,000), so the earlier batch was high by chance (`compare/ag_check.json`).

## 2. What sets the spectra apart

**Number of lines: this explains Fe II.** Every list was cut at random to the same size, 1,000 times.

![matched size](figures/fig3_matched_size.png)

| Every list cut to | Fe II, rank by height | Fe II, rank by p | Highest peak | Smallest p |
|---|---|---|---|---|
| 300 lines | 34 of 77 | 23 of 77 (median p = 0.33) | Mg I | Co I (0.002) |
| 1,000 lines | 8 of 25 | 2 of 25 (0.11) | Co II | Ti I (0.04) |
| 1,871 lines | 4 of 16 | 2 of 16 (0.08) | Co II | Ti I (0.008) |

By p Fe II comes second at 1,000 and 1,871 lines, but neither value is significant.

With the 397 lines of Co I the peak of Fe II has a height of 15 (68%: 11 to 23), that of Co I is 56. The frequency of Fe II is robust, though: 1,871 random lines always give a k within 1 of 31.3. If whole multiplets are removed instead of single lines, the clumps stay and the peak is higher (26 at 397 lines), but the frequency is kept in only 38% of the cuts instead of 70%.

**Level topology.** Share of the peak that is left, and how often a changed spectrum reaches the observed peak:

| | Terms moved by 500 cm⁻¹ | Terms by 2,000 | Whole configurations by 2,000 | Arrays keep only mean and width |
|---|---|---|---|---|
| Fe II | 21%, 0 | 2%, 0 | 4%, 0.00007 | **3%, 0** |
| Co I | 35%, 0.034 | 6%, 0.0019 | 12%, 0.013 | **2%, 0** |
| Cu II | 28%, 0.0009 | 3%, 0.000006 | 17%, 0.22 | **49%, 0.009** |
| Ag II | 32%, 0.020 | 6%, 0.018 | 14%, 0.030 | **42%, 0.059** |
| Co II | 47%, 0.00009 | 3%, 0 | 8%, 0.00015 | **9%, 0** |
| Ti I | 11%, 0.0014 | 7%, 0.0020 | 9%, 0.013 | **2%, 0** |

1,000,000 simulations each, 100,000 in the last column. The last column separates two kinds of spectra. In Cu II and Ag II nearly half of the wave follows from where the transition arrays lie and how wide they are. In Fe II, Co I, Co II and Ti I it sits *inside* the arrays, in the positions of single terms.

**Selection rules.** As many lines as listed were drawn from all transitions that the listed levels allow.

| | Allowed (E1) transitions | Best k of all of them | Best k of a random draw within 1 of the listed one |
|---|---|---|---|
| Fe II | 63,318 | 23.9 | 3% |
| Co I | 979 | 57.4 | 2% |
| Cu II | 9,466 | 35.1 | 2% |
| Ag II | 641 | 60.3 | 0% |
| Co II | 13,909 | 13.4 | 5% |
| **Ti I** | 21,394 | **39.3** (listed: 39.1) | **79%** |

In five spectra the recurrence is not a property of the levels and the selection rules. It belongs to the particular 14 to 47% of allowed lines that were observed and listed. In Ti I it belongs to the levels: even pairs that no rule allows show it.

**Completeness and source of the lines.**

![completeness](figures/fig7_completeness.png)

* Fe II: without the weakest half of its lines the best k is 23.9, the strongest quarter alone gives 16.5. One reference (NIST code L18349c139) supplies 62% of the lines and carries the whole wave (height 344). The other 3,579 lines have a height of 29, a random part of that size 121 (68%: 89 to 157), and peak at 10.4.
  Within the same range of energies the difference between the two groups is on the border (p = 0.053).
* Ti I: the reverse. The main reference has a height of 35 where a random part has 89; the other 557 lines have 172 instead of 17 (difference p = 0.0005).
* Cu II: the smaller references carry a wave nearly three times as strong (p = 0.0005). Co II: no difference (p = 0.30). Co I and Ag II have too few lines for this test.

So the recurrences are not spread evenly over the catalogues. A modulation of all lines of an atom would show in every part of its catalogue.

**Radial and angular confinement.** The catalogue contains no measure of confinement. As stand-ins we used the jump of the electron and the effective quantum number n* of the upper level.

![carriers](figures/fig5_carriers.png)

| | Carries more than its share | Carries less |
|---|---|---|
| Fe II | d-f: 11% of lines, 31% of the wave; f-g: 3%, 11% | s-p: 28%, 2% |
| Cu II | f-g: 7%, 38% | two-electron jumps: 30%, 10% |
| Ag II | d-f: 7%, 30% | p-d: 29%, 6% |
| Co II | f-g: 5%, 16%; p-d: 43%, 52% | s-p: 37%, 17% |
| Ti I | d-f: 14%, 47% | p-d: 31%, 14% |
| Co I | all kinds take their share | |

In five spectra d-f or f-g jumps carry 3 to 6 times their share (in Cu II only f-g; its d-f arrays cancel one another and carry half of theirs). The likely reason is the width of the transition arrays. A wave with k = 31 needs arrays narrower than 1/k = 0.03 in ln E. Arrays of f-g jumps have 0.003 to 0.03, of d-f jumps 0.02 to 0.17, all others 0.05 to 0.5, so f-g lines add up in step at 70 to 100%, s-p lines at 14 to 33%
(`compare/widths.json`; this check was not in the protocol). It is the width factor of the law in [`../scaling_law`](../scaling_law/REPORT.md).

By distance from the core: lines whose upper level has n* above 3.5 carry more than their share in five spectra (Fe II 64% of the lines and 92% of the wave, Ti I 24% and 61%, Ag II 16% and 60%, Co II 53% and 75%, Cu II 83% and 86%). Co I has no such lines.

**Ionization state and other properties, all 94 spectra.** Rank correlations, 20,000 permutations, corrected for all 20 tests (Holm). *Significance* is −log₁₀ p of the main test, *height per line* the peak divided by the number of lines.

| Property | Spectra | Significance: ρ | p | Corrected | Height per line: ρ | p | Corrected |
|---|---|---|---|---|---|---|---|
| number of lines | 94 | −0.22 | 0.029 | 0.43 | −0.44 | 5.0 × 10⁻⁵ | 0.0010 |
| number of levels | 71 | −0.15 | 0.21 | 1 | −0.40 | 0.00060 | 0.010 |
| lines per level | 71 | −0.23 | 0.054 | 0.71 | −0.36 | 0.0018 | 0.029 |
| **ionization state** | 94 | −0.13 | 0.21 | 1 | +0.04 | 0.72 | 1 |
| nuclear charge | 94 | +0.15 | 0.15 | 1 | −0.48 | 5.0 × 10⁻⁵ | 0.0010 |
| ionization energy | 94 | −0.19 | 0.065 | 0.78 | +0.09 | 0.36 | 1 |
| range covered | 94 | −0.22 | 0.030 | 0.43 | +0.18 | 0.086 | 0.95 |
| share of allowed lines that are listed | 71 | −0.05 | 0.67 | 1 | +0.10 | 0.41 | 1 |
| share of lines that change the number of d electrons | 43 | −0.10 | 0.54 | 1 | −0.61 | 0.00020 | 0.0036 |
| share of lines with an f or higher electron | 67 | −0.12 | 0.35 | 1 | +0.02 | 0.86 | 1 |

**No property explains which spectra are significant, the ionization state included.** The height per line is lower in long lists and in heavy atoms. The survey finds the same in wave-free copies of its 242 lists (nuclear charge and amplitude −0.32, copies −0.41), so clumped lines are enough to explain it; no wave is needed.
Levels and lines per level drop out when the number of lines is held fixed (−0.07 and −0.03). The share of lines that change the number of d electrons does not (−0.49 with number of lines and nuclear charge fixed, checked afterwards); we have no tested explanation for it.

**Conventional atomic structure.** Lists calculated from Hartree-Fock theory, without any line position, for the same window:

| | Best k, list | Best k, theory | Match of the curves | Calculated lists with a higher peak |
|---|---|---|---|---|
| Fe II | 31.3 | 32.4 | 0.37 | 100% |
| Co I | 47.6 | 27.2 | −0.01 | 99.5% |
| Cu II | 29.3 | 30.0 | 0.56 | 100% |
| Ag II | 29.4 | 15.6 | 0.40 | 9% |
| Co II | 30.2 | 31.8 | 0.55 | 89.5% |
| Ti I | 39.0 | 25.0 | 0.09 | 64% |

**No peak is higher than ordinary theory allows.** Three of six frequencies come out close, and the lists fit their own theory better than the theory of the other five (0.32 against 0.16 on average, p = 0.03). It is not a prediction, because the theory is too inaccurate for neutral and singly charged atoms: with energies varied within their error the match drops to 0.35 in Co II, 0.16 in Fe II and about zero in the other four,
and the best k of a calculated Fe II list moves between 19 and 33 (68%).

## 3. Cu II and Ag II

![pair](figures/fig6_cu_ag.png)

The request names Cu II near 29.6 and Ag II near 29.7; the records have 29.74 and 29.64. The difference is 0.095.

* **As a coincidence of two given spectra** it has p = 0.007: so often does a simulated Ag II list peak that close to Cu II.
* **But the pair was noticed among 94 spectra.** Of 4,371 pairs 13 are as close, chance gives 16.8 (p = 0.81). Of the 92 pairs with the same outer electrons one is, chance gives 0.33 (p = 0.28).
* **Only k agrees.** The phases at 20,000 cm⁻¹ are 61° and 142°. The wave of Cu II is carried by 4d-5f, 4f-5g and 4f-6g lines, that of Ag II by 5d-4f and 6p-8s. Scaling all energies by one factor maps one list onto the other at a correlation of 0.30, chance gives 0.23 (p = 0.047).
* **It does not last.** With all NIST lines, beyond 50,000 cm⁻¹ too, Cu II has 30.8 and Ag II 15.1.
* **Ordinary theory has it too.** The calculated lists have a maximum at 30.0 in Cu II, the highest, and at 30.5 in Ag II, the second highest after 15.6. Both ions have a d⁹ core with one more electron. No common mechanism beyond that is needed, and none is shown.

## 4. All 94 spectra

![leaderboard](figures/fig4_leaderboard.png)

**None of the 94 is significant after correction.** Co I comes closest (0.057). Seven spectra lie below 0.05 where chance gives 4.7, and this test is known to give too many (section 1). A lenient test lifts the whole curve above the dashed line, as seen here.

| By significance | k | Lines | p | σ | Corrected for 94 | Stable | Holdout p | p, corrected test, all NIST lines | Points |
|---|---|---|---|---|---|---|---|---|---|
| 1. Co I | 48.0 | 397 | 0.00061 | 3.24 | 0.057 | yes | 0.0055 | 0.15 | 5 |
| 2. Ti I | 39.1 | 3,551 | 0.0027 | 2.78 | 0.25 | yes | 0.039 | 0.24 | 6 |
| 3. Ag II | 29.6 | 304 | 0.0062 | 2.50 | 0.57 | yes | 0.69 | 0.27 | 4 |
| 4. Sm II | 43.8 | 635 | 0.020 | 2.04 | 1 | yes | 0.99 | 0.24 | 2 |
| 5. Zr I | 45.4 | 459 | 0.023 | 1.99 | 1 | yes | 0.010 | 0.00017 | 3 |
| 6. Nd II | 39.7 | 568 | 0.027 | 1.93 | 1 | yes | 0.79 | 0.33 | 2 |
| 7. Re I | 31.5 | 432 | 0.040 | 1.75 | 1 | yes | 0.26 | 0.045 | 2 |
| 8. Fe II | 31.3 | 9,447 | 0.055 | 1.60 | 1 | yes | 0.016 | 0.31 | 3 |
| 9. Er I | 67.0 | 232 | 0.057 | 1.58 | 1 | yes | 0.83 | 0.66 | 1 |
| 10. Nb I | 59.0 | 509 | 0.060 | 1.55 | 1 | no | 0.67 | 0.0020 | 0 |

The last but one column is the better guide: the corrected test of the survey on all NIST lines. It leaves **Zr I** as the only open case (0.041 after correction for the 242 spectra of the survey), followed by Nb I. For both, NIST lists too few configurations to compare them with theory. An independent line list of Zr I would be the most useful next test.

**By research priority.** One point for each mark; the rules were frozen before the runs. Points say what to look at next, not what is real.

| Rank, spectrum | Points | p < 0.05 | p < 0.01 | Holdout p < 0.05 | Stable peak | Moved terms p < 0.05 | Same k in the unlisted allowed lines |
|---|---|---|---|---|---|---|---|
| 1. Ti I | 6 | ● | ● | ● | ● | ● | ● |
| 2. Co I | 5 | ● | ● | ● | ● | ● |  |
| 3. Ag II | 4 | ● | ● |  | ● | ● |  |
| 4. Zr I | 3 | ● |  | ● | ● |  |  |
| 5. Fe II | 3 |  |  | ● | ● | ● |  |
| 6. Sm II | 2 | ● |  |  | ● |  |  |
| 7. Nd II | 2 | ● |  |  | ● |  |  |
| 8. Re I | 2 | ● |  |  | ● |  |  |
| 9. Zn I | 2 |  |  |  | ● | ● |  |
| 10. H I | 2 |  |  |  | ● | ● |  |
| 11. Ne II | 2 |  |  |  | ● | ● |  |
| 12. Co II | 2 |  |  |  | ● | ● |  |

All 94 spectra with both ranks: [`leaderboard.csv`](leaderboard.csv). 200,000 simulations per test for the other 88 spectra.

## 5. What follows

* The recurrences differ from atom to atom because their lines are grouped differently, and the size of a list decides how large the nominal significance gets.
* The clue worth following was not the size of sigma but *what carries the wave*: transition arrays, their distance and their width. The study [`../scaling_law`](../scaling_law/REPORT.md) turns this into a formula and tests it on 164 lists that had never been used here.

**Limits.** Six spectra were chosen for being conspicuous. The clumping model has two parameters that were fitted to the same lists. The stand-ins for confinement measure transition types, not confinement. The comparisons in section 2 are descriptive and were not corrected for their number.

## 6. Files

| | |
|---|---|
| [`PROTOCOL.md`](PROTOCOL.md) | frozen rules |
| `runs/` | raw counts of all 18 runs, per batch of 5,000, with histograms and checksums |
| `significance.json`, `significance.csv` | p-values, intervals, sigma, corrections, verdicts |
| `leaderboard.csv` | all 94 spectra, both rankings |
| `compare/` | the comparisons of sections 1 to 4 |
| `hp_engine.py`, `levels.cpp`, `hp_run.py` | simulation: `python hp_run.py` |
| `hp_compare.py`, `hp_source.py`, `hp_check_ag.py`, `hp_widths.py`, `hp_summary.py`, `hp_figures.py` | analysis, tables, figures |
| `../../tests/test_high_precision.py` | tests |
