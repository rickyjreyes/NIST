# Fe II and Kurucz: nulls, power and limits

The recurrence at k = 31.3265 is really in the Fe II line list, and the author's frozen test found it again in Kurucz's list. **Neither shows a wave beyond clumped lines, and the two lists are not independent.** All numbers: [`results/fe_dependence.json`](results/fe_dependence.json), [`results/fe_bounds.json`](results/fe_bounds.json), [`fe_power.csv`](fe_power.csv).

## 1. The tests

| Test | List | Null | D | p | Outcome |
|---|---|---|---|---|---|
| Original peak, 160 bins | NIST, 9,447 lines | independent lines | 315.7 | 0 of 5,000; 0 of 20,000,000 | passed, null too simple |
| Peak at any k | NIST | clumped, corrected (full survey) | – | 0.31; after 255 spectra 1 | not significant |
| Excess at the k of its own peak | NIST | clumped, corrected | – | 0.029, k chosen on these data | lost by correction |
| **V1, frozen by the author** | Kurucz, 26,351 lines | independent lines | 70.0 | **0.0002** (0 of 5,000) | **PASS** by its own rule |
| **K2** | the same | clumped, corrected | 41.1 | **0.34** (6,788 of 20,000) | failed |
| **K3** | 19,380 lines that NIST does not list | clumped, corrected | 5.8 | **0.48** (9,607 of 20,000) | failed |

D is the improvement of a Poisson fit by a wave at the fixed k. It is larger in V1 because V1 uses 160 bins over the whole list and the survey 160 bins per decade. In V1 the best k of the scan is 21.97, not 31.33.

**Why the first null does not count.** It places lines independently. Real lines come in multiplets, so their number per bin scatters more than independent lines would. The Poisson null fails four checks of this kind ([`../extreme_tail_20m/REPORT.md`](../extreme_tail_20m/REPORT.md)). The clumped null keeps the smooth density and the clumping measured in the list, fitted with the peak removed. It gives 5 to 8% false alarms at a 5% limit. Rejecting independent lines shows that lines are not independent. It does not show a wave.

## 2. How strong a wave could still be there

A wave exp(A cos(k ln ν + φ)) with random phase was put into 4,000 clumped lists for each of 13 amplitudes. k is fixed.

![Power](figures/fig3_power.png)

| List | Measured amplitude | Limit of D at 5% | Found in 80% if A = | in 95% if A = | Excluded at 95%: A above | at 99% |
|---|---|---|---|---|---|---|
| NIST | 0.25 | 288 | 0.33 | 0.41 | 0.43 | 0.50 |
| Kurucz, all | 0.056 | 116 | 0.125 | 0.163 | **0.117** | 0.145 |
| Kurucz, not in NIST | 0.024 | 23 | 0.067 | 0.087 | **0.057** | 0.073 |

* The measured amplitude is that of the fit. It contains whatever the clumps contribute by chance.
* Limits come from inverting the test: A is excluded at 95% if fewer than 5% of lists with a wave of A give a D as small as the measured one.
* **A wave as strong as in NIST (0.25) would be found in Kurucz practically always** (4,000 of 4,000 lists). The earlier figure of 99% holds for 0.2 (99.7% here). It is excluded in all Kurucz lines, and far more clearly in those NIST lacks.
* A wave below 0.06 in the unlisted lines is **not** excluded.
* With NIST alone the formal lower limit at 95% is 0.04. That is the fixed-k test on the data that gave k, so it is not evidence for a wave. For the same reason the 5% point here (288, measured 305) must not be read as a detection.
* All this holds if clumps are described well by a log-normal process with one strength and one range. A wave confined to part of the range, or to some multiplets, was not simulated.

**Not identifiable:** an amplitude of a *physical* wave separate from the grouping of configurations. Both make the same curve, because every sum of groups is a sum of cosines in k ([`OBSERVABLE_MAPPING_DERIVATION.md`](OBSERVABLE_MAPPING_DERIVATION.md)).

## 3. NIST and Kurucz share the atom

| | |
|---|---|
| Kurucz lines that are NIST lines (within 0.1 cm⁻¹) | 6,971 of 26,351 (26%) |
| NIST lines found in Kurucz | 6,623 of 9,862 (67%) |
| Kurucz levels that are NIST levels | 703 of 794 (89%) |
| Kurucz lines that join two levels listed by NIST | 22,617 of 26,351 (86%) |

Wavenumbers in this file are differences of levels. So the positions of 86% of the lines follow from level energies that NIST lists too. The strengths are calculated, the selection is Kurucz's.

| Lines of Kurucz's list | Number | Amplitude at k = 31.33 | Phase |
|---|---|---|---|
| in NIST | 6,971 | **0.233** | −0.89 |
| not in NIST | 19,380 | **0.024** | 1.08 |
| 2,500 with the largest gf | 2,500 | 0.41 | −0.76 |
| 5,000 | 5,000 | 0.29 | −0.91 |
| 10,000 | 10,000 | 0.16 | −0.92 |
| 20,000 | 20,000 | 0.09 | −0.60 |
| *NIST itself* | 9,862 | *0.25* | *−0.74* |

The wave sits in the strong lines, which are also the lines observers list. Adding weaker lines dilutes it. So V1 passes because Kurucz's file contains the NIST lines, and K3 fails because it leaves them out. The likely reason is ordinary: strong lines come from few configurations (3d⁶4s, 3d⁶4p, 3d⁵4s4p) and therefore from few energies. This table was made after the tests and explains them. It is not a test.

## 4. What is established

| Statement | |
|---|---|
| The peak exists in the NIST list at 120, 160 and 200 bins | yes |
| It can be found again in a file with the same atom and many of the same lines | yes |
| This file is an independent replication | **no** |
| The peak is stronger than clumped lines make it | **no** (0.31; Kurucz 0.34 and 0.48) |
| A physical wave or a WCT mechanism is shown | **no** |

Second implementation ([`cr_verify_rest.py`](cr_verify_rest.py)): V1 D = 70.03, 0 of 20,000; K2 p = 0.342; K3 p = 0.478.

`python cr_fe.py <gfall.dat>` repeats sections 2 and 3. `gfall.dat` is not in the repository; its SHA-256 is in [`results/kurucz_clumped.json`](results/kurucz_clumped.json).
