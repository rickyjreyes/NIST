# Inventory of all spectral results

Scope: [`RESEARCH_SCOPE.md`](../../RESEARCH_SCOPE.md). Every study once, with what passed and what failed. Numbers, nulls and corrected p-values are in [`results.csv`](results.csv) (one row per statement, more detail in [`registry.csv`](registry.csv)) and [`all_pvalues.csv.gz`](all_pvalues.csv.gz) (every p-value in every result file). Historical files are unchanged.

## 1. Studies

| # | Study, place | Data | Held up | Failed or open |
|---|---|---|---|---|
| 1 | Fe II log-cosine recurrence, `RESULTS.md` | 9,447 Fe II lines | k = 31.33 at 120, 160, 200 bins; above all 5,000 Poisson lists | null too simple, see 3 |
| 2 | Scans of the neighbours Ti, Cr, Mn, Fe, Co, Ni, `outputs/` | 6 elements | Co II at k = 30.2 (Poisson) | no common k |
| 3 | [`extreme_tail_20m`](../extreme_tail_20m/REPORT.md) (PR 11) | Fe II | 0 of 20,000,000 Poisson lists reach the peak | Poisson null fails 4 checks. Clumped lists: scan p = 0.055 at 160 bins, 0.16 over the three binnings |
| 4 | Final adversarial audit, branch `agent/final-adversarial-stat-audit` (PR 6) | Fe II, Co II | bootstrap, 3 binnings, Poisson-like nulls (p = 0.0002; 0.0118 after 59 tests) | verdict *conditional*. Held-out likelihood −12.2; stable at 70% of all bin numbers only; source export date not recoverable |
| 5 | Shared-frequency test, [`expanded_spectra`](../expanded_spectra) | 16 more spectra | – | no shared k |
| 6 | [`atomic_signatures`](../atomic_signatures/REPORT.md) (PR 14) | 79 spectra, 62 new | – | no spectrum passes. Excess at Fe II's k in the 62 (p = 0.006) not confirmed later |
| 7 | [`configuration_selection`](../configuration_selection/REPORT.md) | 32 to 94 spectra; 15 blind | phase structure inside Fe II, Co II, Cu II, Ti I | no property of the atom gives k; blind laws failed (p = 0.54 and 0.047 before correction) |
| 8 | [`high_precision`](../high_precision/REPORT.md) | 6 spectra, 20 million lists each | – | null of studies 6 to 8 raises 12 to 23% false alarms at 5%; corrected in 9 |
| 9 | [`full_survey`](../full_survey/REPORT.md) | 255 spectra, 161 not seen before | P4 similar curves for equal electron number; P5, P5b strength from groups | P1 one k for all (0.29), P2 own k repeats (0.33), P3 more than clumps (0.034, limit not met) |
| 10 | Pair comparison, `high_precision/compare` and [`physical_closure`](../physical_closure/REPORT.md) | 586 spectra, 171,405 pairs; then 807 lists, 325,221 pairs | isoelectronic lists resemble each other | no universal shape or family beyond null catalogues |
| 11 | [`scaling_law`](../scaling_law/REPORT.md) | 198 lists, then 102 + 164 unseen | curve from calculated groups 0.58 against 0.08 on **164 lists**, k within 3% for 32% against 4%; 0.20 against 0.06 on 102 lists | one constant, 4π/ln(3/2), powers of Z or charge, harmonics of one base: none |
| 12 | Mechanism behind 11 | same | energies of groups and their inner structure. Without spin–orbit splitting 23% → 11%, groups as points 7% (measured on the 74 ions of 14) | configuration mixing adds +0.015, not significant (T7) |
| 13 | [`curvature_torsion`](../curvature_torsion/REPORT.md) | **420 lists**; then **52 neutral atoms** | E1 order better than guessing; N4 (p = 0.002, 0.0086 of four) | E2 to E16, N1 to N3. The size of the orbit orders the lines better (0.94 against 0.71) |
| 14 | [`physical_closure`](../physical_closure/REPORT.md) | 556 examined ions, **74 blind** | T1, T2, T4, T5, T6: all lines or all groups | T3 one ratio with one integer (4.1% against 3.1%), T7 mixing |
| 15 | [`collective_closure`](../collective_closure/REPORT.md) | **14 blind ions**; GWTC, CMS, LHCb | N1 to N4: curve, k (9 of 14), four peaks, harmonics | N5 one loop, N6 multiples of 9.7, N7 Fe II beyond 50,000 cm⁻¹; no common invariant |
| 16 | [`scale_relations`](../scale_relations/REPORT.md) | 348 pairs of ions; **102 blind molecules** | M1 to M7: isotopes, calculated bonds, ω/B; A3 to A5 | A1, A2 shift of the highest peak; M8 |
| 17 | Raw-table and separate-code checks | parts of 10, 11, 14, 15, 16 | same k from separate code in all 807 lists and 14 ions; no lines mixed in from predicted levels | three reading errors found and corrected before evaluation, listed in the reports |
| 18 | This study | Kurucz Fe II; Fe II in ten binnings; 88 ions again; **86 new molecules** | V1, V2, V4: calculated molecules, ω/B. Author's V1 on Kurucz and V2 on bin numbers, each by its own rule. 88 ions against harder controls | Fe II against clumped lines in Kurucz (0.34; 0.48 in new lines). V3 typical curve as good. W1, W2 one pair. W3 to W5 WCT loop |

## 2. Overlaps

The same data were used several times. These blocks count once each:

| Block | Studies | Contains |
|---|---|---|
| Fe II | 1, 3, 4, 6, 8, 9; also in 11, 14 | one line list. Kurucz's list has the same levels |
| Survey lists | 6 to 11, 13 | 255 lists |
| Lists unseen until 11 | 10, 11, 13, 14 | 102 + 164. The 420 of study 13 lie outside |
| Blind ions | 14, 15, 18 | 74 + 14 ions, predictions frozen before opening |
| Neutral-atom levels | 13, 18 | 52 atoms, new configurations of elements already seen |
| Molecules, first set | 16 | 102 |
| Molecules, second set | 18 | 86 of 236 frozen predictions; the rest have no complete constants |

So there are **six** blocks in which a frozen prediction met unseen data with a clear positive outcome: the unseen lists, the 420 lists, the blind ions, the neutral-atom levels (controls) and both sets of molecules. The theory behind the prediction is the same in all: ordinary quantum mechanics.

Verdict on all of it: [`CONCLUSIONS.md`](CONCLUSIONS.md). What failed: [`NEGATIVE_RESULTS.md`](NEGATIVE_RESULTS.md).

## 3. What is still closed

* 87 of the 108 reserved ions. They have 2 to 5 known levels, too few for a frequency.
* The GWTC-7 predictions of `../collective_closure`, on their own schedule.
* 150 molecules with frozen predictions and without complete constants. They stay a prospective test when constants appear.
