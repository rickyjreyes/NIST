# Do transition groups realize the scale–winding relation? Result

The relation from the manuscript *Scale-Invariant Spectral Geometry of Curvature–Torsion Confinement* (24 December 2026) is

    k = 2π n / |β ln(λ₂/λ₁)|

**Partly. Pairwise phase closure has a mathematical counterpart in atoms, but the specific one-ratio, one-integer selection rule did not predict the dominant frequency reliably.**

Scope: see [RESEARCH_SCOPE.md](../../RESEARCH_SCOPE.md). The frozen single-pair model is an auxiliary physical hypothesis, not a necessary consequence of the author's variable-scale framework.

* **The counterpart.** An atom's lines fall into groups, one for each pair of electron configurations. For two narrow symmetric groups with mean energies E₁ and E₂, pairwise phase closure occurs at k = 2πn / |ln(E₂/E₁)|. Actual spectral maxima also depend on the group shapes, background, weights and other groups. The relation gives the phase condition, with β ln(λ₂/λ₁) = ln(E₂/E₁) for that observable assignment.
* **One ratio, one integer: failed.** On 74 ions whose frequency nobody had calculated, 4.1% were right within 3%. Chance gives 3.1%.
* **All ratios of an ion together: passed.** 23.0% right, chance 4.6%. The predicted curves correlate with the measured ones by 0.49, chance 0.02.
* **Not across the periodic table.** The rule fixed in advance asked for half of the ions. Three out of four are missed.

Everything that works here follows from ordinary atomic structure.

| Question of the request | Answer | Section |
|---|---|---|
| Which ratio? | The mean energies of two transition groups. Hartree–Fock gives them without looking at the spectrum | 2 |
| Which exponent β? | Not measurable alone. Only β ln(λ₂/λ₁) shows. Calculated ratios need no stretching (slope 1.0000 ± 0.0004 at charge 9 and more) | 2 |
| Which integer n? | Whole turns of phase between the two groups. Their widths select it. It is not a winding number of an orbit | 2 |
| Which selection rule? | Electron configurations and Δl = ±1 | 2 |
| Is there a progression E, qE, q²E …? | No. The groups lie as irregularly as random ones (514 spectra, p = 0.78) | 3 |
| Do the selected group ratios predict α = k<sub>i</sub>/k<sub>j</sub>? | No (correlation 0.04, p = 0.30). With all groups weakly (0.29, p = 0.00005). The ratio identity itself holds for q defined from observed k. | 3 |
| Do spectra fall into families of one form? | No. The largest families are as large as in catalogues without a wave. Only ions with equal electron numbers are alike | 4 |
| Is k a property of the atom? | Only in part. Only a quarter of the steady lists keep k when all allowed lines are used | 5 |

*Chance* means that whole isoelectronic sequences exchange their predictions.

The derivation is in [`MANUSCRIPT.md`](MANUSCRIPT.md) ([historical PDF; pre-clarification wording](MANUSCRIPT.pdf)), the rules in [`PROTOCOL.md`](PROTOCOL.md). Sections 2 to 5 use lists examined before: they describe, after the fact. Section 1 is the blind test.

## 1. The blind test

![Blind test](figures/fig9_blind.png)

196 ions had energy levels at NIST but no scanned line list. Protocol, code and list of ions were committed first (`9fcae18`), then the unread tables (`f01248f`), then the predictions (`d0ec7aa`), and the energies were read once (`f8d63c4`). 74 ions had enough measured levels.

| | Endpoint | Value | Chance | p, corrected | |
|---|---|---|---|---|---|
| T1 | Curve of the calculated lines, correlation | 0.49 | 0.02 | 0.0003 | passed |
| T2 | Its highest peak within 3% | 23.0% | 4.6% | 0.0003 | passed |
| T3 | **One ratio, one integer** within 3% | 4.1% | 3.1% | 0.40 | **failed** |
| T4 | All groups, closed form, within 3% | 20.3% | 4.1% | 0.0003 | passed |
| T5 | Own energies against exchanged ones inside the ion, correlation | 0.49 | 0.22 | 0.0004 | passed |
| T6 | Correlation of ln k between ions | 0.31 | 0 | 0.010 | passed |
| T7 | Mixing of configurations improves the curve | +0.015 | 0 | 0.38 | failed |

* Ions without any line list (43): 30.2%, chance 4.5%.
* Copy of the nearest known ion of the same sequence: 9.5%.
* With NIST's own calculated levels added (155 ions): 38.1%. There theory is partly compared with theory.
* The ions have charges from 2 to 43. No neutral atom is among them.

**Asked after the result was known** (`pc_after.py`):

* Without spin–orbit coupling the hit rate falls from 23.0% to 10.8%, and with every group collapsed to its mean energy to 6.8%. The structure inside the groups matters as much as the ratios between them, and the simple selected-pair predictor omits it.
* One ratio with one integer does not even give one of the four highest peaks more often than chance (10.8% against 8.9%, p = 0.34). On the examined lists it had seemed so (18.7% against 9.0%).

`pc_check.py` repeats the test with other code: same lines in all 71 ions it can read, 23.9% against 4.1% for all lines, 4.2% against 2.2% for one ratio. With its slightly different background 37% of the ions get another highest peak. Many spectra have several peaks of nearly the same height.

## 2. The inputs

![Three examples](figures/fig1_relation.png)

Mo XVI shows the relation in pure form: two narrow groups, n = 2, predicted 38.27, measured 38.48. Such spectra are rare.

| Error of the calculated energy of a group (median of ln E) | neutral | 1+ | 2+ | 3–4+ | 5–8+ | 9+ and more |
|---|---|---|---|---|---|---|
| Hartree–Fock | 0.076 | 0.044 | 0.029 | 0.012 | 0.006 | 0.0007 |
| corrected with the neighbour of the isoelectronic sequence | 0.071 | 0.036 | 0.020 | 0.0075 | 0.0023 | 0.0003 |

The correction joins the two results that had survived earlier, energies of groups and likeness of isoelectronic ions. It makes the energies better, but not k. An earlier attempt, a smooth correction across elements, made the energies worse and was dropped.

![Hit rates](figures/fig2_rates.png)

On 556 examined lists one ratio with one integer is right in 5.6% even with *measured* energies (chance 2.8%). After correction for all 155 tests that is not significant. All groups together reach 25.9%, with Hartree–Fock 23.0% (chance 3%).

**Why the rule had to be fixed first:** with free choice of the pair and the integer, 88% of the lists contain a match, and 82% do with the groups of a foreign ion.

## 3. Progressions and ratios between ions

* No ladder: the groups are no more regular than random ones. A first run said otherwise for ions with one electron. The reason was that some of their groups coincide exactly. Both runs are in `results/inputs.json`.
* Dilation holds. Ions with one electron and the same groups have the same curve (correlation 0.94 to 0.99), although their energies differ by factors up to 6.
* The table for α is in `results/ratios.json`.

![Isoelectronic sequences](figures/fig4_sequences.png)

## 4. All pairs, harmonics and families

All 325,221 pairs were compared, and the whole chain from the scan to the families was run on 40 catalogues without any wave.

| | Real | Clumped lines | Random groups |
|---|---|---|---|
| pairs with the same k within 3% | 3.4% | 4.1 ± 0.1% | 3.7 ± 0.1% |
| mean likeness of the harmonics | 0.096 | 0.100 ± 0.009 | 0.093 ± 0.008 |
| largest family, harmonics | 171 | 188 ± 32 | 173 ± 33 |
| largest family, scaled curve | 25 | 38 ± 9 | 32 ± 6 |
| largest family, scaled density | 26 | 27 ± 5 | 19 ± 4 |
| lists in families of five or more, scaled curve | 305 | 243 ± 22 | 261 ± 19 |
| lists in families of five or more, scaled density | 90 | 66 ± 9 | 49 ± 6 |
| *extra likeness of ions with equal electron numbers* | | | |
| harmonics | 0.27 | 0.09 ± 0.02 | 0.09 ± 0.01 |
| scaled curve | 0.11 | 0.04 ± 0.01 | 0.05 ± 0.01 |
| scaled density | 0.085 | 0.035 ± 0.005 | 0.035 ± 0.003 |

(Families: average likeness above 0.5. The range is one standard deviation between catalogues.)

* **No general common form established by these tests.** The largest families are as large as without a wave, and the harmonics look the same. Their phase ψ₂ gathers around zero, but it does so without a wave too.
* **Ions with equal electron numbers are alike.** This goes clearly beyond the null. It is what an equal shell structure gives.
* **The largest density families are mostly lithium-like ions.** Of the 58 lists in the four largest, 47 have three electrons, and 40 contain exactly the same 26 transitions.
* **Templates:** the mean of the other ions with equal electron number predicts a withheld ion better than a foreign mean (0.26 against 0.12 for the curve). The likeness is real but small.
* With 20 catalogues of each kind the smallest possible p-value is 0.048. None of these comparisons can pass the correction for all tests, so the table gives distances instead.

![Harmonics](figures/fig7_harmonics.png)

![The largest families](figures/fig6_overlays.png)

![All pairs](figures/fig5_pairs.png)

## 5. What the catalogue does

| Steady lists, k stays within 3% | Lists | Share |
|---|---|---|
| only lines with an observed wavelength | 121 | 69% |
| a random half of the lines | 240 | 54% |
| the stronger half | 132 | 30% |
| all lines that the levels in the list allow | 199 | 25% |

Fe II keeps k = 31.17 in random halves and with observed wavelengths only. With the stronger half it is 8.7 and with all 57,112 allowed lines 24.1.

![Changed lists](figures/fig8_catalogue.png)

## 6. Data

1,072 of the 1,079 NIST lists of natural elements, each once; seven stay closed. 807 lists of 98 elements can be scanned, the other 265 are too short. The 586 spectra of 94 elements compared before (171,405 pairs) are all among them except Ga VII, whose range is just below the limit. The number of pairs is now 325,221.

Only 268 of the 807 frequencies are the same within 3% in at least 26 of 29 settings (7 bin widths with 4 shifts, and no bins).

![Periodic table](figures/fig3_periodic.png)

## 7. Limits

* Neutral and singly charged atoms were only tested on examined ions. There the rate is lowest (10% and 12% for all calculated lines).
* 74 ions are too few to exclude a weak effect of one ratio. On 499 examined ions it is right in 5.8%, chance 2.5%.
* The method was developed on examined ions. The blind test removes this bias for section 1 only.
* Unmarked calculated levels may remain in the NIST tables of highly charged ions.
* Fe II beyond 50,000 cm⁻¹ and the 108 open predictions were not touched.

## 8. Files

| File | Content |
|---|---|
| `PROTOCOL.md` | definitions, tests and changes: part A examined spectra, part B blind test |
| `ions.csv`, `elements.csv` | every spectrum and every element |
| `spectra.csv` | all 29 values of k, uncertainties, harmonics, phases, secondary frequencies |
| `groups.csv.gz`, `closure.csv` | groups with measured and calculated energies; predicted ratio, integer and k per list |
| `pairs.npz`, `families.csv` | three likeness values for all pairs; families |
| `levels/` | blind test: ions, raw tables, predictions, result |
| `rest/` | the last 62 NIST lists, never opened before |
| `lists.csv`, `complete.csv`, `regular.csv`, `exponents.csv`, `null.csv` | all lists; changed catalogues; regularity; sequences; settings of the null model |
| `results/` | results of all tests; `tests.json` has all p-values with correction |
| `pc_*.py`, `rest.py` | code; `pc_check.py` is the independent check, `pc_after.py` what was asked afterwards |
| `figures/` | charts as PNG and PDF |

To repeat everything (some hours on four processors):

    python pc_lists.py; python pc_measure.py; python pc_groups.py; python pc_closure.py; python pc_complete.py; python pc_inputs.py
    python pc_null.py; python pc_pairs.py envelopes; python pc_pairs.py nulls cox 0 20; python pc_pairs.py nulls clusters 0 20; python pc_pairs.py
    python pc_draws.py; python pc_ratios.py; python pc_tables.py; python pc_blind.py develop; python pc_blind.py evaluate; python pc_check.py; python pc_after.py; python pc_figures.py
