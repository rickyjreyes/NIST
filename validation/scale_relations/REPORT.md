# How the scale of one system follows from the scale of another

Scope: [`RESEARCH_SCOPE.md`](../../RESEARCH_SCOPE.md). The question is not whether systems have equal k, but whether one relation explains why k differs, and what stays the same.

**Inside two families of systems, yes. Between atoms, black holes and particle spectra, this is still unresolved.**

* **Molecules (new data, predictions frozen first).** One number, the ratio ω/B of vibration to rotation, orders the recurrence curves of 102 molecules. The size of the energies does not. C₂ and Na₂ differ by a factor 11.7 in energy, have equal ω/B, and have the same curve. Seven of eight frozen endpoints passed, one failed.
* **Atoms (examined data).** The relation predicts how a recurrence changes from one ion to the next, peak by peak. One common stretch factor for a whole curve fails.
* **What supplies the numbers is ordinary quantum mechanics.** The relation says how known ratios turn into k. Nothing here is specific to WCT, and no new law is shown.
* **Between domains** no transformation has been derived. For black holes, CMS and LHCb at least one input is missing (section 5). That is an open point, not a failed test.

![Governing ratio](figures/fig1_governing.png)

## 1. What the relation says about differences

k<sub>i,n</sub> = 2πn/|β<sub>i</sub> ln(λ<sub>i,2</sub>/λ<sub>i,1</sub>)| gives each system its own k. From it follow ([`DERIVATION.md`](DERIVATION.md)):

| Change | Effect | What stays |
|---|---|---|
| All energies times one factor | none | the whole curve |
| Observable x → x<sup>β</sup> | k → k/β | β·k and the harmonics |
| Ratios change | every peak moves by its own amount | the turns n of the pairs that make this peak, while it survives |

The first two are mathematics and hold for any list of positive numbers. The third needs physics, because someone has to say how the ratios change.

## 2. Molecules: the prospective test

**Order.** Rule, predictions for 163 molecules and the power calculation were pushed (`41e3e6b`). Then the measured constants were downloaded from the [NIST Chemistry WebBook](https://webbook.nist.gov/chemistry/) and evaluated once. NIST has the needed constants for 102 of the 163, and for 10 of 39 pairs of hydride and deuteride.

![Endpoints](figures/fig3_molecules.png)

| | Frozen statement | Result | Compared with | p, corrected | |
|---|---|---|---|---|---|
| M1 | Deuteride from its hydride and the masses, curve | 0.96 | 0.78, hydride unchanged | 0.003 | passed |
| M2 | The same, k within 3% | 8 of 10 | 2 of 10 | 0.03 | passed |
| M3 | Curve from first principles | 0.93 | 0.61, exchanged | 0.0004 | passed |
| M4 | k within 3% | 75% | 32% | 0.0004 | passed |
| M5 | Curve from ω/B alone | 0.83 | 0.59 | 0.0004 | passed |
| M6 | k within 3% from ω/B alone | 60% | 32% | 0.0004 | passed |
| M7 | Curve of the molecule nearest in ω/B | 0.89 | 0.74, nearest in energy | 0.0004 | passed |
| M8 | Moving a neighbour's curve beats the direct calculation | 0.91 | 0.93 | 1 | **failed** |

"First principles" means density functional theory and the radial equation. Its only inputs are nuclear charges and masses.

![Two pairs](figures/fig4_examples.png)

**How much of this is special?** Checked after the result ([`results/after.json`](results/after.json)):

* **k itself is a coarse measure here.** In 74% of the molecules k sits at 3 or 5 turns per factor 2 (27.2 or 45.3), rarely at 2. The reason is arithmetic: rotational lines lie at 1, 2, 3, 4 … 8 times one energy in every molecule. That is why chance is as high as 32%. The upper end of N in our list (10) was our choice.
* **Within one class** (hydrides, oxides, fluorides, equal atoms) the exchange is stricter. Chance rises to 0.83 for curves and 48% for k. The predictions stay above it (0.93 and 75%, p = 0.00005). For ω/B alone it is close: 60% against 50%, p = 0.004.
* **ω/B is the best single number:** the nearest molecule in ω/B matches with 0.92, in reduced mass 0.88, in B 0.86, in ω 0.72.
* **Equal ratio, different energy** (50 pairs, factor 1.9 in the median): match 0.92, same k in 66%. **Equal energy, different ratio** (73 pairs, factor 2.9): 0.62 and 15%.
* **Second calculation with separate code** ([`sr_check.py`](sr_check.py), plain Fourier power): curves 0.95 against 0.61 exchanged, k within 3% in 91% against 40%. From ω/B alone 0.89 against 0.59, and 72% against 40%.
* **Misses** are mostly jumps between two peaks of nearly equal height, such as 27.9 and 45.2. H₂ and HD are real failures (match 0.53 and 0.28).

## 3. Atoms: from one ion to the next

348 pairs of ions with the same number of electrons and the same groups of lines. All of them had been examined before, so this is not a blind test.

![Atoms](figures/fig2_atoms.png)

| | Statement | Result | p, corrected | |
|---|---|---|---|---|
| A1 | One stretch factor for the whole curve, from calculated ratios | correlation 0.02 | 0.68 | **failed** |
| A2 | Its slope is 1 | 0.01 (−0.06 to 0.07) | 0.68 | **failed** |
| A3 | Moving every group by its calculated change matches better than leaving it | 0.49 against 0.34 | 0.0002 | passed |
| A4 | The same for k within 3% | 26% against 16% | 0.0495 | passed, barely |
| A5 | The moved curve beats the direct calculation of the ion | 0.49 against 0.40 | 0.007 | passed |

* **Why A1 failed.** Our rule was wrong, not the relation: it gave all pairs of groups one common factor. Ratios change by different amounts, so peaks move by different amounts and overtake each other. Even measured energies do not rescue it (0.09).
* **One peak at a time works** (added afterwards). The next ion's curve is higher at the predicted place (0.46) than at the old place (0.40, p = 0.007) and at the mirrored place (0.36, p = 0.001). The effect is clear but modest.
* **A5 in a fair version** (added afterwards, both sides with the same group shapes): 0.48 against 0.39, p = 0.00005. For k there is no gain, 25% against 24%.
* **Common factor against ratios.** With the other held fixed, similarity falls when the ratios change (−0.22, −0.37 to −0.05). For the common factor the fall is not established (−0.14, −0.30 to 0.04). The two numbers are not clearly different.

A5 passed for atoms and M8 failed for molecules. Knowing a neighbour helps where the theory is poor and does not where it is good.

## 4. Which invariants predict something

| Invariant | Under | Beyond Fourier mathematics? | Beyond conventional physics? |
|---|---|---|---|
| Whole curve, k, harmonics | common factor | no | no |
| β·k | power of the observable | no | no |
| n of the pairs in one peak | small changes of the ratios | only with calculated changes | no |
| ω/B | change of molecule | **yes**, M5 to M7 | no: vibrator and rotator |
| ln(ω/B) − ½ ln μ | change of isotope | **yes**, M1 and M2 | no: nuclei move in one potential |

## 5. Between domains: what is missing

A test needs ratio, β and n from outside the spectrum.

| System | Ratio | β | n | Map to another domain | State |
|---|---|---|---|---|---|
| Atoms | calculated | 1 | from the pairs in phase | none | tested along equal electron numbers |
| Molecules | calculated | 1 | from the pairs in phase | none | tested, frozen |
| Black holes | 2η with η = 0.95162 assumed; how generations mix is not predicted | 1 | assumed 1 | none | unresolved |
| CMS | no pair of states identified; background not known well enough | 1 | – | none | unresolved |
| LHCb | none; the published number is a slope | 2 for q² against mass | – | none | unresolved |

One could always choose ln q<sub>i</sub>/ln q<sub>j</sub> = k<sub>j</sub>/k<sub>i</sub> afterwards. That fits everything and says nothing, so it was not done, and no constants were searched. The frozen GWTC prediction k = 9.7 is untouched.

**A check inside GWTC** (338 known events; it tests how a change of observable acts, not whether the wave is real): k = 10.14 in chirp mass, 10.40 in total mass, 10.37 in the larger mass and 9.82 in the mass seen at the detector. The smaller mass gives 13.9, so there k is not kept.

**What would close the gap:** a derivation that fixes, for two domains, the ratio and n from one common input, written down before the comparison. We did not find one, in the WCT texts or elsewhere.

## 6. Class of every result

| Result | Class |
|---|---|
| Common factor leaves the curve; power β divides k | Mathematical identity |
| Shift of one peak | Derived, first order |
| M1 to M7 | Independent prediction, validated on new data; conventional mechanism |
| A3 to A5, single peaks | Retrospective; conventional mechanism |
| A1, A2, M8 | Failed |
| Common mechanism of atoms, black holes and particle spectra | Unresolved |
| Evidence specific to WCT | None |

## 7. Limits

* **The molecular lists are built** from measured constants (v up to 3, N up to 10). They are not lists of observed lines. Splitting by electron spin is left out.
* **Some deuteride constants may have been derived from the hydride** by the authors of the tables. M1 and M2 would then be partly built in. The pages do not say so for each number.
* **A reading error was found before any k was calculated:** the frozen reader dropped digits in small print, and with them the power of ten in D for KH, RbF and PbO. `sr_read.py` corrects it. For CaH, CsH and GeF the page itself lacks the power of ten, and the frozen rule for a missing D was used.
* **The calculation was repaired once before freezing:** N₂, CaO, SrO, CsO and BaO needed a scan from shorter bonds. The planned list was shortened for computing time.
* **Power** ([`results/power.json`](results/power.json)): M3 to M6 would pass even if all constants were off by 30%, so passing does not show precision. With exchanged molecules one of 30 simulated tests exceeded 2.6σ.
* The first download started by mistake before the freeze was public. It was stopped, the pages were deleted unread, and the download was repeated after the push.

## 8. Repeat it

```
python sr_atoms.py pairs; python sr_atoms.py; python sr_peak.py; python sr_fair.py; python sr_between.py
python sr_potential.py                      # about an hour and a half
python sr_molecules.py freeze|fetch         # done once
python sr_read.py; python sr_molecules.py evaluate; python sr_after.py; python sr_check.py; python sr_figures.py
python -m pytest tests/test_scale_relations.py
```

The atomic part needs the caches of `../physical_closure`. Rules and their changes: [`PROTOCOL.md`](PROTOCOL.md). Tables: `molecules.csv`, `isotopes.csv`, `pairs.csv`, `peaks.csv`.
