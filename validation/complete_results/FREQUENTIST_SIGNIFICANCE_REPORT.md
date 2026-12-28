# All p-values of the project

**No statement that is specific to WCT survives its correction against conventional physics. No single frequency survives a null that respects clumped lines. What survives is ordinary atomic and molecular structure.**

| File | Contents |
|---|---|
| [`registry.csv`](registry.csv), [`registry.json`](registry.json) | 164 statements in 14 families, one row each: prediction, acceptance condition, development or holdout, data, independent units, null and its reason, effect, local p, draws and exceedances, 95% limits of the simulated p, corrected p, σ, power, shared data, WCT-specific or not |
| [`all_pvalues_roles.csv.gz`](all_pvalues_roles.csv.gz) | the 19,749 stored p-values, each with its role |
| [`results.csv`](results.csv) | the shorter table behind the registry |

![Overview](figures/fig2_overview.png)

## 1. The 19,749 numbers

| Role | Number |
|---|---|
| One spectrum in a survey of many | 6,838 |
| The same number stored again (two files, or two tables, for one spectrum) | 4,129 |
| Endpoint, control, setting or part of a statement | 4,035 |
| Corrected copy of another p-value | 2,988 |
| At the limit of the simulation, or exactly 1 | 1,759 |

5,772 of them lie at or below 0.05. **That is not a count of discoveries.** Most use the independent-line null, which nearly every real list fails, and most belong to a few data sets looked at again and again. The roles come from file names, entry names and equal values, so they are approximate, and the number of repeats is a lower bound. The table was made before the last tests of this study. The new p-values are in the registry.

The 164 statements are the hypotheses behind these numbers, collected by hand. They are the units that get corrected.

## 2. By family

Families hold one question each. "In family": Holm inside it. "Over all": Holm over all 137 statements with an adequate null. The other 27 have no valid p because the null is too simple.

| | Question | Statements (adequate) | Pass in family | Pass over all |
|---|---|---|---|---|
| F1 | Fe II: recurrence beyond clumped lines | 17 (2) | 0 | **0** |
| F2 | Fe II in Kurucz's list | 3 (2) | 0 | **0** |
| F3 | Another single spectrum | 13 (6) | 0 | **0** |
| F4 | Many spectra share a frequency or a rule for it | 14 (10) | 1 | **0** |
| F5 | Conventional energies give curve and k, atoms | 34 (34) | 27 | **25** |
| F6 | One ratio and a whole number, atoms | 13 (13) | 1 | **0** |
| F7 | WCT geometry better than chance | 10 (10) | 2 | **2** |
| F8 | WCT geometry better than conventional | 15 (15) | 1 | **0** |
| F9 | Curves carried between systems by energy ratios | 10 (10) | 4 | **2** |
| F10 | Calculated molecules, first set | 4 (4) | 4 | **4** |
| F11 | Calculated molecules, frozen new set | 4 (4) | 3 | **1** |
| F12 | One pair, WCT loop, new molecules | 5 (5) | 0 | **0** |
| F13 | Constants, multiples of 9.7 | 16 (16) | 0 | **0** |
| F14 | One shape across domains | 6 (6) | 0 | **0** |

* **F7, the two passes.** The curvature–torsion quantity of Hartree–Fock orbits puts the groups of lines in a better order than guessing: 0.71 against 0.50 in 420 lists (p = 7·10⁻⁵) and 0.90 against 0.50 in 52 neutral atoms (2·10⁻⁵). Any quantity that grows with binding does this. The plain size of the same orbit reaches 0.94 and 0.84, Hartree–Fock itself 0.95 and 0.93. So this is no evidence for WCT.
* **F8, the pass in the family** is N4 (p = 0.002, in family 0.032, over all 0.21). It rests on three metals in part: without Co, Ni and Pt p = 0.016. With squared conventional quantities p = 0.21.
* **F4, the pass in the family:** k follows the length of the list. That is a property of the measurement.
* **F6, the pass in the family:** one pair with Hartree–Fock energies in 556 examined ions, 5.9% against 2.7%. In the blind ions it did not repeat (4.1% against 3.1%, p = 0.40).

## 3. The main numbers

σ is one-sided. "≥" means that no simulated case reached the value. Then p is a limit set by the number of draws. The last column is the 95% upper limit of the true probability.

| Statement | p, local | σ | p, over all | σ | True p below (95%) |
|---|---|---|---|---|---|
| Fe II, 20 million independent-line lists | 5·10⁻⁸ | ≥ 5.33 | no valid p | – | 1.5·10⁻⁷ under this null |
| Fe II, clumped lines, any k | 0.31 | 0.49 | 1 | – | 0.33 |
| Fe II in Kurucz, author's frozen test, independent lines | 0.0002 | ≥ 3.54 | no valid p | – | 0.0006 under this null |
| the same, clumped lines (K2) | 0.34 | 0.41 | 1 | – | 0.35 |
| Kurucz lines missing in NIST (K3) | 0.48 | 0.05 | 1 | – | 0.49 |
| 88 blind ions, calculated lines, curve | 2·10⁻⁶ | ≥ 4.61 | 0.0003 | 3.46 | 6·10⁻⁶ |
| 86 new molecules, calculated curve (V1) | 5·10⁻⁶ | ≥ 4.42 | 0.0006 | 3.22 | 1.5·10⁻⁵ |
| New molecules, k within 3% (V2) | 0.0005 | 3.29 | 0.051 | 1.63 | 0.0006 |
| WCT geometry on neutral atoms (N4) | 0.0021 | 2.86 | 0.21 | 0.82 | 0.0028 |
| WCT loop, new molecules (W3, W4, W5) | 1; 1; 0.99 | < 0 | 1 | – | – |

**The 5.33σ of Fe II is the number of simulations, not a discovery.** It rejects independent lines. It says nothing about a wave.

## 4. The 500,000 draws

"Zero of 500,000" belongs to a **conventional** prediction.

| | |
|---|---|
| Prediction | curve and k of 88 ions from Hartree–Fock and Slater–Condon theory; all calculated lines, or all groups |
| Frozen | before the levels of these ions were opened (74 and 14 ions). No fit afterwards |
| The control itself | chosen **later**, on data already seen |
| Statistic | mean agreement of curves, or share of k within 3%. **High is good**, one-sided |
| One draw | every isoelectronic sequence gets the predictions of one other sequence, ion by ion in order of charge |
| Matched | *free*: nothing. *Same shell*: kind and row of the open shell (3p with 3p). *Neighbour*: one or two electrons more or less |
| Not matched | the exact configuration, known levels, length of the list |
| Independent | the draws are, given the data. The **ions are not**: 88 ions form 35 sequences. That is why sequences move as blocks |
| Exchangeable | only roughly. Sequences differ in length, and a sequence never keeps its own prediction in a draw |

| Statistic | Observed | Free | Same shell | Neighbour | Exceedances | p | True p below (95%) |
|---|---|---|---|---|---|---|---|
| All lines, curve | 0.536 | 0.018 | 0.060 | 0.067 | 0 each | 2·10⁻⁶ | 6·10⁻⁶ |
| All lines, k within 3% | 30% | 4.1% | 7.1% | 5.4% | 0 each | 2·10⁻⁶ | 6·10⁻⁶ |
| All groups, curve | 0.375 | 0.038 | 0.046 | 0.071 | 0 each | 2·10⁻⁶ | 6·10⁻⁶ |
| All groups, k within 3% | 19% | 3.5% | 4.9% | 5.3% | 0 each | 2·10⁻⁶ | 6·10⁻⁶ |
| One pair and a whole number | 5.7% | 3.4% | 3.3% | 3.2% | many | 0.18; 0.27; 0.08 | – |
| k = 2π/ln q | 0% | 1.3% | 1.1% | 1.7% | all | 1 | – |

**This is strong evidence that atomic theory knows something about these spectra. It is no evidence for WCT.** The two rules closest to a WCT statement, in the last two rows, are the ones that fail.

## 5. Rules used

* p = (r + 1)/(n + 1), r exceedances in n draws, never 0. Clopper–Pearson limits for the true probability; for r = 0 about 3/n.
* Order of the corrections: searches inside a statement (frequencies, binnings, 255 spectra), then the family, then everything (Holm; Benjamini–Yekutieli in `results.csv`). Holm holds for any dependence.
* **No p-values were multiplied or combined across studies.** The blocks share data: Fe II occurs in families F1, F2 and F4, the 255 lists in F3, F4, F5 and F13, the 88 ions in F5, F6, F7 and F13.
* Correction "over all" is severe for registered tests with their own limit. Both are given. No WCT-specific verdict depends on the choice, except N4, which passes only the mildest one, inside its own four tests or family.
* For 28 statements the number of draws cannot be recovered from the stored p (pooled or combined tests). Their column is empty.
* Power is in the registry. It is known for F1, F2 and F12, in part for F4, F6 and F13, and was *not* calculated for F3, F7, F8 and F9. There a failure means "not shown".
* No Bayesian numbers are used.

A second program recomputes the main numbers and all corrections: [`cr_verify.py`](cr_verify.py), [`cr_verify_rest.py`](cr_verify_rest.py).

| | First | Second | Reason for the difference |
|---|---|---|---|
| Molecules V2, V4 | 0.0005, 0.0006 | 0.0007, 0.0007 | other random draws |
| Kurucz K2, K3 | 0.339, 0.480 | 0.342, 0.478 | other random draws |
| Kurucz, author's test | D = 70.03, 0 of 5,000 | 70.03, 0 of 20,000 | – |
| 88 ions, curve | 0.5364 | 0.5369 | the first compares every sixth k and the curves themselves, the second every k and their square roots |
| 88 ions, k within 3% | 26 of 88 | 26 of 88 | – |
| Holm, over all | | | agree to 6 digits |
