# Can atomic transition groups realize the scale–winding relation? Physical inputs, limits and a blind test across the NIST database

*Draft. Authors, affiliations and acknowledgements to be added. Not submitted or deposited anywhere. Interpretation clarified 25 December 2026; see [RESEARCH_SCOPE.md](../../RESEARCH_SCOPE.md). The rendered PDF is historical. Frozen results are unchanged.*

## Abstract

The relation k<sub>n</sub> = 2πn/|β ln(λ₂/λ₁)| connects a recurrence in the logarithm of a quantity with the ratio of two eigenvalues, an exponent β and an integer n. It is exact mathematics. It becomes physics when ratio, exponent and integer are fixed without looking at the frequency. We ask whether atoms supply them. For two groups of spectral lines, each belonging to one pair of electron configurations, the interference of the groups gives the same relation, with β ln(λ₂/λ₁) = ln(E<sub>b</sub>/E<sub>a</sub>). The integer is the number of whole turns of phase between the groups, and the widths of the groups select it. The exponent cannot be seen alone, only its product with the logarithm.

We determined ratio and integer by one fixed rule for 556 NIST line lists with named configurations, out of 807 that can be scanned, from 98 elements. One ratio with one integer gives the measured k within 3% in 5.6% of the lists, chance 2.8%, even if measured energies are put in. All ratios of an ion together give 25.9%, chance 3.0%. We then froze the method and predicted 74 ions whose frequency nobody had calculated. One ratio with one integer failed: 4.1%, chance 3.1%, p = 0.40. All calculated lines together passed: 23.0%, chance 4.6%, corrected p = 0.0003, and the calculated curves correlate with the measured ones by 0.49, chance 0.02.

So the relation has a real counterpart in atoms, but not in the form of one ratio and one integer. The frequency of a spectrum is a compromise between many ratios. The groups show no geometric progression, and the frequency is right in about a quarter of the ions, not across the periodic table. It also depends on which lines are listed. Everything that works here follows from ordinary atomic structure.

## 1. The question

The manuscript *Scale-Invariant Spectral Geometry of Curvature–Torsion Confinement* [1] proves a set of results about an operator on closed curves. If the eigenvalues λ of some system enter an observable as x = Cλ<sup>β</sup> and a pattern repeats from one mode to the next, then it is periodic in ln x with a frequency k<sub>n</sub> = 2πn/|β ln(λ₂/λ₁)|. The manuscript also says what is missing: ratio, exponent, integer and the rule that selects the modes have to come from physics, independently of the measured frequency.

Earlier work on the spectra of the NIST database [2] gave clear answers to related questions, most of them negative.

| Earlier result | Value | Status here |
|---|---|---|
| One frequency for all atoms, k = 30.99248 [3] | p = 0.29 | failed, stays failed |
| Every atom its own stable frequency beyond the range it was found in [3] | p = 0.33 | failed, stays failed |
| Common form of the higher harmonics [3, 4] | no more than chance | failed; extended in 4.7 |
| Curvature and torsion of the electron orbit give k [5] | 2 of 20 checks | failed, not repeated |
| Neighbours in an isoelectronic sequence look alike [3] | p = 0.0001 | holds; used in 3.3 and 4.7 |
| Sum of the waves of the groups gives strength and coherence [3] | p = 0.00005 and 0.0015 | holds; it is the starting point of 2.2 |
| k from Hartree–Fock energies of the groups, predicted for 164 unopened lists [4] | 32% within 3%, chance 4% | holds; section 5 repeats it on new ions |

The three results that survived share one ingredient, the energies of transition groups. The question of this paper is therefore: *can independently identifiable transition groups realize the scale–winding relation and predict the characteristic frequencies across the periodic table?*

## 2. Theory

### 2.1 What is taken from the manuscript

For a closed curve γ with curvature κ and torsion τ the manuscript studies

```math
H_\gamma=-\partial_s^2+\tfrac23(\kappa^2+\tau^2),\qquad E_{0,j}=\hbar c\sqrt{\lambda_j},\qquad \lambda_j(a\gamma)=a^{-2}\lambda_j(\gamma),\qquad E_{0,j}(a\gamma)=a^{-1}E_{0,j}(\gamma).
```

If an observable is a power of an eigenvalue, x = Cλ<sup>β</sup>, a pattern that repeats from one mode to the next is periodic in ln x with

```math
k_n=\frac{2\pi n}{|\beta\ln(\lambda_2/\lambda_1)|},\qquad q=\sqrt{\lambda_2/\lambda_1},\qquad q=e^{2\pi/k}\ \ (\beta=\tfrac12,\ n=1). \qquad (1)
```

A regular loop has λ<sub>j</sub> ∝ j² for large j. Its ratios λ<sub>j+1</sub>/λ<sub>j</sub> go to 1, so its complete spectrum is no geometric progression. Something has to select modes or geometries. We take these results as given.

### 2.2 The atom as the selection

An atom selects by its shells. All lines between two electron configurations lie together in one group, a *transition array* [7]. Its N lines have mean μ and width s in ℓ = ln E. Let F(k) = Σ exp(ikℓ) be the sum over all lines. For two groups a and b, up to a slow factor from the smooth background,

```math
|F|^2=N_a^2g_a^2+N_b^2g_b^2+2N_aN_b\,g_ag_b\cos\!\big(k\ln\tfrac{E_b}{E_a}\big),\qquad g=e^{-k^2s^2/2}. \qquad (2)
```

The last term is largest at

```math
\boxed{\,k_n=\frac{2\pi n}{\ln(E_b/E_a)}\,},\qquad n=1,2,3,\dots \qquad (3)
```

This is (1) with

```math
\beta\ln\frac{\lambda_2}{\lambda_1}=\ln\frac{E_b}{E_a}. \qquad (4)
```

So transition groups do supply the inputs of the relation, one by one:

| Input of (1) | In the atom | Where it comes from |
|---|---|---|
| ratio λ₂/λ₁ | (E<sub>b</sub>/E<sub>a</sub>)<sup>1/β</sup> | mean energies of two groups |
| exponent β | 1/2 if λ is a wave eigenvalue with E = ħc√λ; 1 if λ is the photon energy | a convention, see 2.3 |
| winding number n | whole turns of the phase kℓ from one group to the other | widths of the groups, 2.4 |
| selection | two electron configurations | shell structure |
| scale a | any common factor of all energies | 2.5 |

### 2.3 Only a product can be measured

Replace λ by λ<sup>c</sup> and β by β/c: nothing in (1) changes. A spectrum therefore fixes β ln(λ₂/λ₁) and never β alone. What can be tested is (4): do calculated energies give the measured logarithmic ratios without a stretching factor?

### 2.4 The integer

In (3) every n is allowed. Which one is the highest follows from the weight of the interference term,

```math
W_n=N_aN_b\,e^{-k_n^2(s_a^2+s_b^2)/2}\big(1-e^{-k_n^2Q^2/2}\big)^2,\qquad k_n\ge 6\pi/R . \qquad (5)
```

Wide groups suppress large n. The background, a smooth curve of width Q = 0.0863, suppresses small k. At least three cycles must fit into the length R of the list. The *pair rule* takes the pair and the integer with the largest W. No measured frequency enters, and no integer is searched for. So n is a winding of phase and not a topological number of an orbit: it depends on how wide the groups are and on how the density is smoothed.

### 2.5 Scaling

E → gE shifts ℓ by ln g. F gets a phase and |F|² stays the same: k, amplitude, harmonics and ψ<sub>m</sub> do not change. This is the dilation law of the manuscript, a → 1/g. In an ion with one electron all energies grow as Z², so ions with the same lines must have the same curve for all Z.

### 2.6 Many groups

With all groups,

```math
D(k)\propto\Big|\sum_a N_a\,e^{ik\mu_a-k^2s_a^2/2}\Big|^2\big(1-e^{-k^2Q^2/2}\big)^2 . \qquad (6)
```

The *group rule* takes its highest point, the *line rule* the highest point of the scan of all calculated lines. An atom with G groups has G(G−1)/2 ratios, and k is a compromise between them. Relation (1) with one ratio is the special case G = 2 with symmetric, narrow groups. A true progression, E<sub>a</sub> = E₀q<sup>j</sup> with three or more j, would put all terms of (6) in phase at k = 2π/ln q.

### 2.7 Ratios between ions

If (3) holds in ions i and j, then

```math
\alpha_{ij}=\frac{k_i}{k_j}=\frac{n_i}{n_j}\,\frac{\ln q_j}{\ln q_i},\qquad q=E_b/E_a . \qquad (7)
```

An error ε of ln q changes k by the relative amount ε/ln q.

## 3. Data and methods

### 3.1 Spectra

NIST has 1,079 line lists of natural elements. Seven belong to predictions that are still open and stay closed. The other 1,072, with 275,207 usable lines of 110 elements, are in this study once each: 255 of the survey, 335 and 420 of two later tests, and 62 that nobody had opened. 807 lists of 98 elements have at least 20 usable lines over a range of at least 0.3 in ln E and can be scanned. They contain the 586 spectra of 94 elements for which 171,405 pairs were compared before. The number of pairs is now 325,221. Lines of Fe II beyond 50,000 cm⁻¹ are reserved for a later test and were not touched.

All these lists have been looked at, here or before. What section 4 says about them is description after the fact. The test on unseen data is section 5.

### 3.2 Frequency

k is the highest peak of the scan of ln E at 160 bins per decade, 0.5 ≤ k ≤ 80, with at least three cycles in the list and a Gaussian background of width 0.0863. It was repeated with 60, 80, 120, 160, 200, 320 and 640 bins per decade, four shifts of the bins each, and without bins: 29 values. A list is *steady* if 26 of the 29 agree with the reference within 3%. Uncertainties come from 100 random reweightings of the lines. Harmonics are measured without bins: relative amplitudes r<sub>m</sub> = A<sub>m</sub>/A₁ and phases ψ<sub>m</sub> = φ<sub>m</sub> − mφ₁ for m = 2, 3, 4.

### 3.3 Energies of the groups

Four sources, none of which uses the frequency:

* **Hartree–Fock** energies of the configurations, with the splitting into levels from Slater–Condon theory [4].
* **Hartree–Fock with neighbour.** The error of Hartree–Fock for the same group in other elements with the same number of electrons, scaled with the charge, is subtracted. The ion's own element is left out. This joins the two mechanisms that had survived.
* **Measured** group energies. They are no prediction. They show how far a rule can go at best.
* **Controls:** size of the orbit, Slater's rules, hydrogen formula.

### 3.4 Chance

Ions of one isoelectronic sequence are partly copies of each other. For every comparison, whole sequences exchange their predictions, matched by charge, and the rule is applied again with the length of the list at hand. The exchange is drawn 20,000 times. p-values within a part are corrected together (Holm [6]). Protocol, rules and changes are in `PROTOCOL.md`.

## 4. Results on the examined spectra

### 4.1 What was measured

k runs from 17.5 (10% of the lists are below) to 66.7 (10% above), median 35.5, which is a recurrence ratio exp(2π/k) between 1.10 and 1.43. Only 268 of 807 frequencies are steady, 109 agree in all 29 settings, and 33 stay within 3% in nine out of ten reweightings. In the others, several peaks have nearly the same height, and small changes decide which one is highest. Numbers for each spectrum are in `ions.csv`, for each element in `elements.csv`.

![Periodic table](figures/fig3_periodic.png)

### 4.2 The inputs

**Ratios.** Hartree–Fock misses ln E of a group by 0.071 (median) in neutral atoms, 0.036 in singly charged ions, 0.0075 at charges 3 and 4 and 0.0003 from charge 9 on, after correction with the neighbour. Where a neighbour exists, the correction removes a third to a half of the error at charges 0 to 4. For the highest charges many NIST levels are themselves calculated or interpolated, so the last number says little about nature.

**Exponent.** If calculated ratios had to be stretched, β would differ from its value by definition. The slope of measured on calculated ln(E<sub>b</sub>/E<sub>a</sub>) is 1.0000 (0.9995 to 1.0001) from charge 9 on, 1.000 (0.999 to 1.004) at charges 5 to 8, 0.999 (0.991 to 1.003) at 3 and 4, 0.95 (0.92 to 0.99) at 1 and 0.93 (0.87 to 0.96) in neutral atoms, where the theory is least accurate. There is no sign of a separate exponent. With λ as eigenvalue of a wave operator, E ∝ λ<sup>1/2</sup>, β = 1/2. With λ as photon energy, β = 1. Spectra cannot tell these apart, because only the product is measured (2.3).

**Integer.** The rule (5) chooses n = 1 in 169 lists, 2 in 94, 3 in 59 and higher values in 225. No measured frequency enters.

**Selection.** The median ratio of the chosen pair is 2.0. In 63% of the lists its two groups share a shell, such as 2p–3d with 2p–4d or 3s–3p with 3p–3d. No kind of pair dominates: the most common one makes up 5%.

**Charge.** Along isoelectronic sequences group energies follow (charge + 1)<sup>p</sup>, with p = 1.05 for jumps within a shell (214 groups) and 1.96 for jumps between shells (621 groups). Ratios of groups of the same kind therefore hardly change along a sequence, ratios of different kinds do. This is why neighbours look alike and distant members do not.

### 4.3 One ratio and one integer

![Three examples](figures/fig1_relation.png)

Mo XVI is what the relation describes. Two narrow groups hold 96% of the lines. The rule chooses n = 2 and gives k = 38.27, measured 38.48. All other orders appear as lower peaks where they should.

Such spectra are rare. The rule is right within 3% in 5.9% of the 556 lists with Hartree–Fock energies (chance 2.7%), in 5.0% with the neighbour correction (2.7%), and in 5.6% with *measured* energies (2.8%). After correction for all 155 tests of this part none of these is significant (smallest corrected p = 0.28). Better energies do not help. The energies are not the problem, the restriction to two groups is.

![Hit rates](figures/fig2_rates.png)

A search would have hidden this. If the pair of groups and the integer may be chosen freely after the fact, 88% of the lists contain a combination that gives k within 3%. With the groups of a foreign ion it is 82%. The median list offers 918 combinations. A match found that way means nothing.

### 4.4 All ratios together

With all groups, equation (6), the rate rises to 23.0% with Hartree–Fock energies and 25.9% with measured ones, chance 3%. The whole curve D(k) correlates with the measured one by 0.43 and 0.51, chance 0.05 and 0.03. Among steady lists 24.5% and 31.5% are right. The controls stay below: size of the orbit 11.0%, hydrogen formula 7.0%, Slater's rules 4.5%.

| Within 3%, all groups | neutral | 1+ | 2+ | 3–4+ | 5–8+ | 9+ and more |
|---|---|---|---|---|---|---|
| lists | 58 | 52 | 32 | 62 | 104 | 248 |
| Hartree–Fock | 3% | 6% | 16% | 16% | 20% | 35% |
| measured energies | 12% | 17% | 25% | 26% | 18% | 34% |
| chance | 3% | 3% | 3% | 3% | 3% | 4% |

For neutral atoms this closed form gives no more than chance with calculated energies. Fe II, where this line of work began, is a miss with calculated and with measured energies.

### 4.5 Frequency ratios between ions

| Prediction of α = k<sub>i</sub>/k<sub>j</sub> (measured energies) | Correlation of ln k | p | Pairs of ions within 3% | Chance |
|---|---|---|---|---|
| ln q<sub>j</sub>/ln q<sub>i</sub>, fundamentals | 0.04 | 0.30 | 1.8% | 1.7% |
| (n<sub>i</sub>/n<sub>j</sub>) ln q<sub>j</sub>/ln q<sub>i</sub> | 0.22 | 0.002 | 2.8% | 2.3% |
| all groups | 0.29 | 0.00005 | 7.8% | 2.3% |

Only the last line survives the correction for all tests. The simple fundamental predictor using selected group ratios has no demonstrated connection with the measured ratios. The algebraic identity holds when the recurrence ratios are defined from the observed frequencies themselves. The integer brings a weak one, all groups a clearer one. The full table is in `results/ratios.json`.

### 4.6 No progression

A recurrence in the strict sense needs three or more groups at equal steps in ln E. We compared the groups of 514 lists with groups of the same widths and sizes at random places. If the ions had a progression, small p-values would pile up. 5.1% are below 0.05, just as chance gives, and over 74 isoelectronic sequences p = 0.78. (A first run found all 38 ions with one electron regular. The reason was that several of their groups coincide exactly. With coinciding groups merged this disappears.) The wave seen in a spectrum is two or a few groups falling on its crests, not a ladder.

### 4.7 Dilation, harmonics and families

**Dilation.** In ions with one electron all energies grow as Z². Ten ions from Z = 18 to 36 with the same 45 groups have curves that correlate by 0.95, ten others from 16 to 39 with 43 groups by 0.94, seven from 6 to 15 with 53 groups by 0.99, although their energies differ by factors of 4 to 6. This is a conventional approximate Coulomb energy scaling example of the mathematical invariance under common multiplicative scaling; it is not an empirical identification of the curvature–torsion operator with the atomic Hamiltonian. Even here the highest peak jumps between k = 32, 48 and 65, since the peaks are nearly equal.

![Isoelectronic sequences](figures/fig4_sequences.png)

**Pairs and families.** Every one of the 325,221 pairs was compared in three ways: harmonics 2 to 4 with their phases, the curve D(k/k*) without its fundamental, and the density on the scale of the own wave without its fundamental. Then the whole chain, from the scan to the families, was run on 40 catalogues of 807 lists without any wave. In 20 the lines clump at random (Cox process), in 20 every list keeps the numbers and widths of its own groups but gets random centres.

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

There is no common form. The largest families are as large as in catalogues without a wave, and two spectra share a k less often than two null lists do. The harmonics look like those of the null lists too. ψ₂ gathers around zero, which could be taken for a common form, but it does so just as much without a wave (concentration 0.45 against 0.46 ± 0.02 and 0.44 ± 0.02). Harmonics 3 and 4 are slightly weaker than in the null lists.

One thing goes clearly beyond the null: ions with equal electron numbers are alike. More lists than expected fall into small families, and these are partly the same effect. In the families of the density 58% of the pairs have equal electron numbers, against 3% of all pairs. Of the 58 lists in the four largest, 47 belong to ions with three electrons, and 40 of these lists contain exactly the same 26 transitions. The families show how the lists were made, not a new order. Lists of the same element or the same charge show no clear excess. With 20 catalogues of each kind the smallest possible p-value is 0.048, so none of these comparisons can pass the correction for all tests. The distances in the table have to speak for themselves.

![Harmonics](figures/fig7_harmonics.png)

![The largest families](figures/fig6_overlays.png)

**Templates.** The mean of the other lists of a class predicts a withheld list better than the mean of a foreign class. Lists of the same element never enter their own template. For equal electron numbers the likeness is 0.26 against 0.12 for the curve D(k), 0.17 against 0.09 for the scaled curve and 0.31 against 0.15 for the harmonics. For the same type of leading pair in another sequence it is 0.22 against 0.12 for the curve, but the harmonics are not significant. The likeness is real and small: no class has a template that fixes the spectrum of a withheld ion.

![All pairs](figures/fig5_pairs.png)

### 4.8 The catalogue

The list decides a large part of the result. We changed the lists and measured k again.

| Steady lists, k stays within 3% | Lists | Share |
|---|---|---|
| only lines with an observed wavelength | 121 | 69% |
| a random half of the lines | 240 | 54% |
| the stronger half | 132 | 30% |
| all lines that the levels in the list allow | 199 | 25% |

![Changed lists](figures/fig8_catalogue.png)

Random losses do less harm than a rule about which lines are strong enough to be listed, and all allowed lines give another k in three lists out of four. Fe II is an example. Its k = 31.17 is the same in both random halves and with observed wavelengths only. The stronger half gives 8.7, and all 57,112 allowed lines give 24.1. So the k of a list belongs to the atom and to the list.

## 5. Blind test

### 5.1 Design

NIST gives energy levels for many ions whose lines it does not list. We took all 196 ions with a known ground state and at least 15 levels whose frequency had never been calculated, 118 of them without any line list. The 108 ions of the open predictions stayed closed.

The levels of an ion fix all its lines: every pair of levels of two configurations that differ in one electron, with l changing by one and J by at most one (not 0 to 0). This *complete list* is the target. It has no gaps left by observers, so what observers chose to list cannot make its frequency. The prediction reads configurations and J from the table, and no energy. Hartree–Fock and Slater–Condon theory gives the energies, now with mixing of configurations in one shell, and the same number of levels is kept.

The order was: protocol, code and list of ions committed; tables downloaded and committed; predictions calculated and committed; energies read once. All steps are separate commits. The method was developed on ions examined before (499 ions: all calculated lines within 3% in 24.8%, chance 3.5%; one ratio with one integer 5.8%, chance 2.5%).

With measured levels only, 76 ions could be predicted and 74 scanned. In most of the others NIST has fewer than 15 levels without brackets or question marks. The ions have charges from 2 to 43; no neutral atom and no singly charged ion is among them.

### 5.2 Result

![Blind test](figures/fig9_blind.png)

| | Endpoint | Value | Chance | p, corrected | |
|---|---|---|---|---|---|
| T1 | Curve of the calculated lines, correlation | 0.49 | 0.02 | 0.0003 | passed |
| T2 | Its highest peak within 3% | 23.0% | 4.6% | 0.0003 | passed |
| T3 | **One ratio, one integer** within 3% | 4.1% | 3.1% | 0.40 | **failed** |
| T4 | All groups, closed form, within 3% | 20.3% | 4.1% | 0.0003 | passed |
| T5 | Own energies against the same groups with energies exchanged, correlation | 0.49 | 0.22 | 0.0004 | passed |
| T6 | Correlation of ln k between ions | 0.31 | 0 | 0.010 | passed |
| T7 | Mixing of configurations improves the curve | +0.015 | 0 | 0.38 | failed |

The verdict was fixed in advance.

* **Closure in the form of the manuscript** (one ratio, one integer) needed T2, T3 and T6. T3 failed. **Not reached.**
* **Closure in the wider form** (the ratios of all groups together) needed T1, T2, T5 and T6. **Reached.**
* **Across the entire periodic table** needed in addition k within 3% for half of the ions. It is 23%. **Not reached.**

Without any line list the 43 ions give 30.2% (chance 4.5%). Copying the curve of the nearest known ion of the same sequence gives 9.5%. With NIST's calculated levels included, 155 ions give 38.1% (chance 3.8%) and a correlation of 0.68, but there theory is compared with theory in part. At charges 5 to 8, 7 of 17 ions are right; at 2 to 4, none of 11.

### 5.3 Independent check

A second program with its own reading of the tables, its own treatment of the background and no shared code found the same lines in all 71 ions that it could read. Rates: 23.9% for all calculated lines (exchanged 4.1%, p = 0.0002), 4.2% for one ratio with one integer (exchanged 2.2%, p = 0.21). It also shows a limit: the other treatment of the background moves the highest peak in 37% of the ions. As in section 4.1, a third or more of the frequencies are choices between nearly equal peaks.

### 5.4 After the fact

Two questions were asked after the result was known.

**Does one ratio at least give one of the peaks?** On the examined lists it seemed so: k of the one-ratio rule is among the four highest peaks in 18.7% (measured energies), exchanged 9.0%, p = 0.00005. On the blind ions it is 10.8%, exchanged 8.9%, p = 0.34. This is not confirmed. For all calculated lines it is 45.9%, exchanged 13.1%.

**Which part of the theory matters?**

| Calculated lines of the blind ions | k within 3% | Curve |
|---|---|---|
| complete | 23.0% | 0.49 |
| without spin–orbit coupling | 10.8% | 0.29 |
| every group collapsed to its mean energies | 6.8% | 0.18 |

Ratios of mean energies carry only a part of the information. The splitting inside the groups, much of it from spin–orbit coupling, is needed for the frequency. The tested single-pair predictor omits it.

**How strong is the failure of one ratio?** With 74 ions the test would have found a rate of 10% in about three of four cases, but a rate of 5.8%, as on the examined ions, only in about one of four. A weak effect of that size is not excluded. It would be right for one ion in seventeen.

## 6. Discussion

**Do transition groups realize the scale–winding relation?** Every term of the relation has an independent counterpart. The ratio is the ratio of the mean energies of two groups, the integer counts turns of phase and follows from the widths, the scale is any common factor of the energies, and the exponent is a convention. In an ion with two narrow groups all of this can be seen directly. That is a physical realization, and it is ordinary interference of two groups of lines.

**Does the tested physical assignment predict the characteristic frequency?** The specified one-ratio, one-integer rule does not predict it reliably, even with measured energies. An atom has many ratios. Their common effect, equation (6), predicts the frequency of new ions five times as often as chance and fails for three ions out of four. The reasons can be named: structure inside the groups, on which more than half of the hits depend; errors of the energies, δk/k = ε/ln q, which matter most in neutral atoms and at large k; competition of nearly equal peaks; and the choice of lines in the catalogue.

**What selects?** The manuscript shows that one regular loop cannot give an infinite progression and asks for a selection rule. In atoms electron configurations and the rule Δl = ±1 select. They do not select a progression, though. The groups lie as irregularly in ln E as random ones.

**Is there more than atomic physics?** No result here needs it. Hartree–Fock energies do nearly as well as measured ones (23.0% against 25.9% of the lists), and curvature and torsion had been tested before without success [5]. The relation is correct as mathematics and describes interference in atoms, but it adds no information that the energies do not contain.

## 7. Limits

* k is the highest of several peaks. Only a third of the lists have a frequency that survives a change of the binning.
* The blind ions have charges from 2 to 43. For neutral and singly charged atoms the evidence is from examined ions, where the rate is lowest: 10% and 12% for all calculated lines.
* Many levels of highly charged ions in the NIST tables are calculated. Those marked with brackets or question marks were left out of the main result; unmarked ones may remain.
* The number of levels per configuration and J is read from the table. It belongs to the input.
* The theory contains scalar relativistic effects and spin–orbit coupling, but no Breit interaction and no mixing between configurations of different shells.
* The steps of the method were chosen on examined ions. The blind test removes this bias for section 5, not for section 4.

## 8. Data and code

Everything is in `validation/physical_closure` of this repository: `PROTOCOL.md`, one table per spectrum (`ions.csv`) and element (`elements.csv`), all pairs (`pairs.npz`), groups with measured and calculated energies (`groups.csv.gz`), the blind test (`levels/`) and the results of all tests (`results/`). `REPORT.md` gives the short version and the list of files.

## Appendix A. The mechanisms taken over

The three results that had held up were taken over with their own code and data. Nothing was fitted again.

| Mechanism | Equation | Code and frozen data | Result there |
|---|---|---|---|
| Group energies give k [4] | energies from Hartree–Fock and Slater–Condon theory, lines weighted equally, same scan as for the list | `scaling_law/atom.py`, `terms.py`, `model.py`; `scaling_law/predictions/` | 164 lists: k within 3% in 31.7%, exchanged 4.2%, p = 0.00005; curve 0.58 against 0.08 |
| Isoelectronic likeness [3] | E → cE leaves the size of Σ exp(ikℓ) unchanged | `full_survey/fs_twins.py`, rule in `full_survey/PROTOCOL.md` (P4) | 150 pairs: 0.12 against 0.05, p = 0.0001 |
| Wave addition gives strength [3] | A² = (4/N²) Σ<sub>a</sub> \|S<sub>a</sub>(k)\|² · ln(K/ln 2), S<sub>a</sub> = Σ exp(ikℓ) over group a, K = 75R/2π | `full_survey/fs_prospective.py` (P5) | 128 spectra: rank correlation 0.57, p = 0.00005 |
| Wave addition gives coherence [3] | the same number ranks how often halves of 200 lines agree | the same (P5b) | 63 spectra: rank correlation 0.37, p = 0.0015 |

Equation (6) is the first and the third in one: the sum over groups with their phases kept. Dropping the phases gives the strength of the third line, keeping them gives the frequency.

## Appendix B. Derivation of (2) to (5)

A group with N lines, Gaussian in ℓ with centre μ and width s, contributes

```math
\sum_{j\in a}e^{ik\ell_j}\;\to\;N_a\,e^{ik\mu_a}\,e^{-k^2s_a^2/2}.
```

The background is the list smoothed with a Gaussian of width Q. Smoothing multiplies the sum by exp(−k²Q²/2), so the difference between list and background carries the factor 1 − exp(−k²Q²/2). Two groups give

```math
|F_a+F_b|^2=|F_a|^2+|F_b|^2+2|F_a||F_b|\cos\big(k(\mu_b-\mu_a)\big),
```

which is (2). The cosine is 1 at k(μ<sub>b</sub> − μ<sub>a</sub>) = 2πn, which is (3), and its amplitude there, times the square of the background factor, is (5). The falling width factors move a peak slightly down, the rising background factor slightly up. The shape of the groups matters more. In Pt VI (figure of section 4.3) two groups hold all lines, and still the peak lies at 18.7 instead of 16.3. Only the assumption of symmetric groups can be the reason, since the scan of the lines themselves makes no other one.

With x = E and μ = ln⟨E⟩ the relation of the manuscript is recovered for any pair (λ, β) with λ<sup>β</sup> ∝ E. For E ∝ λ<sup>1/2</sup>,

```math
q=\sqrt{\lambda_2/\lambda_1}=E_b/E_a,\qquad q=e^{2\pi n/k},
```

and n = 1 is the fundamental recurrence q = exp(2π/k). From (3), δk/k = −δ(ln q)/ln q: energies with a relative error ε give k with the relative error √2 ε/ln q, and orders above k ≈ 1/ε cannot be predicted.

## References

1. R. J. Reyes, Scale-Invariant Spectral Geometry of Curvature–Torsion Confinement, manuscript of 24 December 2026, supplied by the author.
2. A. Kramida, Yu. Ralchenko, J. Reader and NIST ASD Team, *NIST Atomic Spectra Database*, https://physics.nist.gov/asd, doi:10.18434/T4W30F.
3. Survey of 255 spectra, `validation/full_survey/MANUSCRIPT.md` in this repository.
4. Interference of transition arrays, Hartree–Fock theory and prospective test, `validation/scaling_law/MANUSCRIPT.md` in this repository.
5. Curvature and torsion of electron orbits, `validation/curvature_torsion/MANUSCRIPT.md` in this repository.
6. S. Holm, A simple sequentially rejective multiple test procedure, *Scand. J. Statist.* **6**, 65 (1979).
7. C. Bauche-Arnoult, J. Bauche and M. Klapisch, Variance of the distributions of energy levels and of the transition arrays in atomic spectra, *Phys. Rev. A* **20**, 2424 (1979).
