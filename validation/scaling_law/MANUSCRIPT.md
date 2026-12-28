# Recurrence frequencies of atomic line lists are interference frequencies of transition arrays: derivation and a prospective test

> **Reading note, 25 December 2026.** The WCT statements compared here are auxiliary choices of this study. See [`RESEARCH_SCOPE.md`](../../RESEARCH_SCOPE.md).

*Draft. Authors, affiliations and acknowledgements to be added. Not submitted or deposited anywhere.*

## Abstract

Plotted against the logarithm of energy, the lines of many atomic spectra show a periodic modulation. Its frequency k differs from atom to atom, and from Pt IV to Pt VIII it falls steadily, from 23.5 to 15.9. We show where k comes from. The lines of an ion form transition arrays, one for each pair of electron configurations, and a scan for a
periodic modulation measures the interference of these arrays. For two arrays the recurrence ratio λ = exp(2π/k) is a root of the ratio of their mean energies, λ<sup>m+δ</sup> = E₂/E₁, and it does not depend on the energy scale. In platinum the arrays are 6s-6p and 5d-6p, whose ratio grows from 1.79 to 2.45, and all five frequencies are the maximum of second order.
We calculated the arrays of other ions with the Hartree-Fock method, without fitting any constant to k, and tested the result in advance: the predictions were committed to a public repository before the wavelengths of 335 further NIST lists were read. They use the configuration names of a list and the number of lines in each array, but no position. For 164 lists never used before, predicted and listed curves agree with a mean correlation of 0.58, against 0.08 for exchanged predictions (p = 0.00005).
Many lists of highly charged ions contain calculated wavelengths. With measured wavelengths only, the numbers are 0.44 and 0.04 (97 lists). The strongest frequency itself was right within 3% in 32% of the lists, or 20% with measured wavelengths; chance gives 4%. From nuclear charge, ion charge and line count alone the prediction is weak (0.20 against 0.06).
One of nine frozen endpoints failed, because of one numerically faulty curve. Power laws in atomic quantities, a universal frequency 4π/ln(3/2), whole numbers of turns, harmonic series and confinement conditions gain nothing significant on the new lists. The recurrence is conventional atomic structure. Predictions for 108 more ions, 101 of them without lines in the database, are deposited for later tests.

## 1. Introduction

Structure that repeats in the logarithm of a variable is the mark of discrete scale invariance [1]. In the NIST Atomic Spectra Database [2] such structure was reported for Fe II, at k = 31.3 in ln(wavenumber). A survey of all 255 NIST spectra with at least 200 lines [3] found no frequency common to all atoms, and no spectrum
in which a wave was significant, stable and predictive at once. It left two observations open. In platinum k falls regularly along five stages of ionization. And the strength of the modulation follows from the number and size of the transition arrays, the groups of lines between two configurations.

If the arrays set the strength, do they also set the frequency? Then k would be a function of atomic structure that can be calculated, and the calculation could fail. This paper derives that function (section 2), compares it with simpler laws on the survey (section 4), and tests it on lists that had not been read (section 5).

## 2. Theory

### 2.1 What the scan measures

Let ℓ = ln E. The counts y<sub>j</sub> of lines in bins of ℓ are described by a Poisson model with mean μ₀(ℓ) exp[c + A cos(kℓ + φ)], where μ₀ is the histogram smoothed by a Gaussian of width q. The statistic is the gain in deviance D(k). For small A, and a background without power at k, second-order expansion of the likelihood gives

```math
D(k) \simeq \frac{2}{N}\Big|\sum_j (y_j-\mu_0(\ell_j))\,e^{ik\ell_j}\Big|^2 .
```

Smoothing multiplies the Fourier transform by exp(−k²q²/2). With F(k) = Σ exp(ikℓ), summed over the N lines,

```math
D(k) \simeq \frac{2}{N}\,|F(k)|^2\left(1-e^{-k^2q^2/2}\right)^2 . \qquad (1)
```

Here q = 6 bins of 1/160 decade = 0.0863. The last factor suppresses k below about 12.

### 2.2 Arrays

Sort the lines into arrays. Array a has N<sub>a</sub> lines, whose ℓ have mean μ<sub>a</sub>, variance s<sub>a</sub>² and third cumulant κ<sub>a</sub>. Averaged over the exact positions of its lines, its contribution to F is N<sub>a</sub> times the characteristic function of its shape,

```math
F_a(k) = N_a \exp\!\left(ik\mu_a-\tfrac12k^2s_a^2-\tfrac{i}{6}k^3\kappa_a+\dots\right),
```

and to second order

```math
D(k)\;\propto\;\Big|\sum_a N_a\,e^{ik\mu_a-k^2s_a^2/2}\Big|^2\left(1-e^{-k^2q^2/2}\right)^2,\qquad k^*=\arg\max_k D(k),\qquad \lambda=e^{2\pi/k^*}. \qquad (2)
```

This is the closed form of the law. The means and variances of arrays are standard quantities of atomic spectroscopy [4, 5].

### 2.3 Two arrays

Let g<sub>a</sub>(k) and θ<sub>a</sub>(k) be modulus and phase of the characteristic function about the mean, and Δ = μ₂ − μ₁ = ln(E₂/E₁), with E the geometric mean energies. Then

```math
|F|^2=N_1^2g_1^2+N_2^2g_2^2+2N_1N_2\,g_1g_2\cos\big(k\Delta+\theta_2-\theta_1\big).
```

Apart from the slow factors, the maxima lie where the argument is a multiple of 2π:

```math
k_m=\frac{2\pi\,(m+\delta_m)}{\ln(E_2/E_1)},\qquad \delta_m=\frac{\theta_1(k_m)-\theta_2(k_m)}{2\pi}\simeq\frac{k_m^3(\kappa_2-\kappa_1)}{12\pi},\qquad m=1,2,\dots \qquad (3)
```

or, in terms of the recurrence ratio,

```math
\boxed{\;\lambda^{\,m+\delta_m}=\frac{E_2}{E_1}\;}\qquad (4)
```

**The recurrence ratio is a root of an energy ratio.** For symmetric arrays δ = 0. Which order m is the highest depends on three things: the widths, which suppress high orders by exp[−k²(s₁² + s₂²)/2]; the background factor in (1), which suppresses low ones; and the rule of the survey that at least three cycles must fit into the range R of the list, k ≥ 6π/R.

### 2.4 Only ratios of energies matter

Multiply all energies of an ion by g. Then ℓ → ℓ + ln g, F(k) → exp(ik ln g) F(k), and D(k) does not change:

```math
E\to gE\;:\qquad k,\ \lambda,\ A\ \text{unchanged},\qquad \varphi\to\varphi-k\ln g . \qquad (5)
```

So k can depend on energies only through dimensionless ratios. A law k = f(Z), k = f(ionization energy) or k = f(radius) can hold only as far as the quantity happens to follow those ratios. For ions with one electron all energies scale with Z², and k must be the same for all Z.

### 2.5 Trend along an ionization sequence

At fixed order (3) gives d ln k = −d ln Δ. Arrays without change of the principal quantum number (Δn = 0) owe their energy to the different penetration of two orbitals of the same shell, which grows about linearly with the net charge. Arrays with Δn ≥ 1 grow faster, towards the square. So E₂/E₁ rises with charge and k falls, provided that the same two arrays dominate.

### 2.6 Limit of the prediction

If the calculated energies have independent relative errors ε, every term in (2) gets a random phase kε. The pattern survives only if

```math
k \lesssim k_{\max} = 1/\varepsilon . \qquad (6)
```

### 2.7 Energies

For every configuration we solve the Hartree-Fock equations for the average of the configuration, with scalar relativity in the exact two-component form [6], on a B-spline basis. Levels follow from the Slater integrals and spin-orbit constants of these orbitals, with electrostatic integrals multiplied by 0.85, the customary correction for neglected correlation [4]. Electric dipole lines are
calculated between all levels of the two configurations. The number of lines that enter from each array is that of the list; within an array the strongest are taken. We call the scan of these calculated lines the full version of the law, and (2) with the calculated means and widths the closed form. **No constant is fitted to k in either.**

## 3. Data and statistics

**Survey lists.** 255 spectra, 242 with at least 200 usable lines [3]. Usable lines have distinct wavenumbers; 0.5% are removed at each end. Every spectrum has two "twins", artificial lists with the same envelope and clumping but no wave. The configurations are named for at least half of the lines in 198 spectra.

**New lists.** All 335 NIST spectra of natural elements with 60 to 199 lines. Parts of 96 of them had been in our repository; these are predicted but never counted.

**Match.** The correlation over k of the scans of the listed and of the calculated lines. Its significance comes from 20,000 random pairings of predictions and lists, so the smallest possible p is 0.00005.

**Laws.** A law assigns each spectrum a score s(k) between 0 and 1, and a probability p(k) ∝ p₀(k) exp[b s(k)], where p₀ is the distribution of k over other spectra and b ≥ 0 a weight. The gain is Σ ln p/p₀ at the observed k, in nats. On the survey b and all constants are fitted without the element that is scored, or without its isoelectronic sequence. For p-values k is drawn from p₀ and everything is fitted again.

**Prospective test.** Protocol, code hashes, predictions and pass rules were committed first. *Tier A* uses Z, charge and number of lines; its arrays come from a rule for d-shell ions, nd<sup>N</sup> → nd<sup>N−1</sup>(n+1)p and nd<sup>N−1</sup>(n+1)s → nd<sup>N−1</sup>(n+1)p, or from the nearest isoelectronic spectrum of the survey. *Tier B* also uses the configuration names in the list, but no wavelength; it was committed after
the download and before any wavelength was read. The evaluation was run once. The weights b were calibrated on survey lists thinned to 60 to 199 lines.

## 4. Results on the survey

### 4.1 Platinum

![Figure 1](figures/fig6_platinum.png)

**Figure 1.** The two arrays of Pt IV to Pt VIII and the frequency that follows from them.

**Table 1.** Platinum. Energies in cm⁻¹, geometric means of the measured lines. The last two columns use the full shapes of the measured arrays.

| | Charge | E₁, 6s-6p | E₂, 5d-6p | E₂/E₁ | k, scan | k Δ/2π | Total phase/2π | k from (2) |
|---|---|---|---|---|---|---|---|---|
| Pt IV | 3 | 75,394 | 134,598 | 1.79 | 23.50 | 2.17 | 2.02 | 23.2 |
| Pt V | 4 | 84,369 | 169,351 | 2.01 | 21.66 | 2.40 | 2.04 | 21.3 |
| Pt VI | 5 | 95,627 | 206,349 | 2.16 | 18.70 | 2.29 | 2.02 | 18.6 |
| Pt VII | 6 | 108,729 | 244,572 | 2.25 | 17.04 | 2.20 | 2.00 | 17.0 |
| Pt VIII | 7 | 114,811 | 281,159 | 2.45 | 15.93 | 2.27 | 1.97 | 16.2 |

These lists contain two arrays only: 6s-6p, with Δn = 0, and 5d-6p, with Δn = 1. The product kΔ/2π is not a whole number. The total phase, which includes the shapes of the arrays, is: all five frequencies are the maximum of order m = 2, within 0.04 of a cycle. The shift δ of 0.17 to 0.40 comes mostly from the asymmetry of the arrays, to which the
spin-orbit splitting of 6p contributes; without it the calculated k of Pt V to VIII would be 8 to 11% lower, that of Pt IV 15% higher. The third cumulant alone gives 0.06, 0.16, 0.21 and 0.17 for Pt V to VIII, and fails for Pt IV, whose upper array is strongly skewed.

The calculated energies are E₁ ≈ 10,000 (q + 4.3) cm⁻¹ and E₂ ≈ 37,400 (q + 0.57) cm⁻¹ for charge q. With the mean shift,

```math
\lambda^{2.27}\simeq 3.74\,\frac{q+0.57}{q+4.3},
```

which lowers k by a factor of 1.52 from Pt IV to Pt VIII. Observed: 1.48. The formula would level off at k ≈ 10.8 for large q.

*Interventions.* Shifting the upper array of the real list along ℓ moves k with a slope d ln k/d ln Δ of −0.79, −0.98, −1.03, −1.01 and −1.02. Combining the distances of some ions with the array shapes of others attributes 93% of the variance of ln k to the distance and 7% to the shapes. Removing 2 or 5% of the lines at each end changes k by at most 3%, other smoothing widths by at most 0.8%.
With 10% removed the third order becomes the highest in Pt VII and Pt VIII.

*What belongs to the scan.* The first order lies at 2π/Δ ≈ 7 to 11, where the background factor and the rule of three cycles suppress it. If one cycle is allowed, the scan reports it for Pt IV and Pt V (10.5 and 8.9). The ratio E₂/E₁ is a property of the ion. That its square root, approximately, is reported is a property of the scan.

*Chance.* In 1,500 sets of five wave-free lists, k is as nearly proportional to 1/Δ as observed in 0.5%. It falls in order in 8.5%.

### 4.2 All spectra

![Figure 2](figures/fig8_theory_match.png)

**Figure 2.** Left: mean match of listed and calculated curves by charge. Right: frequencies of the survey lists and the limit (6).

Over 198 spectra the mean match is 0.38, against 0.07 for exchanged spectra (25 standard deviations). In 28% of the cases the theory of the ion itself fits best of all 198. The twins reach 0.10 and 0.09. The highest maximum agrees within 3% in 21% of the spectra (chance 3.5%), within 10% in 31% (11%). With measured lines only, 178 spectra give 0.31 against 0.06.

The match rises from 0.20 for neutral atoms to above 0.5 from charge 4 on. The reason is (6). The 68% error of the calculated array energies, against measured lines, is 14% for neutral atoms, 8.1% for charge 1, 4.1% for charge 3 and 0.9% from charge 9 on, so that k can be predicted up to about 7, 12, 25 and 111. The frequency of Fe II, 31, lies outside. A calculated Fe II list does peak at 32.4,
but if its energies are varied within their error the peak falls between 19 and 33 (68%).

### 4.3 Candidate laws

![Figure 3](figures/fig7_laws.png)

**Figure 3.** Gain of the candidate laws on the survey, each element predicted from the others. The gray band is the range that chance reaches.

**Table 2.** Gain in nats. Survey: 242 spectra, scored without their own element; p from 300 simulated sets, floor 0.003. New lists: constants fixed, p corrected for 21 laws.

| Law | Constants | Survey | Twins | p | New lists | p, corrected |
|---|---|---|---|---|---|---|
| Hartree-Fock lines | 0 | +73.9 | +1.0 | 0.003 | +100.9 | 0.004 |
| Closed form (2) | 0 | +36.2 | +2.2 | 0.003 | +74.3 | 0.004 |
| (2) without widths | 0 | −1.3 | 0.0 | 0.97 | +23.7 | 0.004 |
| (2) with hydrogen-like energies | 0 | +0.5 | −0.4 | 0.06 | +4.7 | 0.004 |
| (2) with Slater screening | 0 | 0.0 | −1.1 | 0.59 | 0.0 | 1 |
| k = c/range (coverage) | 1 | +6.5 | +3.6 | 0.003 | +4.5 | 0.020 |
| Power law in electron number | 2 | +14.0 | +2.4 | 0.003 | +0.6 | 1 |
| Power law in Z | 2 | +11.5 | −4.8 | 0.003 | +0.3 | 1 |
| Power law in charge | 2 | −3.9 | +1.9 | 0.42 | −0.2 | 1 |
| Power law in radius | 2 | −5.4 | −8.7 | 0.58 | +0.1 | 1 |
| Power law in ionization energy | 2 | −6.0 | −3.4 | 0.55 | −1.7 | 1 |
| Power law in effective charge | 2 | −12.4 | +6.3 | 0.97 | −0.7 | 1 |
| k of the neighbouring ion | 0 | +4.6 | +3.0 | 0.007 | +0.4 | 1 |
| k of the isoelectronic neighbour | 0 | +2.6 | 0.0 | 0.05 | 0.0 | 1 |
| One frequency for all, fitted | 1 | −2.4 | −0.8 | 0.49 | +1.0 | 0.67 |
| One frequency for all, 4π/ln(3/2) | 0 | 0.0 | 0.0 | 0.79 | −0.6 | 1 |
| Whole turns in the range, kR = 2πn | 0 | 0.0 | −2.1 | 0.80 | 0.0 | 1 |
| Harmonics of one frequency | 1 | +3.0 | −8.5 | 0.21 | 0.0 | 1 |
| k = nπ/ln(r₂/r₁), shell radii, or nucleus and atom | 0 | 0.0 | 0 to −0.1 | 0.78 | 0.0 | 1 |

Folds by isoelectronic sequence give the same ranking of the laws that gain. On the survey the electron number and Z carry some information. On the new lists they do not.

### 4.4 Sequences and atomic properties

Along 32 elements and 36 isoelectronic sequences k drifts down with charge (mean trend −0.25, p = 0.013, and −0.30, p = 0.003, by shuffling within sequences). Platinum is the only one of 22 elements with four or more spectra whose k are in perfect order; chance gives 0.97 such elements. The longest unbroken run, seven stages, occurs in platinum and in sulfur (S I to S VII, 79.2 to 19.4; p = 0.008).
In sulfur no peak is significant, four of the seven change with the scan settings, and theory agrees only from S V to S VII.

Of 37 atomic properties, those that survive correction for 146 tests and for line count and range describe the *structure* of the list: k rises with the effective number of arrays (rank correlation 0.38) and with the range of the list (0.24), and falls with the share of the two largest arrays (−0.40) and, among the 110 spectra with a stable frequency, with the share of lines that change the spin (−0.53). Charge, ionization energy, atomic and ionic radius, correlation energy, spin-orbit constant and the ground-state quantum numbers S, L and J show no relation. This is
what (5) demands. The effective charge is a marginal exception, seen only in the stable spectra (−0.46 when derived from the radius, corrected p = 0.03). The phase is unrelated to all properties. The amplitude falls with the line count (−0.54) and rises with the range (0.34) and the electrostatic splitting (0.39), as it does in the twins; in the 40 ions with a tabulated ionic radius it also falls with that radius (−0.54, corrected p = 0.03; twins −0.41).

## 5. The prospective test

![Figure 4](figures/fig12_prospective.png)

**Figure 4.** Predictions against 335 new lists. Hollow symbols: lists without measured wavelengths.

**Table 3.** Frozen endpoints on lists never used before.

| Endpoint | Tier A, 102 lists | | Tier B, 164 lists | |
|---|---|---|---|---|
| 1 Match, own against exchanged | 0.201 / 0.058, p = 0.00005 | pass | 0.575 / 0.081, p = 0.00005 | pass |
| 2 Match beyond that of wave-free lists with the same envelope | +0.181, p = 0.00005 | pass | +0.501, p = 0.00005 | pass |
| 3 Gain of p(k) at the best k | −1,596 nats | **fail** | +129 nats, p = 0.0002 | pass |
| 4 90% sets contain the best k | 92 of 102 | pass | 155 of 164 | pass |
| 5 Match rises with charge | not an endpoint | | 0.49, p = 0.0002 | pass |

The primary endpoints passed. In tier B the best frequency is within 3% in 32% of the lists (chance 4.2%) and within 10% in 48% (12%). In tier A it is 13% (3.5%) and 23% (12%).

*The failed endpoint.* One predicted curve, Mo XVII, contained diverged fits at 863 of 2,500 frequencies and lost 1,608 nats by itself. The other 101 lists gained 12.5. With a damped solver the endpoint would have passed (+12.0, p = 0.0002). We keep it as failed. The damped solver confirms the best k of all 331 new lists and of 241 survey spectra.

*Calculated wavelengths.* In 38 of the 164 lists of tier B no wavelength is measured, and theory is compared with better theory. **With measured wavelengths only, tier B gives 0.44 against 0.04 (97 lists, p = 0.00005)**, best k within 3% in 20% (3.6%), and tier A 0.18 against 0.05 (90 lists), best k within 3% in 9% (3.8%, p = 0.02). All 97 ions have three or more electrons.

*Similar ions.* If predictions are exchanged only between ions of similar charge and equal range, tier B gives 0.21, and within one element 0.22, still far below 0.58. *Row order.* The lists are sorted by wavelength; repeating tier B from shuffled rows gives the same match (0.575). *Second implementation.* A separate script without bins or fits, |Σ exp(ik ln E)|² with the smooth background removed, gives 0.56 against 0.09 in tier B and 0.21 against 0.06 in tier A. Its best k agrees with that of the main scan in 65% of the lists, because several maxima are often similarly high; the curve is robust, the single best k less so.

*The scaling theorem.* Among the new lists are 35 ions with one electron. Nine of them, He II to P XV, list the same transitions, while the energies grow by a factor of 56. As (5) requires, their curves agree at 0.97 to 1.00, and at a fixed k the phases follow −2k ln Z within 0.2 rad of a total turn of 313 rad. The highest maximum is at k = 77.6 in five ions and at 71.6 in four,
because two maxima of similar height compete and the fine structure, which grows faster than Z², shifts the balance. These wavelengths are calculated, so this confirms the algebra and the scan.

## 6. Are the modulations stronger than atomic structure makes them?

![Figure 5](figures/fig11_heights.png)

**Figure 5.** Heights of the observed peaks against 200 calculated versions of each list.

Earlier tests compared the peaks with randomly clumped lines, and Pt VIII exceeded them by more than five standard deviations (none of 20 million simulated lists). Against calculated spectra, with energies varied within the error of the theory, 98% of the versions have a higher peak than Pt VIII, and all versions a higher one than Fe II. Over 198 spectra 7% lie below p = 0.05 and 3% below 0.01. With 20,000 versions four remain after
correction: Ga I (p = 0.010), Cs IV, Zn I and He I (0.049 each). For each we found a probable ordinary explanation, after the fact: in Ga I the members of a Rydberg series move together, in Cs IV the measured array shapes differ from the calculated ones, in Zn I the ground state is 1.6 eV too high because the correlation of the 4s pair is neglected, and in He I the theory is 80 times more accurate than for other neutral atoms. With these changes a single test gives p = 0.044, 0.47, 0.16 and 0.036, and 0.22, 0.19, 0.45 and 0.22 without the lines that the theory does not cover (states with high n or l, forbidden lines). For Zr I, the open case of the
survey, no configurations are listed and nothing can be calculated.

## 7. Relation to scale invariance and to Wave Confinement Theory

*Discrete scale invariance.* A Hamiltonian without a scale has log-periodic solutions, as in an attractive 1/r² field [1, 7]. In atoms this happens only in special cases such as an electron in the dipole field of an excited hydrogen atom. The level series of ordinary atoms converge to a limit and do not repeat by a constant factor. The modulation studied here needs no such symmetry: any two groups of lines give one.

*Wave Confinement Theory (WCT)* provides four statements that can be compared with k.

1. *Phase closure* [8], kΔℓ = 2πn, is an exact translation between a frequency and a number of turns on an interval Δℓ. As its author states, it does not predict its inputs, and the interval must be specified independently. With the range of the list as the interval, whole numbers are not preferred (Table 2); platinum has 4.0, 4.0, 3.7, 3.4 and 3.4 turns. With Δℓ = ln(E₂/E₁) the condition becomes (3)
   without the shift δ. That is the condition for constructive interference of two groups of lines, whatever their origin, so its success in platinum cannot distinguish WCT from conventional atomic physics.
2. *A universal frequency* 4π/ln(3/2) = 30.99 failed in the survey (p = 0.29) and gains nothing here.
3. *Harmonics* of a common base frequency: p = 0.21 on the survey, 0.24 on the new lists with the most favourable weight.
4. *Filament modes* [9], E ~ n²/R² + f(m), give energies, but neither the radius R of an ion nor the transitions that occur. No frequency follows.

WCT would become testable on atoms with a rule that gives, for each ion, an interval or a set of energies from its own equations, fixed before the comparison. The ions of section 8 are suited for this.

## 8. Predictions

![Figure 6](figures/fig10_dshell_map.png)

**Figure 6.** Calculated ratio E₂/E₁ of the two main arrays for ions with 1 to 9 d electrons.

For nd<sup>N</sup> ions (n = 3, 4, 5; N = 1 to 9) of charge q = 2 to 8, the calculated energies of the two arrays are E = a + bq + cN + dqN + eq² (Table 4), which reproduces the ratios to 0.6% on average and 2.5% at worst. In 23 ions with measured arrays ln(E₂/E₁) agrees with a correlation of 0.99 and a scatter of 0.05. The frequency follows from (3).

**Table 4.** Coefficients in cm⁻¹. E₁: (n+1)s-(n+1)p. E₂: nd-(n+1)p.

| | | a | b | c | d | e |
|---|---|---|---|---|---|---|
| 3d | E₁ | 11,131 | 10,685 | 1,677 | 546 | 10 |
| | E₂ | −42,358 | 34,714 | 2,763 | 2,560 | 5,970 |
| 4d | E₁ | 11,029 | 9,844 | 1,752 | 329 | 31 |
| | E₂ | −33,714 | 24,803 | 5,887 | 2,381 | 2,925 |
| 5d | E₁ | 13,758 | 11,331 | 2,304 | 395 | 106 |
| | E₂ | −37,267 | 26,273 | 6,259 | 1,547 | 1,741 |

For 108 ions with fewer than 60 lines in the database, 101 of them with none, `predictions/open.csv` gives k, λ and 68% and 90% sets, committed on 24 December 2026. Examples: Au VI to IX 24.7, 23.3, 22.0, 21.2; Hg V to IX 26.4, 24.4, 22.6, 21.7, 20.8; Rh IV to VII 19.9, 17.9, 16.5, 15.5; Ru IV to VI 20.9, 18.4, 17.0. The rule is rejected if, with at least 20 new lists of 60 or more measured
lines, the mean match does not exceed that of exchanged predictions at p < 0.01, or if fewer than 70% of the 90% sets contain the best k.

The lines of Fe II beyond 50,000 cm⁻¹ remain unread. By (6) the present theory makes no prediction for them.

## 9. Discussion

The law is a statement about curves more than about single numbers. In a list with many arrays several maxima are nearly equal, and small shifts decide which is the highest. That is why the match is good where the best k is still wrong in half of the cases.

Tier B knows which transitions have been observed and how many lines each contributes. A calculation that starts from Z and charge alone must also predict what observers have recorded; tier A shows how much is lost.

The energies are the weak point for low charges. Multiconfiguration methods reach errors of 1% or less in many ions and would extend (6) to the range where Fe II lies, provided that all important arrays are that accurate. That would be a sharp test.

Only sections 5 and, in future, 8 are confirmatory. The derivation was completed after the platinum sequence had been seen, and the explanations in section 6 were looked for.

## 10. Conclusion

The recurrence frequency of an atomic line list is the interference frequency of its transition arrays. It can be calculated from nuclear charge and configurations by conventional atomic theory, within limits set by the accuracy of the energies, and predictions made this way held on lists that had not been read. It is a function of energy ratios and therefore not of any single atomic quantity. The data give no support to a
universal frequency or to an additional mechanism.

## Data and code

Everything is in `validation/scaling_law`: the database of 255 spectra, code, frozen protocol and predictions with hashes, raw lists, results and tests. The commits are `d7dc584` (tier A), `4f13262` (tier B), `bab342e` (evaluation) and `04e6458` (open predictions).

## References

1. D. Sornette, Discrete-scale invariance and complex dimensions, *Phys. Rep.* **297**, 239 (1998).
2. A. Kramida, Yu. Ralchenko, J. Reader and NIST ASD Team, *NIST Atomic Spectra Database*, https://physics.nist.gov/asd, doi:10.18434/T4W30F.
3. Survey of 255 spectra, `validation/full_survey/MANUSCRIPT.md` in this repository.
4. R. D. Cowan, *The Theory of Atomic Structure and Spectra* (University of California Press, 1981).
5. C. Bauche-Arnoult, J. Bauche and M. Klapisch, Variance of the distributions of energy levels and of the transition arrays in atomic spectra, *Phys. Rev. A* **20**, 2424 (1979); part II, **25**, 2641 (1982).
6. W. Kutzelnigg and W. Liu, Quasirelativistic theory equivalent to fully relativistic theory, *J. Chem. Phys.* **123**, 241102 (2005).
7. V. Efimov, Energy levels arising from resonant two-body forces in a three-body system, *Phys. Lett. B* **33**, 563 (1970).
8. R. J. Reyes, Exact scale-winding bijection between discrete scale invariance and WCT active-domain phase closure (2026), doi:10.5281/zenodo.22665914.
9. R. J. Reyes, Filament reduction and phase quantization of curvature-locked modes (2026), doi:10.5281/zenodo.22666758.
