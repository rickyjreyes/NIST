# The collective law: derivation and closure conditions

Every numbered statement is checked with separate code in [`cc_derive.py`](cc_derive.py) or in the module named. The curvature–torsion operator, its spectrum and the dilation laws are taken from the author's manuscript and are not proved again.

## 1. Definition

A list of positive observables x (photon energies, masses) consists of groups a. Group a has weight w_a, centre μ_a in ln x and a normalised shape with transform φ_a(k). After a smooth background of width Q is removed,

```math
S(k)=B(k)\sum_a w_a\,\varphi_a(k)\,e^{ik\mu_a},\qquad P(k)=|S(k)|^2,\qquad B(k)=1-e^{-k^2Q^2/2}.
```

For the atomic lists Q = 0.0863, for the black hole masses Q = 0.1968 (the bandwidth of the frozen background). B(0) = 0 removes the trivial maximum at k = 0. **k** is the place of the highest value of P (in practice of the Poisson likelihood gain, which has the same peaks) with at least three cycles in the list, k ≥ 6π/R.

This is a Fourier transform. It holds for any list of positive numbers and is no prediction of any theory.

## 2. Pairs

```math
P(k)=B(k)^2\sum_{a,b}w_aw_b|\varphi_a||\varphi_b|\cos\!\big(k(\mu_a-\mu_b)+\theta_a-\theta_b\big),\qquad \varphi_a=|\varphi_a|e^{i\theta_a}.
```

The cosine factor of a pair is maximal when k(μ_a − μ_b) + θ_a − θ_b = 2πn. For narrow symmetric groups with negligible relative shape phase this gives the scale–winding candidate k_n = 2πn/|ln q_ab|, where q_ab = exp(μ_a − μ_b), or k_n = 2πn/|β ln(λ₂/λ₁)| if x = Cλ^β. It is a phase condition, not necessarily the maximum of the weighted pair or the collective likelihood. The full pair term includes the k-dependent shape phases and amplitudes. A single k makes all pairs bright only if the separations are commensurate: k|μ_a − μ_b| = 2πn_ab with n_ab + n_bc = n_ac for every triple. Real lists do not fulfil that; the peak is a compromise.

## Scope of scaling and frequency transformations

See [RESEARCH_SCOPE.md](../../RESEARCH_SCOPE.md). The pairwise phase relation does not impose a universal k. For an independently justified log-coordinate map ell' = a + b ell, the pushforward of the same normalized weighted measure has S'(k) = exp(ika) S(bk) and P'(k) = P(bk), so corresponding frequencies obey k' = k/|b|. The residual form needs the baseline, window and weights transformed consistently. Uniform multiplicative scaling is b = 1, which leaves k invariant; changing dimensionless geometry or the observable map may change k.

These are mathematical identities, not evidence for a physical map between NIST and GWTC. A fixed-frequency model or fixed-multiple model must be tested and interpreted only within its own assumptions.

## 3. What moves the peak

1. **Weights.** For two groups of equal shape the weights change the contrast, not k. For three or more they move k.
2. **Width and background.** For two groups with Gaussian width σ at distance Δ

```math
k\simeq k_n+\frac{4k_n}{\Delta^2}\left[\frac{Q^2e^{-k_n^2Q^2/2}}{1-e^{-k_n^2Q^2/2}}-\sigma^2\right].
```

   Broadening lowers k, the background raises it. Example Δ = 1.8, σ = 0.03, n = 9: 31.416 → 31.3885 (formula 31.3885). For the black hole masses with one winding and σ = 0.10 the shift is −2.0% (formula −2.6%).
3. **Splitting.** A group split into two halves a distance δ apart gets the factor cos(kδ/2) and vanishes at k = π/δ. A relative splitting of 5% therefore removes a group at k ≈ 63 and halves its power at k ≈ 31. This is how spin–orbit coupling acts at first order.
4. **Asymmetry.** A third moment γσ³ gives the phase θ = −γσ³k³/6: the group acts as if its centre were moved by γσ³k²/6. Between k = 10 and 80 that grows 64-fold, so a mean value alone is not enough at high k.
5. **Everything together.** With P₀ a curve and P₁ a small addition, the peak moves by δk = −P₁′/P₀″. Lists with several nearly equal peaks have small P₀″ and heights that differ by a few percent; there k jumps instead of moving. This is why k is stable in only a third of the lists.

## 4. Invariance

- x → cx: S gets the phase e^{ik ln c}; P is unchanged (checked to 10⁻¹⁴). This is the established dilation law.
- x → x^β: P(k) → P(βk) if the background width is scaled too. Then k → k/β and all harmonic ratios stay.
- Invariants of a list are therefore: ratios of peak heights, r_m = |S(mk)|/|S(k)|, ψ_m = arg S(mk) − m arg S(k), and k only together with β.

## 5. What the curvature–torsion operator contributes

A loop with H_γ = −∂ₛ² + ⅔(κ²+τ²) gives energies E_j = ħc√λ_j. If a list were the spectrum of one loop, each mode counted with weight E_j^{−1},

```math
S(k)=\sum_jE_j^{-1}E_j^{ik}\ \propto\ \sum_j\lambda_j^{-(1-ik)/2}=\zeta_{H_\gamma}\!\left(\tfrac{1-ik}{2}\right),
```

the spectral zeta function of the operator on the line Re s = ½. Changing the size of the loop only turns its phase. **So a single loop predicts a complete curve P(k) with no free number.** This is the one new, falsifiable collective prediction that follows from the operator alone. It is tested in Part A4 and frozen as N5.

For more than one loop, sizes L_i enter as centres −ln L_i, and P(k) is the loop curve times |Σ w_i e^{−ik ln L_i}|². The operator does not say which sizes occur. Two loops in the ratio 2 give k = 9.0647, in the ratio 1.9032 k = 9.7632; to choose the ratio is to choose the answer. This is the fixed-loop obstruction again, one level higher.

## 6. Merging black holes as a collective spectrum

Take a ladder of masses m_g = m₁r^{g−1}, r = 2η. Two equal partners of rung g give chirp masses in steps of ln r. With η = 0.95162 (the published merger-retention candidate) r = 1.90324 and k = 2π/ln r = 9.7632.

A complete population also has mergers between neighbouring rungs. Their chirp mass lies above the lower rung by

```math
\frac{\ln(\mathcal M_{12}/\mathcal M_{11})}{\ln r}=\frac35-\frac{\ln\frac{1+r}{2}}{5\ln r}\ \xrightarrow{r\to1}\ \frac12 .
```

The value is 0.500 at r = 1, 0.484 at r = 1.903 and 0.483 at r = 2. **Mixed mergers sit half a turn away for every possible energy loss.** They weaken the fundamental and strengthen the second harmonic (k ≈ 20): with as many mixed as equal mergers the amplitude at k = 9.76 falls to 34%, at k = 19.5 it stays at 99.6%. A hierarchical population gives k ≈ 9.76 only if black holes hardly merge across rungs, and that condition has to be added by hand. Conventional population synthesis, not WCT, decides it.

## 7. When would the collective law be closed?

The chain *theory → groups → list → k* is closed if the centres, shapes and weights follow from inputs that were not read from the list.

| Domain | Centres | Shapes | Weights | Closed? |
|---|---|---|---|---|
| NIST lists | Hartree–Fock, no fit | spin–orbit and Slater integrals, no fit | number of allowed transitions | yes, by ordinary atomic physics; limited by energy errors |
| GWTC masses | ladder: needs the first mass and r | needs the width of the first generation | needs pairing and rates | no; models have 6 to 11 fitted numbers |
| CMS | no model | background not identifiable | – | no |
| LHCb | the published number is a slope, not a frequency | – | – | no frequency was predicted |
| WCT loop | circle or knot: no free number | – | mode weights by assumption | yes for one loop; the prediction fails |

A *common* mechanism would need in addition that one set of (μ, φ, w), or a map between the sets fixed beforehand, serves two domains. None is known. The Fourier relation is shared by all lists of positive numbers and does not count.
