# Collective spectral interference in atomic spectra and black hole masses: tests of candidate common laws

*Interpretation corrected 25 December 2026. See [RESEARCH_SCOPE.md](../../RESEARCH_SCOPE.md). The rendered PDF is a historical pre-clarification snapshot. No numerical result or frozen endpoint has been changed.*

*Draft. Authors, affiliations and acknowledgements to be added. Not submitted or deposited anywhere.*

## Abstract

Log-periodic recurrences have been reported in atomic line lists, in the chirp masses of merging black holes and in particle spectra, and it has been proposed that they follow from one law of geometric confinement and scale–winding. We test this. In all cases the recurrence can be written as a collective sum over groups, S(k) = B(k) Σ w<sub>a</sub>φ<sub>a</sub>(k)e<sup>ikμ<sub>a</sub></sup>. Each pair of groups obeys k = 2πn/|ln q| exactly. This is an identity and no evidence for a mechanism. We therefore ask whether centres, shapes and weights follow from inputs fixed beforehand, and whether anything beyond the identity is shared.

For atoms the inputs come from Hartree–Fock theory. Predictions for ions that had never been examined were frozen before their energies were read. For 14 ions the frequency was right within 3% in 64% (chance 3%), and whole curves correlated by 0.79 (chance 0.14). Earlier, 74 more diverse ions gave 23%. For 344 black hole mergers, ordinary population models with two or three mass peaks, fitted to 173 events, describe 171 later events better than a log-periodic wave frozen on the same data. A ladder of repeated mergers gives k = 9.76 only if generations do not mix, because mergers between neighbouring rungs always fall half a turn off, and the measured spins disfavour it.

The one collective curve that the curvature–torsion operator predicts without a free number fails on atoms and on black holes. The recurrence of Fe II at k = 31.33 does not continue in 2,738 lines that had been kept closed. Harmonics are not shared between domains, and none of 15 preselected constants connects them. We establish a common calculation, but no shared physical law or evidence favouring wave-confinement theory over conventional physics in these tested models. The results do not exclude every possible independently derived variable-scale relationship.

## 1. The question

A list of positive numbers x can be searched for a recurrence in ln x. Such searches have given k = 31.33 for Fe II [1], 9.70 for the chirp masses of GWTC [2], 7.03 for a CMS spectrum and a slope of 1.228 in LHCb data [3]. Four relations have been proposed that come near these numbers: 9.7632, 7.0134, 30.992 and 1.2247. All were written down after the data were known.

A geometric operator H<sub>γ</sub> = −∂<sub>s</sub>² + ⅔(κ²+τ²) on closed curves [4] supplies exact scaling laws, among them k<sub>n</sub> = 2πn/|β ln(λ₂/λ₁)|. Earlier studies found that one ratio and one integer do not predict atomic frequencies, while the sum over all groups of an ion does, in part [5]. The new hypothesis is that a *collective* law, not a single ratio, is what the domains share.

We separate four statements that are easily mixed up:

1. only standard Fourier behaviour is shared;
2. the domains belong to one statistical class;
3. they share a dynamical mechanism;
4. the wave-confinement theory (WCT) predicts them, and conventional theory does not.

## 2. The collective law

### 2.1 Definition and pairs

```math
S(k)=B(k)\sum_a w_a\,\varphi_a(k)\,e^{ik\mu_a},\qquad B(k)=1-e^{-k^2Q^2/2},\qquad P(k)=|S(k)|^2
```

μ<sub>a</sub> is the centre of group a in ln x, φ<sub>a</sub> the transform of its shape, w<sub>a</sub> its weight and Q the width of the smooth background. Written in pairs, with φ<sub>a</sub> = |φ<sub>a</sub>|e<sup>iθ<sub>a</sub></sup>,

```math
P(k)=B(k)^2\sum_{a,b}w_aw_b|\varphi_a||\varphi_b|\cos\big(k(\mu_a-\mu_b)+\theta_a-\theta_b\big).
```

A pair of narrow groups is brightest at k = 2πn/|μ<sub>a</sub> − μ<sub>b</sub>|. The scale–winding relation thus holds for each pair, and the list shows the sum. All pairs are bright together only if the separations are commensurate.

### 2.2 What moves the peak

For two groups of width σ at distance Δ

```math
k\simeq k_n+\frac{4k_n}{\Delta^2}\left[\frac{Q^2e^{-k_n^2Q^2/2}}{1-e^{-k_n^2Q^2/2}}-\sigma^2\right].
```

Width lowers k, the background raises it. Weights move the peak only when there are three or more groups. A splitting δ multiplies a group by cos(kδ/2) and removes it at k = π/δ. Skewness turns the phase by γσ³k³/6. When two peaks have nearly the same height, a small change makes k jump. That is why only 268 of 807 atomic lists have a k that survives a change of the binning.

### 2.3 One loop has no free number

If a list were the spectrum of one closed curve, counted with weight 1/E,

```math
S(k)\propto\sum_j\lambda_j^{-(1-ik)/2}=\zeta_{H_\gamma}\!\left(\tfrac{1-ik}{2}\right).
```

A change of size turns only the phase. The operator thus predicts a complete curve P(k). This is a sharp test of the theory, and the only collective one it allows without additional input. For several loops their sizes enter as centres, and the operator does not fix them.

### 2.4 Repeated mergers

Let black hole masses form a ladder with ratio r = 2η. Equal partners give chirp masses with step ln r. A merger between neighbouring rungs lies above the lower one by the fraction

```math
\frac35-\frac{\ln\frac{1+r}{2}}{5\ln r}
```

of a step. This is 0.500 for r → 1 and 0.483 for r = 2. Mixed mergers are therefore almost exactly out of phase with the fundamental for every possible mass loss, and in phase with its second harmonic (Fig. 9).

## 3. Data and rules

**Atoms.** All 807 line lists of the NIST database [1] with at least 20 usable lines, 98 elements, each once. Groups are pairs of electron configurations. For 546 ions a Hartree–Fock calculation without fit gives all allowed lines.

**Black holes.** 344 events of the cumulative GWTC-6 table with astrophysical probability of at least 0.5: 173 used to freeze the wave (k = 9.7, amplitude 0.385, phase 1.098), 104 from GWTC-5 and 67 from GWTC-6. The sensitivity comes from the public injections.

**Particle spectra.** The binned public spectra of the CMS and LHCb studies. For CMS the background is not identifiable. The LHCb number is a slope and no frequency. Both enter only the comparison of harmonics.

**Null catalogues.** 40 catalogues of 807 lists each, 20 with random lines on a random smooth background and 20 with random clusters. For predictions, chance means that whole isoelectronic sequences exchange them.

**Order.** The rules for examined data were committed first and are called retrospective all the same. For closed data, rule and code, level tables, predictions and evaluation are separate commits. 21 ions and the Fe II lines beyond 50,000 cm⁻¹ had been kept closed by earlier studies.

## 4. Atoms

### 4.1 Many groups, no special order

![Shares of the groups](figures/fig1_shares.png)

*Figure 1. How many transition groups make the peak, its height against versions with exchanged centres, and the role of single pairs. 632 lists.*

Two groups make half of the peak and six make 90% (medians). Without one of the groups k changes in 80% of the lists. The recurrence is collective. But it is not special: the peak is as high as with exchanged centres (mean rank 0.49, expected 0.50), and the strongest pair gives k in 59% of the lists, *less* often than with exchanged centres (69%). To find a pair whose ratio fits a frequency is easy and means nothing.

![Pairs](figures/fig14_pairs.png)

*Figure 2. Contribution of every pair of groups to the power at k.*

### 4.2 What the calculation needs

![Steps](figures/fig2_steps.png)

*Figure 3. From centres to complete lines.*

Centres alone reproduce k of the full calculation in 22% of 546 ions, centres and widths in 42%, eight parts per group in 76%. The measured k is reached in 14%, 24%, 23% and, with all lines, 25%. After the widths, more detail of the same calculation does not help. The error of the calculated energies is the limit. Spin–orbit coupling matters: without it the blind hit rate falls from 23% to 11% [5].

### 4.3 The closed ions

![Fourteen ions](figures/fig10_blind.png)

*Figure 4. Predicted before the energies were read.*

| | Endpoint | Value | Chance | p, corrected for 7 | |
|---|---|---|---|---|---|
| N1 | Curve | 0.79 | 0.14 | 0.0003 | passed |
| N2 | k within 3% | 64% (35–87%) | 3% | 0.0003 | passed |
| N3 | Four highest peaks | 64% | 11% | 0.0003 | passed |
| N4 | Harmonics | 0.58 | 0.08 | 0.0003 | passed |
| N5 | One loop | 0.03 | 0 | 0.80 | failed |
| N6 | Multiples of 9.7 | 0.06 | 0 | 0.80 | failed |
| N7 | Fe II, new region | 0.45 | 0.17 | 0.80 | failed |

The four passed endpoints belong to ordinary atomic physics. The rate is higher than the 23% found for 74 ions earlier. Most new ions have an open 3d shell and thousands of lines. Together 26 of 88 ions are right, 30%. One hit (Se VIII) is trivial, because the curve only falls from the lowest allowed k.

### 4.4 Fe II

![Fe II](figures/fig11_iron.png)

*Figure 5. The closed region of Fe II.*

The frozen wave k = 31.3265 does not continue. Its statistic is −211 where a positive value was required (p = 0.90). The predictions from known levels (38.3) and from Hartree–Fock (32.0) miss the measured 26.3 as well.

With all 13,596 lines the highest peak of Fe II lies at 9.69, next to the black hole value of 9.70. We report this because it is there, and we give it no weight. It was found after the evaluation, in one of 807 lists. It moves to 11.7, 24.6 or 31.2 when the range changes. The endpoint N6, frozen for just this idea, failed. The only other lists within 3% of 9.7 are five lithium-like ions with nearly the same 26 lines.

## 5. The loop

![Loops](figures/fig3_loops.png)

*Figure 6. The parameter-free curve of one loop, and the part of its match that depends on the right k axis.*

Circle and torus knots (2,3) and (3,2), with modes, even modes and differences, were compared with all 807 lists. After correction for 27 numbers the plain match lies above both kinds of null catalogues for two templates, the modes of the circle (0.074 against 0.053) and the differences of the knot (3,2) (0.200 against 0.145). Both match as well with a k axis stretched by up to 20%, which only shows that the curves are broad. The part of the match that needs the right axis is not significant for any template (smallest corrected p = 0.14), and k is hit no more often than in null catalogues. On the closed ions the circle gave p = 0.33. As a model of black hole masses, with its scale and width fitted, the loop is worse than a smooth background (score −9.5).

## 6. Black holes

![Masses](figures/fig4_masses.png)

*Figure 7. Later events and models fitted to earlier ones.*

![Scores](figures/fig6_scores.png)

*Figure 8. Scores on later events, and the gain when a wave is added.*

On the 171 later events the frozen wave scores 15.5 against a smooth background. This repeats the known result [2]. A broken power law with two peaks scores 29.0 and three Gaussians 34.1, all fitted to the same 173 events. If the wave were true, such a lead would occur in fewer than 1 of 2,000 simulated catalogues. If the two-peak model is true, it is typical. Whether a wave adds something to peaks stays open: in cross-validation the gain is 2 to 8 with errors of 3 to 6.

![Ladder](figures/fig5_ladder.png)

*Figure 9. Mixed mergers fall into the gaps of the ladder.*

![Spins](figures/fig7_spin.png)

*Figure 10. Spins against the ladder.*

A ladder of repeated mergers has been proposed for the observed peaks [6]. With the retention candidate η = 0.95162 it has k = 9.7632, but only without mixing. In 32 simulated populations k came within 5% of this value in 7, all with a narrow first peak and a strong preference for equal masses. Fitted to the masses, the ladder consists to 86% of repeated mergers between 22.6 and 37.3 M☉. The effective spins allow at most 20% (one-sided 95%, isotropic spins). Peaks near 8 and 30 M☉ are established by conventional population studies [7]. In the three-Gaussian model 64% of the power at k = 9.7 comes from the narrow peak at 8 M☉ alone and 32% from its interference with the peak at 30 M☉ (Fig. 2). This is no sequence of peaks, and nothing in WCT sets their places.

## 7. Is anything shared?

![Overlay](figures/fig8_overlay.png)

*Figure 11. What remains when the main waves are taken out.*

With u = k ln(x/x₀) all main waves coincide by construction. The harmonics do not: the likeness between GWTC and the atomic lists is 0.218, in null catalogues 0.210 ± 0.013. Adding the mean atomic harmonics to the black hole wave improves its score from 15.5 to 16.9, and harmonics of random lists improve it more. Fifteen tests with the constants 2, 3, √2, √3, √(3/2), √6, π, η and with multiples of 9.7 give no corrected p below 0.71.

![Ratios](figures/fig9_ratios.png)

*Figure 12. Atomic frequencies in units of 9.7, and Fe II in different ranges.*

Among the four statements of section 1, standard Fourier behaviour is the only shared structure established by these tests. The tested numerical transfers and common templates are not supported. This is not a logical rejection of a different, independently derived map between variable scales.

This agrees with an audit of the four published correspondences by their author [3]: leaving one domain out, the others miss it by 16% to 136%.

## 8. What would change this result

![Future](figures/fig13_future.png)

*Figure 13. The frozen test for GWTC-7.*

Densities of eleven models are frozen for GWTC-7. With 200 new events the sign of one number separates the wave from ordinary peaks in 99% of simulated catalogues. If the wave wins, it would favour the frozen wave over the specified competing models under this scoring protocol, not reject all conventional explanations.

A collective cross-domain law would need one input, fixed beforehand, that predicts numbers in two domains better than the ordinary model of each. The prior constant-frequency Fe II continuation and the selected parameter-free loop template fail their respective tests. Such outcomes constrain those models. A general variable-scale relationship requires its own independently specified map and falsifiable predictions; it does not require a universal k or fixed multiples of 9.7.

## 9. Limits

- N5, N6 and N7 have little power: they would show only strong effects. The failure of the frozen Fe II wave is clear, theirs is not proof of absence.
- The ordinary black hole models were chosen with knowledge of the published peaks. Only the masses of the later events are new to them.
- Masses and spins are best values without uncertainties. The spin argument assumes isotropic directions.
- 14 ions from eight sequences are a small sample.
- Level tables give all allowed transitions between known levels, not lines as observed.

## 10. Conclusion

Collective interference is the right description of recurrences in atomic line lists, and it is predictive there because atomic theory supplies the groups. The same description fits black hole masses, where conventional peaks supply the groups. No shared invariant beyond the Fourier sum has been established by the tested transfers. The scale–winding relation holds for every pair of groups and selects none. The one curve that the curvature–torsion operator predicts by itself is not found. We find no evidence for a common physical mechanism, and none that uniquely supports WCT.

## Data and code

Everything is in `validation/collective_closure` of the public repository [1], with protocol, frozen predictions, tests and a list of all negative results. Commits: rule `82a87e2`, tables `1131fe6`, predictions `0c1544b`, evaluation `44c618b`.

## References

1. NIST repository of this study, github.com/rickyjreyes/NIST; data: Kramida et al., NIST Atomic Spectra Database.
2. GWTC repository, github.com/rickyjreyes/GWTC; data: LIGO, Virgo and KAGRA catalogues, Gravitational Wave Open Science Center.
3. geometry_of_resonance, docs/cross_domain, and the LHC repository, github.com/rickyjreyes; data: CERN Open Data.
4. *Scale-Invariant Spectral Geometry of Curvature–Torsion Confinement*, author's manuscript, 24 December 2026.
5. *Can atomic transition groups realize the scale–winding relation?*, `validation/physical_closure/MANUSCRIPT.md` in [1].
6. V. Tiwari, *The chirp-mass ladder: a new rung emerges*, arXiv:2606.18081.
7. A. G. Abac et al., *GWTC-4.0: Population properties of merging compact binaries*, arXiv:2508.18083.
8. Remnant masses, spins and recoils: E. Barausse, V. Morozova, L. Rezzolla, ApJ 758, 63 (2012); E. Barausse, L. Rezzolla, ApJ 704, L40 (2009); C. O. Lousto et al., Phys. Rev. D 85, 084015 (2012).
