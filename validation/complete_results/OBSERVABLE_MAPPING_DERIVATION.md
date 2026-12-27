# What fixes a spectral frequency, and what WCT says about it

Labels: **[I]** identity, **[T]** theorem of the author's manuscript, **[C]** conventional physics, **[A]** our choice, **[–]** not given by anything we found.

## 1. The rule k = 2π/ln q

Take two groups of lines with mean energies E₁ and E₂, q = E₂/E₁, sizes N₁ and N₂, and shapes with transforms g₁(k), g₂(k) in ln E. The curve that the program measures is, up to its background filter F(k),

```math
P(k)=F(k)\,\Big|\sum_a N_a g_a(k)\,e^{ik\ln E_a}\Big|^2
=F(k)\Big[\sum_a N_a^2|g_a|^2+2\sum_{a<b}N_aN_b|g_ag_b|\cos\!\big(k\ln q_{ab}+\varphi_{ab}\big)\Big].
```

If only two groups exist and their shapes are alike (φ = 0), the crests lie at k ln q = 2πn. So **k = 2π/ln q is the first crest of a two-group list** [I]. Three things follow:

1. **It is true for any two positive numbers.** No confinement, loop or curvature enters.
2. **The first crest is rarely the highest peak.** F(k) suppresses k below about 6π/R (R: length of the list in ln E), and with m groups there are m(m − 1)/2 cosines. In 169 of 547 ions the rule of `../physical_closure` takes n = 1, in 378 a higher number. In all of 807 lists the strongest pair carries 9% of the power at the median.
3. **Some pair always fits.** With any pair and n up to 5, k is matched within 3% in 79% of 556 ions. With the energies of *another* ion it is 77% (p = 0.39). A pair found afterwards is therefore not evidence.

**Test with pairs fixed beforehand** ([`cr_ratio.py`](cr_ratio.py), [`cr_controls.py`](cr_controls.py)). E₁ and E₂ are the two groups with the most lines. Energies come from Hartree–Fock theory, sizes from counting states. The target spectrum is not consulted.

| Rule | Ions | k within 3% | by exchange | p |
|---|---|---|---|---|
| k = 2π/ln q, two largest groups, calculated energies | 556, examined | 2.7% | 1.6% | 0.06 |
| the same, measured mean energies | 556, examined | 1.6% | 1.7% | 0.61 |
| k = 2π/ln q, pair of the strongest expected interference | 88, blind | 0% | 1.3% | 1 |
| k = 2πn/ln q, pair and n from the strongest expected interference | 88, blind | 5.7% | 3.4% | 0.18 |
| all groups together | 88, blind | 19% | 3.5% | ≤ 0.000002 |
| all calculated lines together | 88, blind | 30% | 4.1% | ≤ 0.000002 |

ln k and ln(2π/ln q) are weakly correlated with calculated energies (r = 0.15, p = 0.006) and not with measured ones (0.07, p = 0.14). Corrected for all statements neither counts. If the ratio were the mechanism, measured energies should do better.

## 2. Are the groups fixed without the target?

| Input | Where it comes from | Independent of the target? |
|---|---|---|
| Which configurations | list of known levels of the ion (names only) | yes, but which levels are known is itself a property of the catalogue |
| E of each group | Hartree–Fock with relativity [C] | yes |
| N, number of lines | statistical weights and selection rules [C] | yes |
| shape g(k) | Slater–Condon theory with spin–orbit coupling [C] | yes |
| which pair | largest expected N₁N₂\|g₁g₂\| **[A]** | yes; written by us, not in WCT |
| n | the same **[A]** | yes; WCT leaves n free |

So the prediction is honest, and it is a prediction of atomic theory. Where "the pair" is taken from measured lines, as in the correspondences 30.992 = 4π/ln(3/2) or 9.76, it is not independent.

## 3. What WCT supplies

The manuscript (R. J. Reyes, 24 December 2026) proves for H = −∂ₛ² + ⅔(κ² + τ²) on a closed curve: eigenvalues scale as 1/L² (Theorem 2), their ratios do not change with size (Corollary 3), and *if* a positive observable has a phase that closes over the ratio of two eigenvalues, then k = 2πn/|β ln(λ₂/λ₁)|. It says that the inputs have to be fixed independently.

| Observable | From WCT alone | Tested with an extra assumption |
|---|---|---|
| Frequency k | **no.** Needs curve, pair, β, n | one loop (N5): curve match lost nothing by stretching, p = 0.33. Two modes of an orbit (E15): 6% within 10% against 7%. Two orbitals (E16): 3% against 6% |
| Phase | **no.** H gives ratios, the phase needs an absolute energy: φ = k ln E₀ + const | E5, E11, E14: curves at chance |
| Amplitude | **no.** Needs numbers of lines N and shapes g | conventional groups give it (P5, rank correlation 0.57) |
| Rule for energy ratios | **no.** No statement which ratios occur or are absent | 15 constants and base frequencies in 807 lists: none after correction |
| Dependence on configuration | only through κ and τ of an orbit **[A]** | orders the groups better than guessing (0.71), worse than the plain size of the same orbit (0.94) |
| Dependence on charge | dilation gives **the same** ratios, so the same k along an isoelectronic sequence, if only size changes [T] | sequences do share curves (P4), but k moves; the calculated change of single energies follows it (A3) [C] |
| Spin–orbit coupling | **no term** in H, which has torsion but no coupling constant | conventional splitting doubles the hit rate, 11% → 23% |
| Which transitions make a peak | **no** | identity of section 1: every pair contributes, `../physical_closure/groups.csv.gz` lists them |

**Conclusion.** At present none of the six observables follows from WCT without an assumption that WCT does not make. Where an assumption was added and tested on unseen data, it did not beat conventional quantities. This is not a proof that no such mapping exists.

**What would close the gap:** a derivation, written down before comparison, of (a) the curve that belongs to a state, (b) the observable that carries √λ or λ, hence β, (c) which two modes, (d) n, (e) the strengths. For an atom these are five functions of Z, charge and configuration. Until one is given there is nothing WCT-specific to freeze beyond the assignments already tested.

## 4. Not assumed here

Fe II has no special role. No common k is required. No shared mechanism with black holes, CMS or other domains is assumed; [`../scale_relations/REPORT.md`](../scale_relations/REPORT.md) lists what each domain lacks.
