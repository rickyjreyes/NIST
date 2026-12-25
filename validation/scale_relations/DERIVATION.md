# From the scale of one system to the scale of another

**Class of each statement:** [I] identity, [D] derived with a stated condition, [P] needs physics from outside.

## 1. Starting point

The author's relation for a system i is

```math
k_{i,n}=\frac{2\pi n}{|\beta_i\ln(\lambda_{i,2}/\lambda_{i,1})|}.
```

It is an identity for one periodic component [I]. A measured list contains many pairs. With groups a, centres μ<sub>a</sub> in ln x and transforms S<sub>a</sub>(k) (weight, shape and phase of the group), the curve is P(k) = |Σ S<sub>a</sub>(k)|², and each pair contributes most at k|μ<sub>a</sub> − μ<sub>b</sub>| = 2πn<sub>ab</sub>. Different systems therefore have different k as soon as their separations differ. Equal k would be the exception.

## 2. Transformations

| | Change | Effect on P(k) | What stays |
|---|---|---|---|
| T0 | All energies times c (dilation) | none; phase turns by k ln c | everything: k, heights, harmonics [I] |
| T1 | Observable x → x<sup>β</sup> | P(k) → P(βk), when the background is taken in the same units; k → k/β | β·k, harmonic ratios, their relative phases [I] |
| T2 | Observable x → x·g, g different for each object | k stays, amplitude × ⟨e<sup>ik ln g</sup>⟩, about e<sup>−k²var(ln g)/2</sup> if g is independent of x | k [D: independence, small spread] |
| T3 | Groups move by d<sub>a</sub>, different for each | each peak moves by its own amount, section 3 | winding numbers of the pairs that carry the peak, as long as the peak survives [D] |
| T4 | Mass of a molecule, μ<sub>i</sub> → μ<sub>j</sub>, ρ = √(μ<sub>i</sub>/μ<sub>j</sub>) | ω → ρω, B → ρ²B, so ln(ω/B) → ln(ω/B) − ln ρ | the bond potential V(R) [P: electrons do not feel the mass] |
| T5 | Nuclear charge at fixed electron number | changes d<sub>a</sub> from Hartree–Fock theory | group structure [P] |

T0 is the author's Theorem 2 and Corollary 3 on the level of a whole list.

## 3. How one peak moves

At a peak P′(k) = 0. Moving the centres by small d<sub>a</sub>:

```math
dk=-\frac{1}{P''(k)}\sum_a\frac{\partial^2P}{\partial k\,\partial\mu_a}\,d_a .
```

If the pairs that carry the peak are in phase, k Δ<sub>ab</sub> = 2πn<sub>ab</sub>, and shapes change slowly with k, then with W<sub>ab</sub> = |S<sub>a</sub>||S<sub>b</sub>|

```math
\frac{dk}{k}=-\frac{\sum W_{ab}\,\Delta_{ab}\,d\Delta_{ab}}{\sum W_{ab}\,\Delta_{ab}^2}.
```

For one pair this is dk/k = −d ln|Δ|, the scale–winding relation at constant n. So the relation survives collectively, *with the weights of the peak in question*.

**Consequence.** There is one stretch for the whole curve only if all Δ<sub>ab</sub> change by the same factor. In general they do not, and peaks overtake each other: the highest peak of system j is then another one than that of system i, and its winding numbers differ. A comparison of the two highest peaks alone will miss the relation. Our first rule (A1) made that mistake.

**Range.** The formula holds while the shift is small against the distance of neighbouring peaks, 2π/R (R: range in ln x). Beyond that the shift is followed in steps, or the whole list is moved.

## 4. Diatomic molecules: one relation with one leading number

Energies are E(v,N) = ω(v+½) − ωx(v+½)² + BN(N+1) − α(v+½)N(N+1) − DN²(N+1)². Dividing by B and using T0,

```math
P_{\rm molecule}(k)=F\!\left(k;\ \frac{\omega}{B},\ x,\ \frac{\alpha}{B},\ \frac{D}{B}\right)
```

with the same F for every molecule and no constant to fit [D: rule for the list fixed]. The last three numbers are small. To leading order there is one number, ω/B, the ratio of the two kinds of modes. In terms of the bond, ω/B = 2R₀²√(fμ)/ħ (f: force constant): it depends on the shape of the potential against the mass, not on the size of the energies.

**Semiclassical mass rule.** The quantum condition contains only (v+½)/√μ and N(N+1)/μ. So the levels of isotopologue j are those of i at v'+½ = ρ(v+½), N'(N'+1) = ρ²N(N+1). For the constants: ω → ρω, ωx → ρ²ωx, B → ρ²B, α → ρ³α, D → ρ⁴D.

## 5. Invariants

| Quantity | Invariant under | Predicts more than Fourier mathematics? |
|---|---|---|
| P(k), k, r<sub>m</sub>, ψ<sub>m</sub> | T0 | No. True for every list of positive numbers |
| βk | T1 | No |
| n<sub>ab</sub> of a peak | small T3 | No by itself. Yes together with d<sub>a</sub> from physics |
| ln(ω/B) − ½ ln μ | T4 | Yes: it fixes the curve of one isotopologue from another. The physics is the Born–Oppenheimer separation |
| ω/B | change of molecule at equal ω/B | Yes: molecules of different elements get the same curve. The physics is the harmonic oscillator and rigid rotor |

## 6. Between domains

A transformation between, say, atoms and black holes would be a map that turns the groups of one into the groups of the other, with d<sub>a</sub>, β and n known beforehand. None is known to us, in the WCT texts or elsewhere. The relation of section 1 can always be satisfied for two systems by choosing ln q<sub>i</sub>/ln q<sub>j</sub> = k<sub>j</sub>/k<sub>i</sub> afterwards. That has no content, so it is not done here.

What would do: two of the four domains with ratio, β and n fixed from outside, and the third measured. The table in [`REPORT.md`](REPORT.md) lists what is missing in each.
