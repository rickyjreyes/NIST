# What is claimed, and what was only tried

Author's clarification of 25 December 2026: the hypothesis is that one **relationship** governs the scales of different systems. It is not that the scales are equal. This page sorts every hypothesis tested in this repository accordingly. No result, frozen file or p-value was changed. What changes is which statement a result speaks about.

The tests below were finished before the clarification was written. The relation itself was already stated in this form in the author's manuscript of 24 December 2026 (sections 5.1, 9.1 and 10): the ratio "depends on shape, mode and polarization", 30.9925 is listed for Fe II only, and four numerical proximities "cannot determine a common γ".

## The author's claims

| | Claim | Where | Status |
|---|---|---|---|
| C1 | H<sub>γ</sub> = −∂ₛ² + ⅔(κ²+τ²) has eigenvalues that scale as a⁻² under dilation; ratios stay | Theorem 2, Corollary 3 | proven, checked numerically |
| C2 | k<sub>i,n</sub> = 2πn / \|β<sub>i</sub> ln(λ<sub>i,2</sub>/λ<sub>i,1</sub>)\| for each system i, with its own ratio, β and n | Eq. 26 and 27 | mathematical identity, if the observable is periodic |
| C3 | One fixed loop has no infinite geometric progression of levels | Theorem 4 | proven |
| C4 | Ratio, β, n and the observable map must be fixed independently before a test | Section 10 | condition on every test, not a result |
| C5 | Different systems have different k *because* their ratios, maps and windings differ, and the differences can be predicted | clarification of 25 December 2026 | the question of [`scale_relations`](scale_relations/REPORT.md) |

## Auxiliary hypotheses

They were added to have something to test. The author does not claim them. Their failure does not count against C1 to C5, and it would have been no evidence for them if they had passed.

| Hypothesis | Introduced in | Result |
|---|---|---|
| Every atom has k = 30.99248 | `full_survey` P1, there called "the WCT candidate"; `atomic_signatures` H_CLE8, after a test rule registered in the `math` repository (PR 124) | failed, p = 0.29 |
| An atom keeps one k in every energy range | `full_survey` P2 | failed, p = 0.33 |
| The Fe II wave k = 31.33 goes on beyond 50,000 cm⁻¹ | `atomic_signatures`, evaluated in `collective_closure` | failed |
| Atomic k are multiples of 9.7 | `collective_closure` N6 | failed |
| Fixed constants (√2, √3, √(3/2), √6, π, η …) connect all atomic k with 9.7 | `collective_closure` A7 | failed |
| A whole spectrum follows from a single pair of groups | `physical_closure` T3 | failed, 4.1% against 3.1% |
| Normalized spectra fall on one curve or a few families | `physical_closure`, `collective_closure` A6 | not found |
| Groups form a progression E, qE, q²E | `physical_closure` | not found |
| A line list is the spectrum of one closed loop | `collective_closure` N5 | failed |
| Electron orbits are the loops γ | `curvature_torsion` | failed, 2 of 20 checks |

The last two are attempts at the missing physical map (C4). They show that these two maps do not work. They do not test whether another map exists.

## What this does not change

- Where k was predicted in advance and found, the ratios came from ordinary atomic theory.
- The relation C2 with freely chosen ratio, β and n fits every number. It can only fail, and only succeed, when these inputs are fixed first.
