# Conventional physics and WCT on the same data

**WCT beat the strongest conventional competitor in none of the independent tests.** In one examined comparison it was ahead (neutral atoms, p = 0.002). The lead disappears after correction and when the competitor may use its own quantities as freely.

## 1. Molecules: one set, two scores

86 molecules, the same measured curves, no use of the target. Made after the frozen test, for description ([`cr_compare.py`](cr_compare.py), [`compare.csv`](compare.csv)).

![Mechanisms](figures/fig4_molecules.png)

| Mechanism | Input | Agreement | k within 3% |
|---|---|---|---|
| Rotation and vibration, calculated (B3LYP), all lines | masses, charges | **0.93** | **87%** |
| Group interference: four groups by change of v, with widths | the same | 0.91 | **88%** |
| Earlier molecule with nearest ω/B | the same, and 102 measured molecules | 0.91 | 83% |
| Typical curve of earlier molecules | 102 measured molecules | **0.93** | 12% |
| The four groups as points | as the first | 0.67 | 52% |
| Whole-number ladder | none | 0.77 | 1% |
| One pair and a whole number | as the first | – | 23% |
| k = 2π/ln q | as the first | – | 0% |
| WCT loop, term ⅔ | none | 0.17 | 0% |

* **Interference of all groups with their widths is enough.** It does as well as all single lines.
* **A whole-number ladder looks good (0.77) and predicts nothing.** Spacing by whole numbers gives any ladder a similar broad curve. It has k right in 1 of 86.
* **The loop comes last because of the term ⅔.** Without that term it *is* the whole-number ladder.
* The loop has no input from the molecule, the calculation has masses and charges. That is not unfair to WCT, it is the finding: nothing in WCT says how the molecule enters.

## 2. Atoms

| Data | Conventional | WCT quantity | |
|---|---|---|---|
| 88 blind ions, curve | calculated lines 0.54; by exchange 0.02 to 0.07 | no prediction without an assumption | – |
| 14 of them | the same | one loop: gains 0.03 over a stretched loop, p = 0.33 | failed |
| 420 lists, order of the groups | Hartree–Fock 0.95, orbit size 0.94 | geometry 0.71, better than guessing (p = 0.00008) | far behind |
| 420 lists, adding geometry to Hartree–Fock | 0.823 | 0.821 | no gain |
| 52 neutral atoms, order | Hartree–Fock 0.93, orbit size 0.84 | 0.90, better than size (p = 0.025), lost by correction | behind Hartree–Fock |
| 52 neutral atoms, adding geometry to all conventional quantities (N4) | 0.922 | 0.930, **p = 0.002**, 0.009 of four | lost over all statements (0.21) |
| N4 when conventional quantities may enter squared | 0.927 | 0.929, p = 0.21 | no gain |

The geometry is itself computed from ordinary Hartree–Fock orbits. If it had won, that would have shown that κ and τ of these orbits are useful quantities. It would not have shown that confinement causes the spectrum.

## 3. The mechanisms

| Mechanism | Specified without the target? | Status |
|---|---|---|
| Rotational and vibrational quantum mechanics | yes | predicts curves and k |
| First-principles energies (Hartree–Fock, B3LYP) | yes | the same, limited by their errors |
| Whole-number ladder, rational energies | yes | no k; constants 2, 3, √2, √3, √6, π … none after correction |
| Interference of all groups | yes, given the energies | **the working explanation** |
| One fixed pair, one whole number | yes, with a rule of ours | 24% against 21% (molecules), 5.7% against 3.4% (ions): not confirmed |
| WCT operator −∂² + ⅔(κ² + τ²) | operator yes; curve, modes and map to a spectrum no | every candidate map failed |
| WCT reciprocal confinement, scale–winding map | formula yes; pair, β, n no | not testable as it stands |
| Exchange, clumped lines | – | nulls, used throughout |

**A prediction with conventional inputs is not a success of WCT**, even if it is written as k = 2πn/|β ln q|. That formula holds for every pair of numbers.
