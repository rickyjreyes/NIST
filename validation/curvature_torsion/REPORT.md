# Do curvature and torsion of electron orbits set the recurrence frequency of atomic spectra? Result

> **Reading note, 25 December 2026.** The operator is the author's. That electron orbits are its curves, and that all atoms share or keep a frequency, are assumptions of this study. Their failure does not touch the operator or its scaling laws. See [`RESEARCH_SCOPE.md`](../../RESEARCH_SCOPE.md). Numbers are unchanged.

**No.** We calculated the curvature and the torsion of the electron orbits of 4,278 atoms and ions, put them into the operator

    H = −d²/ds² + (2/3)(κ² + τ²),     E₀ = ħc √λ,     k = 4π n / |ln(λ₂/λ₁)|

and compared the result with the NIST line lists. Nothing was fitted and no integer was chosen. The predicted k agrees with the measured one as often as the prediction for some other ion does.

Two things did work, and both have a plain reason:

* **The order of the lines.** The geometric gap says for 72% of all pairs of transition arrays which one has the higher energy (643 lists; guessing gives 50%). The plain size of the same orbit does better, 91%, and Hartree-Fock theory better still, 96%. So this is a success of the orbit, not of its curvature.
* **Neutral atoms.** There the geometry reaches 86%, more than the size (73%) and nearly as much as Hartree-Fock (89%). An orbit that dives into the core is bent sharply there, and it is bound tightly. A test on new data confirmed this only in part (section 9).

The frozen test on 420 lists that nobody had opened: **one of 16 endpoints passed, the comparison with guessing.** k, whole curves and additional information all failed.

| Question | Answer | Section |
|---|---|---|
| Can curvature and torsion be calculated for an atom? | Yes, from the current, from the orbit and from the density. They give different values | 2 |
| Does the operator give hydrogen? | No. The gap of 1s is 4,233 eV instead of 13.6 eV, and 2s and 2p are 425 eV apart instead of 0.000004 eV | 3 |
| Are the energies of other ions right? | No. 296 times too large for neutral atoms, and the error changes with the charge | 4 |
| Does the geometry put the lines in the right order? | Better than guessing (0.73 against 0.50), worse than the plain size of the same orbit (0.90) and Hartree-Fock (0.97) | 5 |
| Does it predict k? | No. Within 10% for 9% of the lists, by chance 10%. Hartree-Fock: 31% against 10% | 6 |
| Does it predict whole curves, phase and harmonics? | No | 7 |
| Does it add anything to atomic theory? | For ions no. For neutral atoms a little on the earlier lists; not established | 8 |
| Did the frozen tests on new data change this? | No. On the unopened lists 1 of 16 endpoints passed: the order of the arrays is better than guessing. On new levels of neutral atoms 1 of 4 passed, and three atoms carry most of that gain | 9 |
| Which choices are open in the theory? | The curve, the weight 2/3 (it is 1/4 for spin ½), the closing of the orbit, the state of a level. Each moves k by more than its measured uncertainty | 11 |

*k* is the frequency of the wave in ln E. An *array* is the group of all lines between two electron configurations. *By chance* means that predictions are exchanged between ions, or energies between the arrays of an ion.

The derivation is in [`MANUSCRIPT.md`](MANUSCRIPT.md) ([PDF](MANUSCRIPT.pdf)), the rules of the test in [`PROTOCOL.md`](PROTOCOL.md). Sections 3 to 8 use lists that had been analysed before: they are **exploratory**. Section 9 has the two **confirmatory** tests.

## 1. What was known

| Earlier result | Status |
|---|---|
| One frequency 4π/ln(3/2) = 30.99 for all atoms | failed (p = 0.29) |
| A stable frequency of its own for every atom | failed (p = 0.33 beyond 50,000 per cm) |
| Fe II, k = 31.33 | not significant (p = 0.055 in 20 million simulations) |
| k is the interference frequency of the transition arrays | holds; predicted in advance for 335 lists |
| 2–3–6 geometry | exact algebra, but its own repository states that no physical dilation follows from it |

The operator does not give 30.99 either. On a circle its first two eigenvalues have the ratio 5/2, and k = 13.71. All tables and the three theorems of the new manuscript that we use were checked and are right.

## 2. Curvature and torsion of an electron

| Object | κ | τ | Remarks |
|---|---|---|---|
| Lines of the probability current, definite m | 1/(r sin θ), circles | 0 | closed shells have no current; nodes add no curvature; for m = 0 the density average of κ² diverges, the average over the current does not |
| Classical orbit of the level (n, l) — **primary version** | L U′/(r p³) | 0; spin-orbit coupling adds τ²/κ² of at most 1.4% | the same for all m, no singularity, closes only in hydrogen |
| Circle of radius ⟨r⟩ | 1/⟨r⟩ | 0 | crude |
| Density-weighted curvature | ⟨1/r⟩ | 0 | in hydrogen this is Z/n², the Coulomb energy divided by Z |

States of the same energy have different curvatures. For orbits of hydrogen with the same n the gap varies by a factor of up to 1.92 with the shape, although the energy is the same.

![Shape](figures/fig1_shape.png)

![Orbits](figures/fig2_orbits.png)

## 3. Hydrogen

| | geometry, orbit | geometry, ⟨1/r⟩ | measured |
|---|---|---|---|
| binding energy of 1s | 4,233 eV | 3,045 eV | 13.6 eV |
| 2s and 2p apart by | 425 eV | 0 | 0.000004 eV |
| Lyman β / Lyman α | 1.122 | 1.185 | 1.185 |
| k of these two lines | 54.74 | 36.98 | 36.98 |

⟨1/r⟩ gives all ratios of hydrogen exactly. That is the virial theorem, not a new law: the potential energy is twice the total energy. In atoms with more electrons it is no longer exact (section 5).

The equation ratio of gaps = ratio of lines does not hold. A line carries the **difference** of two energies. We therefore formed the energy of every array from differences and put them into the interference law of the earlier study.

## 4. Size of the energies

![Absolute energies](figures/fig3_absolute.png)

The needed factor grows as (charge + 1)<sup>1.03</sup>. This is the strength of the force, and no length contains it. With the charge put in by hand the size of the orbit alone gives the ionization energies with a typical error of 4.5%, the curvature operator with 10.7%.

## 5. Order of the array energies

![Order](figures/fig4_order.png)

0.728 of the pairs are in the right order with the primary version, 0.500 by chance, 0.896 with the size of the same orbit, 0.874 with ⟨1/r⟩, 0.965 with Hartree-Fock (439 lists). None of the 32 versions beats the size. The weight of κ² shows why. The smaller the weight, the more the gap depends on the shape of the orbit, and the worse the order: 0.59 at 1/4, 0.66 at 1/2, 0.73 at 2/3, 0.90 at 1. The energy depends mostly on the size, in hydrogen on nothing else.

A pair counts with the product of its two numbers of lines, and pairs closer than 5% in energy are left out. If every pair counts once, the numbers are 0.746 (geometry), 0.891 (size) and 0.961 (Hartree-Fock). `check.py`, a second program without the code of these tests, repeats the values above.

![By charge](figures/fig14_charge.png)

The average hides a contrast. In neutral atoms the geometry is far better than the size of the orbit (86% against 73%, p = 0.0001). From charge 2 on it is far worse. The reason is plain: in a neutral atom an electron with small l dives into the core, sees much more charge there, and is bound more tightly than one with large l. Its orbit is bent sharply in the core, so its gap is larger too. In a highly charged ion the energy hardly depends on l, and the same term is an error.

## 6. k for every spectrum

![Errors](figures/fig12_errors.png)

![Elements](figures/fig13_elements.png)

| Rule | lists | within 10% | by chance | p |
|---|---|---|---|---|
| two modes of the outermost orbit (R1) | 580 | 5.9% | 8.0% | 0.99 |
| two orbitals (R2) | 580 | 4.5% | 3.7% | 0.18 |
| all arrays, geometric energies (R4) | 442 | 8.6% | 10.1% | 0.88 |
| all arrays, size of the orbit | 442 | 22.2% | 10.2% | 0.0002 |
| all arrays, Hartree-Fock | 442 | 31.2% | 10.4% | 0.0002 |

⟨1/r⟩ does better than chance here (19.5% against 9.9%, p = 0.0002), like the size. In the frozen test neither of them does (section 9).

R1 and R2 need nothing from a list: 255 spectra of the survey and 325 later ones. Every ion is in [`spectra.csv`](spectra.csv), every element in [`elements.csv`](elements.csv), and the prediction for all 4,278 ions in [`ions.csv`](ions.csv).

![Measured and predicted k](figures/fig5_k.png)

## 7. Whole curves: frequency, amplitude, phase, harmonics, uncertainty

| | geometry | the same, energies exchanged | Hartree-Fock | the same, energies exchanged |
|---|---|---|---|---|
| Curve D(k), survey | 0.147 | 0.144 (p = 0.37) | 0.309 | 0.228 (p = 0.001) |
| Curve D(k), later lists | 0.121 | 0.132 (p = 0.94) | 0.507 | 0.353 (p = 0.001) |
| Density of lines with its phase, survey | 0.242 | 0.244 (p = 0.86) | 0.350 | 0.299 (p = 0.010) |
| Density of lines with its phase, later | 0.277 | 0.276 (p = 0.31) | 0.499 | 0.421 (p = 0.010) |
| Curve at 2k, rank correlation, survey / later | 0.10 / −0.06 | 0 | 0.37 / 0.47 | 0 |
| Amplitude, rank correlation, survey / later | 0.58 / 0.42 | | 0.67 / 0.83 | |
| Phase of the wave, mean cosine of the error, survey / later | no prediction: scale unknown | | 0.24 / 0.65 | 0 |
| Predicted k inside the 68% interval of the measured k | 1.5% | 1.4% | 5.5% | 1.4% |

![Exchange](figures/fig6_exchange.png)

![Examples](figures/fig9_examples.png)

The amplitude follows from the number and the widths of the arrays, which every theory here shares.

**Why it fails.** k is lost as soon as the error of ln(E₂/E₁) exceeds about 0.03. The typical error of the geometry is 0.54, of Hartree-Fock 0.054, and for highly charged ions less.

![Accuracy](figures/fig7_accuracy.png)

## 8. Does it add anything to atomic theory?

| Known already | Added | explained variance before | after | p |
|---|---|---|---|---|
| Hartree-Fock | geometry | 0.9244 | 0.9244 | 0.42 |
| Hartree-Fock and size of the orbit | geometry | 0.9291 | 0.9295 | 0.072 (32 versions) |

The primary version adds nothing. Of the other 31 versions some added a little on the earlier lists. The best one beside Hartree-Fock (⟨1/r⟩, all electrons) gained 0.0040 of the variance, but the plain size gains 0.0047: two estimates are better than one. One version (primary curve, all electrons) added 0.0011 to all five conventional estimates together (p = 0.032 after correction). On the unopened lists both gains were gone (E8, E9), although that test is weak for such small effects.

**Neutral atoms are different.** There the primary version adds to everything we could put against it:

| Known already | explained variance before | with the geometry | gain, 95% interval | p |
|---|---|---|---|---|
| Hartree-Fock | 0.853 | 0.881 | +0.0278, 0.0108 to 0.0547 | 0.001 |
| all five conventional estimates | 0.884 | 0.893 | +0.0091, 0.0029 to 0.0175 | 0.001 |
| the same, mean of the calculated lines, correlation, core polarization | 0.908 | 0.914 | +0.0053, 0.0022 to 0.0095 | 0.001 |
| the same and the type of the electron | 0.914 | 0.917 | +0.0025, 0.0002 to 0.0055 | 0.001 |

The gain shrinks with every piece of known physics that is added. This group was singled out after a figure had shown it, so it needed its own frozen test.

## 9. Two frozen tests on data nobody had opened

### Line lists

We took all lists of 1 to 59 lines except separate isotopes, ions without a known ground state, elements and ions of which this repository already held lines, the ions of 108 older frozen predictions, and Re II (see below): 420 lists with 9,056 lines. 211 of them could be predicted. The other 209 have no names of configurations, names for less than half of the lines, or a single array. 204 lists with 1,244 arrays enter the test of the energies, and 87 lists that are long and wide enough for a scan enter the tests of k and of the curves.

The order of the steps was: freeze the rule and commit it; download; read only the names of the configurations and the number of lines per array; commit the predictions; read the positions; evaluate once.

| | Claim | result | to beat | p | corrected p | passed |
|---|---|---|---|---|---|---|
| E1 | geometry orders the arrays better than chance | 0.714 | 0.501 | 0.0005 | 0.008 | **yes** |
| E2 | ... better than the size of the same orbit | 0.714 | 0.941 | 1.00 | 1.00 | **no** |
| E3 | geometry improves Hartree-Fock | 0.8210 | 0.8228 | 0.50 | 1.00 | **no** |
| E4 | geometry improves Hartree-Fock with the size | 0.8212 | 0.8244 | 0.50 | 1.00 | **no** |
| E5 | curve of the geometry matches better than with exchanged energies | 0.117 | 0.098 | 0.019 | 0.28 | **no** |
| E6 | k of the geometry (R4) within 10% more often than with exchanged energies | 0.149 | 0.130 | 0.23 | 1.00 | **no** |
| E7 | best version orders the arrays better than the size | 0.909 | 0.941 | 0.97 | 1.00 | **no** |
| E8 | best version improves Hartree-Fock | 0.8148 | 0.8228 | 1.00 | 1.00 | **no** |
| E9 | best version improves Hartree-Fock with the size, and all five conventional estimates (larger p) | 0.8215 | 0.8244 | 0.50 | 1.00 | **no** |
| E10 | best version improves the prediction of k by Hartree-Fock (log gain per list) | +0.352 | +0.436 | 0.95 | 1.00 | **no** |
| E11 | curve of the best version (⟨1/r⟩) matches better than with exchanged energies | 0.127 | 0.130 | 0.60 | 1.00 | **no** |
| E12 | k of the best version (⟨1/r⟩) within 10% more often than with exchanged energies | 0.115 | 0.113 | 0.55 | 1.00 | **no** |
| E13 | curve of the best version (⟨1/r⟩) matches better than the curve of the size | 0.127 | 0.141 | 0.71 | 1.00 | **no** |
| E14 | curve of the wave on the orbit, all electrons, matches better than with exchanged energies | 0.106 | 0.108 | 0.59 | 1.00 | **no** |
| E15 | k from two modes of one orbit (R1) within 10% more often than for exchanged ions | 0.057 | 0.065 | 0.69 | 1.00 | **no** |
| E16 | k from two orbitals (R2) within 10% more often than for exchanged ions | 0.034 | 0.056 | 0.90 | 1.00 | **no** |
| C1 | control: Hartree-Fock orders the arrays better than the size | 0.945 | 0.941 | 0.36 | | no |
| C2 | control: curve of Hartree-Fock matches better than with exchanged energies | 0.373 | 0.257 | 0.0005 | | yes |
| C3 | control: k of Hartree-Fock within 10% more often than with exchanged energies | 0.391 | 0.271 | 0.0005 | | yes |
| C4 | control: curve of the measured mean energies matches better than with exchanged energies | 0.443 | 0.281 | 0.0005 | | yes |
| C5 | control: curve of the size matches better than with exchanged energies | 0.141 | 0.144 | 0.63 | | no |
| C6 | control: size improves Hartree-Fock | 0.8244 | 0.8228 | 0.49 | | no |
| C7 | control: geometry improves the size | 0.7597 | 0.7744 | 0.50 | | no |
| C8 | control: Hartree-Fock predicts k better than the k of other lists do (log gain per list) | +0.436 | +0.000 | 0.008 | | yes |

![Frozen test](figures/fig11_frozen.png)

**One endpoint of 16 passes, E1.** The geometric gap puts 71% of the pairs of arrays in the right order, as on the earlier lists (73%). By the reading fixed before the test this means: the gap follows the binding energy, as every length of an orbit does. The size of the same orbit reaches 94% (E2).

**k is not predicted.** It is within 10% for 6% of the lists with two modes of one orbit (exchanged ions: 7%), for 3% with two orbitals (6%), and for 15% with geometric energies of the arrays (exchanged energies: 13%).

**The leads from the earlier lists did not repeat.** Curves and k from ⟨1/r⟩ are at the level of chance now (E11, E12). The small gains beside Hartree-Fock (E8, E9, E10) have turned into small losses. The curve of the primary version comes closest (E5, p = 0.019 before correction, 0.28 after); on the earlier lists it was at chance.

**What the test could see.** On the same 87 lists Hartree-Fock passes with its curve (0.37 against 0.26) and its k (39% within 10% against 27%). So these lists do recognize a theory of that quality. Weaker effects they do not show: the curve of the size (C5) passed on the earlier lists and fails here, and C1, C6 and C7 fail as well. A calculation made before the evaluation (`power.py`) says that gains as small as the earlier ones would give p < 0.05 for E3, E4, E8 and E9 in only 6 to 22% of the cases. The failure of these four endpoints says little. The failure of those on order, curves and k says more.

By charge (after the fact, chart in section 5) the geometry gives 39% for charges 4 to 8 (21 lists), which is worse than guessing, and 75% from charge 9 on (178 lists).

### Energy levels of neutral atoms

NIST also has tables of energy levels. From them we formed the energies of 1,973 arrays of 52 neutral atoms. At least one configuration of each array occurs in no line list used before. Same order of steps.

| | Claim | result | to beat | p | corrected p | passed |
|---|---|---|---|---|---|---|
| N1 | geometry orders the arrays better than the size of the same orbit | 0.897 | 0.838 | 0.025 | 0.075 | **no** |
| N2 | geometry improves Hartree-Fock with the size | 0.9230 | 0.9230 | 0.51 | 0.51 | **no** |
| N3 | geometry improves everything conventional, with correlation and core polarization | 0.9330 | 0.9261 | 0.065 | 0.13 | **no** |
| N4 | geometry improves the same with the type of the electron | 0.9305 | 0.9224 | 0.002 | 0.009 | **yes** |
| NC1 | control: Hartree-Fock orders the arrays better than the size | 0.928 | 0.838 | 0.0003 | | yes |
| NC2 | control: geometry orders the arrays better than chance | 0.897 | 0.500 | 0.0005 | | yes |
| NC3 | control: size improves Hartree-Fock | 0.9230 | 0.9123 | 0.075 | | no |
| NC4 | control: the other conventional estimates improve Hartree-Fock with the size | 0.9261 | 0.9230 | 0.30 | | no |

![Levels](figures/fig15_levels.png)

One of four endpoints passes. The protocol had asked for N3 and N4 together. After the fact: cobalt, platinum and nickel carry most of the gain of N4. In these atoms a d electron changes its shell, and Hartree-Fock theory is known to fail there. Without them the gain of N3 is 0.0001 instead of 0.0069, that of N4 0.0026 instead of 0.0080. The lead of the geometry over the size (N1) comes from atoms with few arrays; in the 42 atoms with seven arrays or more the size is slightly ahead. So the finding for neutral atoms is a lead, not a result.

### What went wrong on the way

* The rule was frozen three times. After the first freeze a check of hydrogen showed an error in the formula of the current loops. After the second a figure showed the good result for neutral atoms, and a test for it was added. The downloads were stopped after 5 and 51 lists, and these were deleted unopened.
* Nine wavelengths of Re II appeared on the screen while a download fault was being searched for. Re II was removed from the test.
* No endpoint uses the loops or Re II. The details are in `PROTOCOL.md`, B5.

## 10. What k depends on

![Sequences](figures/fig8_sequences.png)

* **Charge of the ion.** Along an isoelectronic sequence the energies between shells grow faster than those within a shell. The ratio of two such arrays grows with slope 0.65 in ln(charge + 1). Hartree-Fock gives 0.69, the geometry 0.31.
* **Configuration.** It decides which arrays exist. This is the largest effect, and it is not geometric.
* **Curvature, torsion, density, shape and size of the outermost orbit.** k follows the number of arrays (ρ = 0.38), the nuclear charge (−0.24) and the number of electrons (−0.23), all weakly. Of the geometric properties one passes the correction for 69 tests: the number of turns that the orbit makes per radial period (ρ = −0.21, corrected p = 0.04). With the number of lines and the length of the list held fixed, nothing geometric is left; only the number of arrays is (ρ = 0.29, corrected p = 0.005). A power law k = k₀xᵖ in the number of electrons improves the prediction for other elements by 14 nats over all lists, the best geometric property by 8. Curvature in its four forms (|ρ| up to 0.08), torsion (ρ = −0.13, p = 0.05 before correction) and the density of confinement (ρ = 0.04) do not set k. Seven geometric properties go with the amplitude (|ρ| up to 0.35), about as closely as the number of electrons does (0.37), and none of these links survives the same control. The phase follows nothing.
* **Scale.** A pure enlargement of the orbits changes nothing in k. Atomic theory says the same, so this property does not decide between the two.

## 11. How much hangs on the assumptions

![Assumptions](figures/fig10_assumptions.png)

The weight of κ² is 2/3 only for a vector field that turns with the frame. For a spin ½ locked to the frame it is 1/4, for a free spin 0. The second eigenvalue depends on the number of rounds after which the orbit is closed: for one ellipse k is 27, 59, 121 after one, two and three rounds.

Among all rules, versions and n = 1 to 5 there are 400 predictions per list. The best one is within 3% of the measured k in 99% of the lists, and with the predictions of another ion in 97%. Free choice finds agreement everywhere. It proves nothing.

## 12. Limits

* The orbits are semiclassical and lie in the field of a Hartree-Fock atom. They give the measured ionization energies within 1.9%.
* The names and numbers of lines of the arrays come from the lists. The rules R1 and R2 do without them.
* Both frozen tests see large effects only. Some controls with conventional theory failed as well.
* The conventional side is Hartree-Fock theory with simple estimates of correlation and polarization. For neutral atoms a better theory should be the next opponent.
* Many lists of highly charged ions contain calculated wavelengths. With observed wavelengths only, the order of the arrays is 0.70 (geometry), 0.86 (size), 0.95 (Hartree-Fock).
* The verdict is about the operator with these curves, modes and energy maps in atoms. It says nothing about other uses of the operator.

## 13. Files

| File | Content |
|---|---|
| `PROTOCOL.md` | definitions and tests: part A before any comparison, parts B and C before the new data |
| `geometry.py`, `exact.py` | orbits, currents, torsion, operator; exact cases |
| `ions.py`, `ions.csv` | geometry and k of every ion, H to U |
| `gaps.py`, `arrays.py`, `arrays.csv.gz` | energies of all transition arrays in all versions |
| `observed.py`, `energies.py`, `compare.py`, `absolute.py`, `sequences.py`, `links.py`, `assumptions.py` | the tests, results in `results/` |
| `ion_table.py`, `spectra.csv`, `elements.csv` | every spectrum and every element |
| `corrections.py`, `corrections.csv.gz`, `neutral.py` | correlation and core polarization; neutral atoms against other charges |
| `unused.py`, `power.py`, `unused/` | the frozen test on unopened lists: lists, rule, raw data, predictions, power |
| `levels.py`, `levels/` | the frozen test on energy levels of neutral atoms |
| `after.py` | what is behind the two results, after the fact |
| `check.py` | second calculation of the main numbers without the code of the tests |
| `ct_figures.py`, `figures/` | charts as PNG and PDF |

To repeat everything (about one hour on four processors):

    python exact.py; python ions.py; python gaps.py 4; python observed.py 4; python arrays.py 4
    python absolute.py; python sequences.py; python energies.py; python compare.py 4
    python links.py; python ion_table.py; python assumptions.py; python corrections.py 4; python neutral.py 4
    python after.py; python check.py; python ct_figures.py

`python unused.py evaluate` and `python levels.py evaluate` repeat the frozen tests from the stored data.
