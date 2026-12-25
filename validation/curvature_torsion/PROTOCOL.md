# Curvature, torsion and atomic spectra: protocol

Part A was committed before any geometric number was compared with a wavelength. Part B is added, and committed, before the unused lists are opened. Later changes are listed in `REPORT.md`, not here.

Operator under test (manuscript of R. J. Reyes, "Scale-Invariant Spectral Geometry of Curvature-Torsion Confinement", 24 December 2026):

    H = -d2/ds2 + (2/3)(kappa^2 + tau^2),     E0_j = hbar c sqrt(lambda_j),     k_n = 4 pi n / |ln(lambda_2 / lambda_1)|

The manuscript leaves open which curve, which modes and which observable belong to a real system. Each of these choices is made here from atomic physics, before the comparison. No constant is fitted to k, no integer is chosen: n = 1 always.

# Part A: definitions, fixed before the comparison

## A1. Curves

Input: nuclear charge, electron number, configuration. The atom is the Hartree-Fock atom of `../scaling_law/atom.py` (unchanged).

| Name | Curve | kappa | tau |
|---|---|---|---|
| **orbit** (primary) | classical orbit of the level (n, l) in the field of the nucleus and the other electrons: angular momentum l + 1/2, radial action n - l - 1/2 | L U'/(r p^3) | 0; spin-orbit coupling adds a value that is computed, not assumed |
| loop | streamlines of the probability current of the electron, spin included, state m = l, averaged with the current | 1/(r sin theta) | 0 |
| ring | one circle of radius <r> | 1/<r> | 0 |

Why the orbit is primary: it is the only one of the three that belongs to the level itself. It is the same for every m, it exists for s electrons, its curvature is positive everywhere, and its energy can be checked against Hartree-Fock. The loops depend on the quantization axis and on m, although the energy does not.

## A2. Modes and boundary conditions

* **ground** (primary): lowest periodic eigenvalue over one radial period. It does not depend on whether the orbit closes (proof in `MANUSCRIPT.md`).
* wave: the winding that the electron itself has. Loop and ring: l. Orbit: expectation value of H in the electron's own de Broglie wave, <p^2> + (2/3)<kappa^2>.

Weights of the frame: 2/3 (equal weights) is primary. 1/4 (spin 1/2 locked to the frame), 1/3, 1/2 and 1 are sensitivity checks.

## A3. From eigenvalue to energy

* **rest** (primary): hbar c sqrt(lambda), as in the manuscript.
* electron: hbar^2 lambda / 2m, the limit of the same Klein-Gordon relation for a field that already has the mass of the electron.

A photon carries the **difference** of two level energies. Two ways to form a level energy:

* **active** (primary): only the electron that jumps. E = |gap(orbital it leaves, in the lower configuration) - gap(orbital it enters, in the upper configuration)|.
* all: sum over all electrons of both configurations, then the difference.

One scale per ion is free wherever only ratios are compared; k does not depend on it. The absolute scale is tested apart (test 5).

That makes 3 curves x 2 modes x 2 maps = 12 versions, times 2 readings. **Primary: orbit, ground, rest, active, weight 2/3.** All others are reported and corrected for their number (Holm).

## A4. Rules for k

| Rule | k | Uses from the list |
|---|---|---|
| **R1** two modes of one curve (as the manuscript does for knots and proteins) | 4 pi / ln(lambda_1/lambda_0) on the orbit of the outermost electron of the ground state | nothing |
| **R2** two orbitals | 4 pi / abs ln(lambda_b/lambda_a), a and b = the orbitals between which the electron jumps in the array with most lines | names |
| **R3** two arrays | 2 pi / abs ln(E_2/E_1), photon energies of the two arrays with most lines | names, line counts |
| **R4** all arrays | highest peak of the interference law of `../scaling_law` with geometric energies, all else equal | names, line counts |

R2 without the list (nothing used): a = outermost occupied orbital, b = lowest orbital that a photon can reach from it.

## A5. Controls: the same rules, no curvature

Hartree-Fock total energies; Hartree-Fock eigenvalues; energy of the same classical orbit; size of the same orbit (1/a); Slater's rules; hydrogen formula with the charge of the ion; measured mean energies of the arrays (a description, the best that any set of array energies can do).

The size of the orbit is the decisive control. By the virial theorem every length of an orbit follows its binding energy to some extent. Curvature is supported only where it does better than the plain size of the same orbit.

## A6. Tests on existing data

Data: survey (255 spectra) and the 335 later lists, wherever the names of the configurations cover half of the list. Both sets have been analysed before, so this part is development, not confirmation.

1. **k itself.** Share of spectra with abs ln(k_predicted/k_observed) below 0.03 and 0.10 against predictions exchanged between spectra (20,000 times); the same for multiples n k_1 taken together; gain in nats with the machinery of `../scaling_law/candidates.py` (leave one element out, leave one isoelectronic sequence out, twins without waves, null draws).
2. **Energies of the arrays.** Within every ion: order of the arrays (share of pairs in the right order, 0.5 by chance) and error of ln(E_2/E_1). Null: predictions exchanged between the arrays of the ion. This is the test that connects eigenvalues with transition energies.
3. **Whole curves.** Correlation of the observed curve D(k) with the predicted one against curves of other spectra; amplitude, phase, harmonics and uncertainty.
4. **Beyond atomic physics.** Does geometry improve the held-out prediction when Hartree-Fock is already in the model? And beyond the size of the orbit?
5. **Absolute scale.** Ionization energies of all ions against hbar c sqrt(lambda) and hbar^2 lambda / 2m; the factor that would be needed and how it depends on the charge.
6. **Exact cases.** Hydrogen: degeneracy, Lyman series, scale with Z.
7. **What k depends on.** Z, electron number, screening, charge, l, spin-orbit constant, number of arrays, kappa, tau, density. Holm correction.
8. **Sensitivity.** Weights, boundary conditions, potential, quantization rule, direction of the current, superpositions of degenerate states, scale.

## A7. What would count

* "Better than chance": test 2 or 3, primary version, p < 0.05 after Holm correction over the versions.
* "Curvature matters": better than the size of the same orbit, held out, p < 0.05.
* "New information": improves Hartree-Fock, held out, p < 0.05 after Holm correction.
* A version that is not primary and wins has to win again on the unused lists (Part B).
* Failures are reported in the same tables as successes.

## A8. What stays closed

Fe II beyond 50,000 per cm. The 108 frozen predictions in `../scaling_law/predictions/open.csv` and the lists of their ions. All verdicts of the earlier studies. The lists with fewer than 60 lines, until Part B is committed.

# Part B: the test on lists that nobody has opened

Added after the analysis of the existing data and committed before any of these lists was requested from NIST.

## B1. Data

All NIST lists with 1 to 59 lines, except separate isotopes, ions without a known ground state, the ions of the 108 frozen predictions in `../scaling_law/predictions/open.csv`, and elements or lists of which this repository already holds lines (Ti, Cr, Mn, Fe, Co, Ni; Nb II, Nd I, Pd I, Pd II, Sm I, Ta II). That leaves 421 lists with 9,112 lines: `unused/lists.csv`.

## B2. What is fixed

`unused/rule.json` holds the constants and the SHA-256 of all code. They come from the 439 lists analysed before. Constants enter only in the regressions (E3, E4), where conventional theory has them too. The geometric energies have none.

* Primary version: **orbit, ground, rest, active, weight 2/3**, as in Part A.
* Best earlier versions: "ring ground electron" ordered the arrays best among the 24 versions, "orbit wave rest all" matched the curves best. They get their second chance here (A7).

Order of steps: commit the rule; download; read **only the names** of the configurations and the number of lines per array; commit the predictions; read the positions; evaluate once.

## B3. Endpoints

Arrays with at least one line, lists with at least two arrays. Curves and k: lists with at least 20 lines that span 0.3 in ln x. Null for arrays: energies exchanged between the arrays of an ion, the same exchange for the same arrays throughout an isoelectronic sequence. Differences between two predictions: signs flipped for whole sequences. p < 0.05, Holm correction over all endpoints except E7. E7 is the only positive lead that the earlier lists left, chosen on the survey, so it is one single test.

| | Claim | On the earlier lists |
|---|---|---|
| E1 | geometry orders the arrays better than chance | yes: 0.73 against 0.50 |
| E2 | ... better than the size of the same orbit | no: 0.73 against 0.90 |
| E3 | geometry improves Hartree-Fock | no: R2 changes by 0.00001 |
| E4 | geometry improves Hartree-Fock together with the size | open: 0.0005, p = 0.06 after correction |
| E5 | best earlier version orders the arrays better than the size | no: 0.84 against 0.90 |
| E6 | curve of the geometry matches better than with exchanged energies | no |
| E7 | curve of the best earlier version ("orbit wave rest all") matches better than with exchanged energies | open: 0.176 against 0.156 on the survey (best of 24, p = 0.02 after correction), 0.161 against 0.142 on the later lists (p = 0.004). Hartree-Fock: 0.31 against 0.23, 0.51 against 0.35 |
| E8 | k of the geometry (rule R4) within 10% more often than with exchanged energies | no |
| E9 | k from the two lowest modes of the outermost orbit (R1) within 10% more often than for exchanged ions | no |
| E10 | k from two orbitals of the ion (R2) within 10% more often than for exchanged ions | no |

Controls that should succeed, to show that the test can: Hartree-Fock orders better than the size; its curve beats exchanged energies; so does the curve from the measured means. If one of these three fails, the lists are too short for the endpoint beside it, and that endpoint says nothing.

Reported without a verdict: the version of E7 without its curvature term ("momentum of the orbit all"); all other versions; the arrays with an observed wavelength only.

## B4. Reading of the result

* The formulation explains spectral structure beyond atomic physics only if E3 or E4 passes.
* Curvature, rather than size, is supported only if E2 or E5 passes.
* E1 alone means: the geometric gap follows the binding energy roughly, because every length of an orbit does.
* k is predicted only if one of E8 to E10 passes. E6 or E7 alone means: a weak trace of the energies in the shape of the curve, to be compared with the trace that Hartree-Fock leaves.
