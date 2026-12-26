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

Added after the analysis of the existing data and committed before any of these lists was read. The rule was frozen three times; B5 says why.

## B1. Data

All NIST lists with 1 to 59 lines, except separate isotopes, ions without a known ground state, the ions of the 108 frozen predictions in `../scaling_law/predictions/open.csv`, and elements or lists of which this repository already holds lines (Ti, Cr, Mn, Fe, Co, Ni; Nb II, Nd I, Pd I, Pd II, Sm I, Ta II). Re II is left out as well (B5). That leaves 420 lists with 9,056 lines: `unused/lists.csv`.

## B2. What is fixed

`unused/rule.json` holds the constants and the SHA-256 of all code. They come from the 439 lists analysed before. Constants enter only where two predictions are combined (E3, E4, E8, E9, E10), and conventional theory has them there too. The geometric energies have none.

* Primary version: **orbit, ground, rest, active, weight 2/3**, as in Part A.
* Best earlier versions, one for every question, among all 32: "density ground electron" for the order of the arrays, "density ground rest" for curves and k, "density ground rest all" beside Hartree-Fock, "orbit ground rest all" beside Hartree-Fock and the size of the orbit. "orbit wave rest all" was the best version for curves at the first freeze. They get their second chance here (A7).

Order of steps: commit the rule; download; read **only the names** of the configurations and the number of lines per array; commit the predictions; read the positions; evaluate once.

## B3. Endpoints

Arrays with at least one line, lists with at least two arrays. Curves and k: lists with at least 20 lines that span 0.3 in ln x. Null for arrays: energies exchanged between the arrays of an ion, the same exchange for the same arrays throughout an isoelectronic sequence. Differences between two predictions: signs flipped for whole sequences. p < 0.05 with Holm correction over all 16 endpoints.

| | Claim | On the earlier lists |
|---|---|---|
| E1 | geometry (primary version) orders the arrays better than chance | yes: 0.728 against 0.500 |
| E2 | ... better than the size of the same orbit | no: 0.728 against 0.896 |
| E3 | geometry improves Hartree-Fock | no: explained variance +0.00001 |
| E4 | geometry improves Hartree-Fock together with the size | open: +0.0005, p = 0.08 after correction |
| E5 | curve of the geometry matches better than with exchanged energies | no: 0.147 against 0.144 (survey), 0.121 against 0.132 (later lists) |
| E6 | k of the geometry (rule R4) within 10% more often than with exchanged energies | no: 11% against 14%, 7% against 10% |
| E7 | best version orders the arrays better than the size | no: 0.887 against 0.896 |
| E8 | best version (density, <1/r>, all electrons) improves Hartree-Fock | yes: +0.0040, p = 0.03 after correction for 32 versions. The size of the orbit improves it more: +0.0047 |
| E9 | best version (primary curve, mode and map, all electrons) improves Hartree-Fock together with the size, **and** improves all five conventional estimates together (total energy and eigenvalue of Hartree-Fock, energy of the orbit, size of the orbit for the jumping electron and for all electrons). The larger of the two p-values counts | yes, by very little: +0.0013 (first part) and +0.0011 (second part), each p = 0.03 after correction for 32 versions. The 95% intervals touch zero |
| E10 | best version (density) improves the prediction of k by Hartree-Fock; weights of the two curves fixed on the earlier lists; log gain per list | yes, a little: +2.3 nats for all lists of the survey together, +4.1 for all later lists, p = 0.0025 each. The energy of the orbit, a conventional quantity, does it too: +1.1 and +3.3 |
| E11 | curve of the best version (density, <1/r>) matches better than with exchanged energies | yes: 0.183 against 0.167 (p = 0.005), 0.310 against 0.255 (p = 0.001) |
| E12 | k of the best version within 10% more often than with exchanged energies | no on the survey (14% against 15%), yes on the later lists (24% against 20%, p = 0.03) |
| E13 | curve of the best version matches better than the curve of the size | no: 0.179 against 0.200, 0.310 against 0.306 |
| E14 | curve of "orbit wave rest all" matches better than with exchanged energies | yes: 0.176 against 0.156 (p = 0.001), 0.161 against 0.142 (p = 0.004) |
| E15 | k from the two lowest modes of the outermost orbit (R1) within 10% more often than for exchanged ions | no |
| E16 | k from two orbitals of the ion (R2) within 10% more often than for exchanged ions | no |

For comparison, Hartree-Fock on the same lists: curves 0.309 against 0.228 and 0.507 against 0.353, k within 10% in 24% against 18% and 37% against 25%.

Controls, to show what the test can see: C1 Hartree-Fock orders better than the size; C2, C3 its curve and its k beat exchanged energies; C4 so does the curve from the measured means; C5 and the curve of the size; C6 the size improves Hartree-Fock; C7 geometry improves the size; C8 Hartree-Fock predicts k better than the frequencies of the other lists do. If a control fails, the lists are too short for the endpoint of the same kind, and that endpoint says nothing.

Reported without a verdict: all other versions; "momentum of the orbit all"; the arrays with an observed wavelength only; the order of the arrays by charge of the ion (only 10 of the 420 lists have charge 0 or 1, see Part C).

## B4. Reading of the result

* The formulation has information that conventional theory does not have only if E9 passes. E4 alone would be a hint, because its base is weaker. E3, E8 or E10 alone means that the average of two estimates is better than one. Conventional quantities do the same: the size of the orbit (C6) and its energy.
* Curvature, rather than size, is supported only if E2, E7 or E13 passes.
* E1, E11 or E12 alone means: the geometric gap follows the binding energy, as every length of an orbit does. For <1/r> this is the virial theorem.
* k is predicted only if one of E6, E12, E15, E16 passes. E12 has to be read next to C3.
* E5 or E14 alone means a weak trace of the energies in the shape of the curve.

## B5. Corrections between the freezes

The rule was first frozen on 25 December 2026 at 10:01 UTC (commit `5600510`), and the download began. A check of hydrogen then showed an error in the "loop" version. The Hartree-Fock program stores relativistic orbitals that are normalized without the small component, and the formula of the current was applied to them directly. For s electrons the gap came out too large, by 1% in hydrogen and by a factor of about 3 in 6s of platinum. The download was stopped after five lists. They were deleted unopened and requested again after the second freeze. Five changes were made, and all tables were calculated again:

1. The current uses the large and the small component. It now agrees with the exact Dirac result for 1s. This changes the eight loop versions and nothing else. No endpoint uses them.
2. A fourth curve, **density**: one circle with the density-weighted mean curvature <1/r> of the orbital, times the same weights, modes and maps as the others. Part A had left this reading out by mistake, although the task names it. It adds eight versions, so every correction for the number of versions now counts 32 instead of 24. The primary version stays.
3. Re II is left out. NIST sends this list without names of configurations, and the program took that for a failed download. While I looked for the failure I saw the first nine wavelengths of the list. A list without names cannot enter any endpoint, so no result depends on it.
4. Lists without names are now kept and counted instead of being requested again and again.
5. The endpoints were adapted to the new tables. The density version is the best of the 32 for curves and k, so it takes the place of "orbit wave rest all", which stays as E14. E8, E9, E10, E12 and E13 are new. The Holm correction now covers all endpoints; before, the test of the best curve stood outside it. In the comparison of the 32 versions every version now gets the same number of random draws (1,000); before, half of them had 300 and could not pass the correction. A control was added: the size of the orbit summed over all electrons.

**The second freeze** (25 December, 11:05 UTC, commit `723461b`) was withdrawn as well. While the download ran, a figure of the earlier lists showed that the primary version does well for neutral atoms. I stopped the download and deleted the 51 lists that had arrived. Nobody had opened them. The rule of Part B did not change. Part C was added, and with it the hash of this file.

# Part C: neutral atoms, tested on energy levels

Added on 25 December 2026, before any unopened list and any table of levels of a neutral atom was read.

## C1. What was seen on the earlier lists

Share of array pairs in the right order, by charge of the ion:

| Charge | lists | geometry, primary version | size of the orbit | energy of the orbit | Hartree-Fock |
|---|---|---|---|---|---|
| 0 | 57 | 0.862 | 0.728 | 0.816 | 0.888 |
| 1 | 50 | 0.835 | 0.781 | 0.903 | 0.946 |
| 2 and more | 332 | 0.688 | 0.942 | 0.974 | 0.982 |

For neutral atoms the primary version beats the size of the orbit (p = 0.0001), in the survey (43 lists) and in the later lists (14 lists) separately. It also improves conventional predictions of the energies. The gain in explained variance shrinks as more conventional physics is included, but it does not vanish: 0.028 on top of Hartree-Fock, 0.014 with the size, 0.009 with all five estimates, 0.005 with correlation and core polarization, 0.0025 with the type of the electron as well (p = 0.001 each). For charge 1 there is no gain. The predicted k and the curves of neutral atoms are no better than with exchanged energies.

This group was singled out after the fact, because a figure showed it. It needs a test on new data. The 420 unopened lists hold only 4 neutral atoms.

## C2. Data

NIST tables of energy levels for all neutral atoms. Used are levels that are marked as measured (no brackets, no "+x"), in configurations with n up to 11 and l up to 4, of which at least a quarter of the states is known; at most 60 configurations per atom, those with the lowest n first. Two configurations form an array if one electron changes its shell and its l by one. **At least one of the two configurations must occur in no line list used so far.** The energy of an array is the difference of the mean energies (weights 2J + 1) and has to be at least 1,500 per cm. Every array counts once.

## C3. What is fixed

`levels/rule.json`: constants fitted to the 57 neutral atoms analysed before, SHA-256 of the code. Order of steps: commit the rule; download; read only configurations, J and the marks; commit the predictions; read the energies; evaluate once.

## C4. Endpoints

p < 0.05 with Holm correction over the four. Null: signs flipped at random, atom by atom.

| | Claim, for neutral atoms | On the earlier lists |
|---|---|---|
| N1 | geometry (primary version) orders the arrays better than the size of the same orbit | yes |
| N2 | geometry improves Hartree-Fock together with the size | yes: +0.014 |
| N3 | geometry improves everything conventional together: total energy and eigenvalue of Hartree-Fock, energy and size of the orbit, correlation, core polarization | yes: +0.009 (+0.005 if the mean of the calculated lines joins them; it does not exist for arrays without lines) |
| N4 | geometry improves the same when the type of the electron (s, p, d, f, 1/n^2) is included | yes: +0.005 (+0.0025) |

Controls: NC1 Hartree-Fock orders better than the size; NC2 geometry orders better than chance; NC3 the size improves Hartree-Fock; NC4 the other conventional estimates improve Hartree-Fock with the size.

## C5. Reading of the result

* N1 alone: in neutral atoms the gap tells s, p and d electrons apart in the right direction. An orbit with small l dives into the core, is bent sharply there, and is bound more tightly. That is no new information.
* N3 and N4 together: the geometry knows something about neutral atoms that these conventional estimates do not know. It would not show that the operator is right. The next comparison would have to be a better conventional theory (mixing of configurations, coupled clusters).
* No endpoint passed: the lead belonged to the earlier lists.
