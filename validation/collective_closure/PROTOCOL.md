# Protocol: collective interference in atomic spectra and black hole masses

Written before the calculations of this folder. Part A uses data that earlier studies have looked at: **its results describe, they do not predict.** Part B holds the tests on data nobody here has opened. It is frozen and committed before those data are read. Corrections made after a run are marked as such.

## Kept from earlier work, not run again

- The mathematics of the curvature–torsion operator, its scaling laws, the relation of ratio, winding and frequency, and the obstruction that one fixed loop has no exact progression.
- One universal frequency (failed), one ratio and one integer per spectrum (failed: 4.1% against 3.1%), curvature–torsion energies as physical input (2 of 20 checks), ratios of ln q (failed), progressions of three and more equal steps (failed), secondary frequencies as constants, free integer searches (match foreign spectra as well as the own one).
- GWTC: k = 9.7, amplitude 0.38534801946867075, phase 1.0982350914698238; GWTC-5 3.184σ, GWTC-6 2.391σ, together 3.955σ under their protocols; the GWTC-7 test. CMS: background not identifiable (category C). CMS to LHCb with fixed frequency, phase and sign: failed. LHCb slope: a regression slope, not a frequency.
- Every frozen file of these studies stays as it is. Their predictions are evaluated only by their own rules.

## Part A. Examined data

**A1. The collective law.** For values x with weights w, ℓ = ln x and groups a with share w_a, mean μ_a and characteristic function φ_a of the deviations from the mean,

```math
S(k)=\sum_j w_j e^{ik\ell_j}=\sum_a w_a\,\varphi_a(k)\,e^{ik\mu_a},\qquad P(k)=|S(k)|^2(1-e^{-k^2Q^2/2})^2 .
```

Q is the width of the smooth background that is subtracted; the last factor removes the trivial maximum at k = 0. *Candidate frequency* of a list: the highest point of P for k with at least three cycles in the list (atoms: k ≤ 80, Q = 0.0863, the frozen scan). S is a Fourier sum; that it describes a list is an identity and no test of anything.

**A2. What makes the frequency.** For every list with named groups, at its own k: signed share of each group, between-group part of the power, coherence C = |ΣS_a|/Σ|S_a|, effective number of groups (Σ|S_a|)²/Σ|S_a|², whether k survives without any single group, whether k is one of the frequencies 2πn/|μ_a−μ_b| of the strongest pair. Same numbers for the same groups with their centres exchanged inside the ion (20 draws), each with its own best k.

**A3. Which property of the groups matters.** Calculated lines (Hartree–Fock, Slater–Condon; code of the scaling-law study). Steps: centres only; centres and widths; every group split into 2, 4 and 8 parts of equal numbers of lines, each with its own centre and width; all lines. Reported: how often the step gives the k of all calculated lines, and of the measured list (within 3%), and the match of the curves. The parts of a group stand for spin–orbit splitting and shape. With and without spin–orbit coupling and mixing of configurations: from the earlier study.

**A4. A loop as source.** The regular loop has λ_j = (2π/L)²(j² + 2/3). With E ∝ √λ its *collective* spectrum has no free number except the scale. Candidate templates, fixed now: circle; torus knots (2,3) and (3,2) on the torus with r/R = 1/√2 (computed numerically). Observables: the modes themselves (masses) and differences of modes (lines). Equal weights. The range of the list decides how many modes enter. Test: correlation of the template curve with the curves of the measured lists, against the same lists' null catalogues (Cox, 20 per list); Holm correction over templates and observables.

**A5. Black hole population.** Events: the cumulative GWTC-6 table of the GWTC repository (344 with p_astro ≥ 0.5; 173 training, 104 GWTC-5.0, 67 GWTC-6.0). Sensitivity: the public injection set of LVK (Zenodo 19500052), found at a false alarm rate below 1 per year. Remnants: published fits to numerical relativity for mass, spin and recoil. Questions:

1. *Ladder.* Generation g has mass m₀r^(g−1), r = 2η. Derive the frequency from all pairings (g, g′), not only equal ones. For which share of mixed pairs does the frequency stay at 2π/ln r?
2. *Simulation.* First generation from X-ray binaries (7.8 ± 1.2 solar masses; not from gravitational waves) alone and with a power-law part; pairing ∝ (m₂/m₁)^β; recoil against escape speed; chirp mass; sensitivity; measurement error. Grid: β = 0, 2, 5, 10; escape speed 50, 200, 500, 1000 km/s; share of repeated mergers as it comes out. Reported: k, amplitude, second harmonic of the detected distribution.
3. *Comparison.* All models are fitted to the 173 training events only and scored on the 104 and 67 later events by the log likelihood relative to the frozen smooth density: frozen wave; broken power law with two peaks (the LVK model); Gaussian mixture with the number of peaks chosen by training cross-validation; peaks at 8, 14, 26, 45 published in 2020; ladder with r = 1.9032; ladder with free r.
4. *Spin.* Black holes from mergers spin with about 0.69. The spread of χ_eff in the upper rungs bounds the share of repeated mergers.
5. *Calibration.* Highest peak and frozen score in 2,000 catalogues drawn from the two-peak model and from the mixture model.

**A6. Common structure.** For each of the domains NIST (807 lists), GWTC, CMS (four data sets, dimuon mass) and LHCb (bins of q²): density folded over the phase u = kℓ with the background divided out; harmonics r_m, ψ_m (m = 2 to 4); decay of the amplitude from cycle to cycle. Alignment of the fundamental is imposed and is not evidence. Comparison: likeness of the harmonics of GWTC (CMS, LHCb) with those of the NIST lists, against likeness with null lists. Templates: mean structure of the NIST lists added to the GWTC model as harmonics with fixed relative size, scored on GWTC-5 and GWTC-6; and the reverse.

**A7. Constants.** Only these, each with its reason, are compared with R_i = k_i/9.7: 2 and 3 (harmonics); 1/2 (x = λ instead of √λ); √2, √3, √(3/2), √6, 6 (norms of the 2–3–6 geometry); π (half turn); η = 0.95162 and 2η (merger). *Test 1:* share of lists with R or 1/R within 3% of a constant. *Test 2:* k_i close to whole multiples of a base frequency k₀: mean of cos(2πk_i/k₀) for k₀ = 9.7000, 9.7632, 9.0647 (= 2π/ln 2), 7.0134 (√6) and 30.9925/2 (3/2). Chance: the 20 Cox and 20 cluster catalogues of the earlier study, with the same number of lists. Holm correction over all constants and both tests. A constant that passes would still need the physical derivation; one that fails is recorded.

**A8. Classes.** Every result gets one of the nine labels of the task: mathematical identity; proven scaling property; numerical verification; retrospective correspondence; conventional explanation; independent physical prediction; prospective validation; evidence for a common mechanism; evidence only for WCT.
