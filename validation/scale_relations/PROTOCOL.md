# How the scale of one system follows from the scale of another: protocol

Scope: [`RESEARCH_SCOPE.md`](../../RESEARCH_SCOPE.md) (author's clarification of 25 December 2026).

Committed before any comparison of this study was calculated.

**Question.** Different systems have different k. Does k<sub>i,n</sub> = 2πn/|β<sub>i</sub> ln(λ<sub>i,2</sub>/λ<sub>i,1</sub>)| predict *how they differ*, and what stays the same? No target frequency is used, no common frequency is assumed.

## 1. The transformation

A system i has groups a with centres μ<sub>a</sub><sup>i</sup> in ln x. System j has the same groups (the same modes) at other centres. If the winding numbers n<sub>ab</sub> = k(μ<sub>a</sub> − μ<sub>b</sub>)/2π are kept, one pair gives

    k_j / k_i = ln q_i / ln q_j          (scale–winding relation written for two systems)

and several pairs, weighted with w_a w_b, give the least-squares value

    s = k_j / k_i = Σ_a w_a m_a^i m_a^j / Σ_a w_a (m_a^j)²,     m_a = μ_a − weighted mean.

Consequences: (T0) all centres shifted alike, a dilation: s = 1, k stays. (T1) otherwise k moves by s. (T2) the whole curve follows if every line of i is moved by μ_a^j − μ_a^i of its group. Nothing in this is fitted.

## 2. Part A: atoms, examined ions

**Systems.** Ions with the same number of electrons, whose groups correspond one to one. All ions with levels at NIST that earlier studies opened. The k of their line lists are known, so Part A is retrospective. The comparison itself has never been made.

**Same modes.** For a pair both level tables are cut to the same configurations, and for every configuration and J to the same number of levels, the lowest ones. All allowed lines between them, with the old rule for visible lines. Every ion j is paired with the nearest ion of lower Z, at most 8 away, that leaves at least 2 common groups, 20 lines and 0.3 in ln E in both.

**Centres.** *Calculated:* Hartree–Fock (`ln HF` of `../physical_closure/groups.csv.gz` or, for ions opened later, the same calculation). *Measured:* the centres of j itself. The second version uses the energies of j but not k; it tests the relation without the errors of the calculation and is close to an identity.

**Measured scale change.** s* = the stretch that makes the curve of i most similar to the curve of j, D_j(k) ~ D_i(k/s*), between 0.75 and 1.33. It does not depend on which of several peaks is highest.

**Endpoints,** Holm correction over all of them, chance by exchanging predictions between sequences (whole sequences where numbers allow, otherwise pairs), 20,000 times:

- A1. ln s* correlates with the calculated ln s.
- A2. The slope of ln s* on the calculated ln s is compatible with 1 and not with 0 (resampling of sequences).
- A3. T2 with calculated centres matches the curve of j better than the unchanged curve of i (T0). Sign flips by sequence.
- A4. k of T2 is within 3% of k_j more often than k_i is.
- A5. T2 matches better than the direct calculation of j without its neighbour. This asks whether the relation between two systems carries more than the conventional model of one.

Reported without verdict: the same with measured centres; k_i·s; the change of winding numbers.

**Reading.** A1 to A4 passed: the relation predicts how scales change where the systems are connected by a known transformation. The ratios then come from atomic theory; this does not single out WCT. A1 failed: it does not, even there.

## 3. Part B: molecules, not opened before

No molecule has been scanned in any study here. Isotopologues have the same potential and different masses. They are a clean case of one law at different scales.

**Transformation, derived.** In the semiclassical limit the levels of a diatomic molecule depend on v and J only through (v + ½)/√μ and J(J+1)/μ (μ: reduced mass). So the levels of isotopologue j are the level function of i at the quantum numbers v' + ½ = ρ(v + ½), J'(J'+1) = ρ²J(J+1), ρ = √(μ_i/μ_j). No constant is fitted.

The rule, the list of pairs and the predictions are committed (Part B of this file, added after Part A) before the target tables are downloaded.

## 4. Part C: between domains

For atoms, black holes, CMS and LHCb: which inputs of C2 are known independently, and is a transformation between two of them derived? Where one of ratio, β or n is taken from the same spectrum, no test is made and the entry is *open*. No constants are searched.

---

## Notes after Part A

*A1 and A2 failed:* one stretch s for the whole curve, with all pairs of groups weighted w<sub>a</sub>w<sub>b</sub>, does not describe how k changes (correlation 0.02, p = 0.34; with measured centres 0.09).

*Added after this result, on the same examined ions* (`sr_peak.py`): the rule above was derived carelessly. A stretch exists only if all separations change by the same factor. For one peak P'(k) = 0 the first-order shift is

    dk = − Σ_a (∂²P/∂k∂μ_a) dμ_a / P''   →   dk/k = − Σ W_ab Δ_ab dΔ_ab / Σ W_ab Δ_ab²,   W_ab = |S_a||S_b|,

when the pairs that carry the peak are in phase, kΔ_ab = 2πn_ab. This is the scale–winding relation with the winding numbers of *this* peak. The peak is followed in small steps. Control: the same shift with the opposite sign. This is a retrospective test and is reported as such.

---

## Part B: molecules. Frozen before any constant of a test molecule was downloaded

**Why molecules.** Two kinds of modes scale differently with the same quantity: vibration ω ~ μ<sup>−1/2</sup>, rotation B ~ μ<sup>−1</sup>. So a change of mass is not a dilation. It changes ln(ω/B) by a known amount, ½ ln(μ_j/μ_i), and k has to change with it. And if ω and B change by the same factor, k has to stay, however large the factor is.

**Relation tested.** All diatomic molecules in one form: E(v,N) = ω(v+½) − ωx(v+½)² + BN(N+1) − α(v+½)N(N+1) − DN²(N+1)². Divided by B this contains the dimensionless numbers ω/B, x, α/B, D/B only. k and the whole curve depend on nothing else: T0 for a common factor, and one curve P(k; ω/B, x, α/B, D/B) for all molecules. To leading order only ω/B is left.

**List of a molecule.** Levels v = 0 to 3, N = 0 to 10; lines with ΔN = ±1 and Δv = 0 to 3; same grid of k, same statistic as for the atoms. The lists are built from measured constants of the electronic ground state (Huber and Herzberg, NIST Chemistry WebBook); they are not lists of single observed lines, and the splitting by electron spin is left out, everywhere in the same way. ω, B and α are needed; if ωx or D is not given: x = 0 and D = 4B³/ω². Values in brackets are used as given and flagged. The first row of state X with the three numbers counts.

**Theory.** B3LYP/def2-TZVP energy along the bond, lower of two multiplicities, radial equation for the main isotopes (`sr_potential.py`). No spectroscopic number enters. 40 elements with H, O and F, and the 15 lightest of them with themselves; hydrides also with deuterium. (First planned with Cl, S and all 40 pairs of equal atoms as well. Shortened for computing time after 73 potentials, before any constant had been read. The first scan started at too long a bond: N₂, CaO, SrO, CsO and BaO were calculated again with a longer scan, also before.) CO, HCl and DCl were used to build the programs and are not evaluated. Molecules without a calculated minimum are left out.

**Predictions** (`predictions.npz`, `predictions.csv`), frozen by hash:

- *direct*: curve from the calculated levels.
- *one number*: curve of the rigid rotor and harmonic oscillator with the calculated ω/B and nothing else.
- *isotope*, formulas frozen, applied to the measured constants of the hydride: ω' = ρω, (ωx)' = ρ²ωx, B' = ρ²B, α' = ρ³α, D' = ρ⁴D, ρ = √(μ_H/μ_D). It uses no quantum chemistry and no number of the deuteride.
- *neighbour*: for molecule j the measured constants of the molecule i with the nearest calculated ln(ω/B) (not an isotopologue), each constant multiplied by the calculated ratio j/i. If αₑ, ωx or D of theory have different signs for i and j, the constant is copied.

**Endpoints,** Holm correction over all eight. Match and "k within 3%" as before. Chance for M3 to M6: predictions change places among the molecules, hydride and deuteride together, 20,000 times.

| | Statement |
|---|---|
| M1 | Hydride → deuteride: the *isotope* curve matches the deuteride better than the unchanged curve of the hydride (sign flips over pairs) |
| M2 | The same for k within 3% |
| M3 | *Direct* curves match better than exchanged ones |
| M4 | *Direct* k within 3%, more often than exchanged |
| M5 | *One number* curves match better than exchanged ones |
| M6 | *One number* k within 3%, more often than exchanged |
| M7 | A molecule's curve is more similar to that of the molecule nearest in calculated ω/B than to that of the molecule nearest in calculated ω (sign flips over molecules; cases where both are the same molecule or an isotopologue is chosen are skipped to the next) |
| M8 | *Neighbour* curves match better than *direct* ones: the relation between two molecules adds something to the theory of one |

M1 to M7 passed would mean: one relation explains the different k of these molecules, with ω/B as the governing number and invariance under a common factor. This is conventional molecular physics written as a scale relation. It would not show that a curvature–torsion operator is at work, and no such claim will be made.

**Not used.** The calculated line lists of ExoMol were considered. Only their index was opened. They are calculated from common potentials, so agreement between isotopologues would be partly built in.

**Class and source of every map** (added when `RESEARCH_SCOPE.md` arrived; still before any constant was read).

| Map | Class | Source | Valid for |
|---|---|---|---|
| Common factor: k stays | mathematical identity; WCT Theorem 2 is the case of a loop | author's manuscript, 24 December 2026 | any list |
| One-pair rule k<sub>j</sub>/k<sub>i</sub> = ln q<sub>i</sub>/ln q<sub>j</sub>, stretched over a whole curve (A1, A2) | exploratory restriction, introduced here, failed | this study | – |
| Shift of one peak | mathematical, first order | [`DERIVATION.md`](DERIVATION.md) | shifts below the distance of peaks |
| *isotope* | conventional mechanism: nuclei move in one potential that does not depend on their mass | J. L. Dunham, Phys. Rev. 41, 721 (1932); G. Herzberg, Spectra of Diatomic Molecules (1950) | small v and N |
| *direct*, *neighbour* | conventional mechanism, calculated | density functional theory | ground states with one minimum |
| *one number* ω/B | conventional mechanism, leading order | harmonic oscillator and rigid rotor | small v and N |
| WCT-specific deduction | **none available for molecules or atoms** | – | – |

Success is therefore evidence for the relation between scales as a description, with inputs from ordinary physics. It cannot be evidence for a new law. The nulls exchange molecules, so every molecule keeps the integer structure that all rotators share; only what is specific to a molecule counts.

**Power** (`sr_power.py`, simulated constants, before the data): in `results/power.json`.

---

## Notes after Part B

* Freeze pushed in `41e3e6b`, constants read in `3d60b3f`, evaluated once.
* The frozen reader dropped digits in small print and with them some powers of ten. `sr_read.py` replaces it, written before any k was calculated from the constants. The evaluation code is unchanged.
* Checks made after the result are in `sr_after.py` and marked as such in the report.
