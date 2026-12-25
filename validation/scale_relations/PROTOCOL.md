# How the scale of one system follows from the scale of another: protocol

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
