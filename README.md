# NIST Atomic and Molecular Spectral Research

**Richard J. Reyes** · Independent Researcher · [ORCID 0009-0005-5975-8718](https://orcid.org/0009-0005-5975-8718)

## 1. Research overview

This repository documents the investigation of logarithmic spectral structure, predictive scaling and curvature–torsion confinement using the NIST Atomic Spectra Database (ASD), external atomic catalogues and molecular spectroscopic constants. It includes the original Fe II result, the full 255-spectrum survey, the subsequent 586-spectrum comparison, the expanded catalogue, blinded ion and molecule predictions, and the final significance reassessment in [PR #15](https://github.com/rickyjreyes/NIST/pull/15).

The program asks whether a common mathematical relation describes different characteristic scales, as developed in Reyes's scale–winding manuscript. It does not require a universal recurrence frequency or identical physical mechanisms between atoms, molecules and astrophysical systems. See [research scope](RESEARCH_SCOPE.md), [complete study inventory](validation/complete_results/COMPLETE_SPECTRAL_RESULTS_INVENTORY.md) and [cross-domain mechanism status](validation/complete_results/CROSS_DOMAIN_MECHANISM_STATUS.md).

## 2. Principal findings

- The original Fe II spectrum contains a reproducible dominant log-frequency near **31.32653**, corresponding to a multiplicative recurrence of **1.22210**, in the original 9,447-line window. The frozen independent-line null yields zero exceedances in 20 million trials. Clumped-line nulls and catalogue completeness limit its physical interpretation.
- The 255-spectrum survey identified statistical similarities among isoelectronic ions and relationships between line-group interference, wave strength and coherence. It did not validate one common frequency.
- Calculated transition arrays and collective line-group structure predict log-spectral curves in unseen atomic spectra. A single selected energy ratio is substantially less predictive.
- Two separate diatomic cohorts, 102 and 86 species with tabulated constants, test conventional rotational and vibrational scaling. The first passes seven of eight endpoints; the second supports calculated curves, peak frequencies and the vibration-to-rotation relation, but not every comparator.
- The proposed curvature–torsion operator assignments, single-pair rules and common cross-domain frequency assignments did not establish a WCT-specific advantage over conventional physics. These outcomes constrain the tested assignments, not all possible confinement models.

The [164-statement registry](validation/complete_results/registry.csv) records the precise hypotheses, nulls, acceptance criteria, effects, significance, power and verdicts, including the unsuccessful and inconclusive results.

## 3. Complete dataset coverage

The following counts are regenerated from archived catalogue holdings, acquisition lists, spectral scans, energy-level manifests and molecular prediction tables. They describe records or species, not independent statistical trials or globally unique physical transitions.

| Quantity | Verified count |
|---|---:|
| Elements with natural atomic line-list data | 110 |
| Distinct numerical charge values represented in archived line lists | 110 |
| Catalogue entries with lines, including 14 isotope-specific entries | 1,093 |
| Natural element-ion catalogue entries | 1,079 |
| Catalogue line records (all entries / natural entries) | 300,833 / 296,998 |
| Archived natural atomic line lists | 1,072 |
| Archived line records / usable within-list wavenumbers | 293,652 / 275,207 |
| Eligible spectra scanned in final comparison | 807 |
| Stable / unstable or ill-defined peaks | 268 / 539 |
| Elements in final 807-spectrum comparison | 98 |
| Usable lines in scanned spectra | 272,027 |
| Archived distinct energy-level tables / level records | 309 / 41,800 |
| Distinct natural element-ion keys across archived line and level tables | 1,211 |
| Catalogue level holdings (availability, not acquisition) | 6,036 tables / 120,306 records |
| Unique diatomic/isotopologue predictions | 338 |
| Unique molecules with complete measured constants | 188 |
| Frozen molecular predictions lacking complete constants | 150 |
| Pair comparisons, earlier / expanded | 171,405 / 325,221 |
| Historical stored p-value entries / final registered statements | 19,749 / 164 |

| Disjoint atomic line-list acquisition cohort | Lists | Raw records | Usable | Final scans |
|---|---:|---:|---:|---:|
| Original survey (94 previously examined, 161 new) | 255 | 246,789 | 230,219 | 254 |
| Later acquisitions | 335 | 36,124 | 34,566 | 333 |
| Previously unopened curvature–torsion cohort | 420 | 9,056 | 8,798 | 187 |
| Remaining acquired lists | 62 | 1,683 | 1,624 | 33 |
| **Total** | **1,072** | **293,652** | **275,207** | **807** |

Seven of the 1,079 natural line lists remain reserved; 265 acquired lists do not satisfy the final scanning criteria. Level tables for a reserved line-list species are not equivalent to opening its reserved line list. The separate Fe II regional line receipt contains 3,089 records and is not an energy-level table. Historical data windows are overlapping, including the original Fe II 9,447-line window and the expanded Fe II list.

[Coverage JSON](docs/research_inventory/coverage.json) · [Atomic dataset inventory](docs/research_inventory/atomic_datasets.csv) · [Molecular dataset inventory](docs/research_inventory/molecular_datasets.csv) · [Counting and simulation scope](docs/research_inventory/INVENTORY.md)

![Periodic table of the full survey](validation/full_survey/figures/fig6_periodic.png)

![Catalogue line counts, top 25](docs/research_inventory/line_counts.svg)

## 4. Mathematical framework

### Log-periodic structure

For positive wavenumber or energy x, the scanner fits a modulated density in the logarithmic coordinate:

```math
\ell=\ln x,\qquad \log\mu(\ell)=\log\mu_0(\ell)+c+a\cos(k\ell)+b\sin(k\ell).
```

Equivalently, the modulation is exponential in a cosine with amplitude and phase. The recurrence ratio is `R = exp(2π/k)`. The scan statistic is the maximum deviance improvement over the frozen grid; the simulated tail probability uses `(1 + exceedances)/(1 + trials)`. A peak and its recurrence are properties of the representation; a physically meaningful recurrence requires calibrated nulls and prediction.

### Collective energy-ratio and scale–winding relations

```math
P(k)=\left|\sum_j w_j e^{ik\ln x_j}\right|^2
=\sum_j w_j^2+2\sum_{i<j}w_iw_j\cos(k\ln(x_i/x_j)).
```

A pair of groups with negligible relative shape-phase offset has crests satisfying `k ln(q) = 2πn`, with `q = E₂/E₁`. The fundamental rule is `k = 2π/ln(q)`; the strongest peak of the measured collective spectrum need not be the fundamental. Multiplication of all positive x by a constant preserves P(k); a power map x → x^β maps k → k/β for positive β. These are mathematical identities, not by themselves a physical theory.

The confinement operator investigated in the scale–winding work is

```math
\mathcal H_\gamma=-\partial_s^2+\frac23(\kappa^2+\tau^2),\qquad
\lambda_j(a\gamma)=a^{-2}\lambda_j(\gamma).
```

For a positive observable proportional to λ^β with independently specified eigenmode labels and phase closure, the corresponding conditional rule is

```math
k_{i,n}=\frac{2\pi n}{|\beta_i\ln(\lambda_{i,2}/\lambda_{i,1})|}.
```

Dilation covariance is exact under the stated regularity and boundary assumptions. The identification of an atomic curve, mode pair, exponent β and winding n remains a physical hypothesis. The tested assignments did not outperform ordinary atomic quantities.

### Atomic and molecular scaling

The conventional atomic models use configuration-centroid energies, electron count, allowed transition arrays, Hartree–Fock and Slater–Condon structure, spin–orbit splitting and configuration mixing. Charge scaling is not uniform across all groups; the archived fitted exponents are approximately 1.05 within shells and 1.96 between shells. These are empirical descriptions within the fitted regime, not universal constants.

The diatomic level model used to construct transition arrays from spectroscopic constants is

```math
E(v,N)=\omega(v+\tfrac12)-\omega_x(v+\tfrac12)^2
+B N(N+1)-\alpha(v+\tfrac12)N(N+1)-D N^2(N+1)^2.
```

Dividing by B exposes the leading dimensionless ratio ω/B and anharmonic corrections. Under the stated Born–Oppenheimer mass approximation, with ρ = √(μ₁/μ₂), the constants scale as ω → ρω, B → ρ²B, ωx → ρ²ωx, α → ρ³α and D → ρ⁴D. The same log-spectral representation organizes these shifts; conventional molecular physics supplies the bond parameters.

For complete derivations, provenance and empirical status, see [observable mapping](validation/complete_results/OBSERVABLE_MAPPING_DERIVATION.md), [scale transformations](validation/scale_relations/DERIVATION.md) and [atomic scaling law](validation/scaling_law/REPORT.md).

## 5. Atomic spectral investigations

| Study | Main outcome | Evidence |
|---|---|---|
| Original Fe II, 9,447 lines | k = 31.32653 across 120/160/200 bins; original gate PASS | [Results](RESULTS.md) |
| Neighbour and expanded scans | Co II candidate near 30.2; no shared k | [Expanded](validation/expanded_spectra) |
| 79 spectra / 62 new | No individual spectrum meets frozen criteria | [Atomic signatures](validation/atomic_signatures/REPORT.md) |
| 32–94 spectra / 15 blind | No validated law assigning k from atomic properties | [Configuration selection](validation/configuration_selection/REPORT.md) |
| Six high-precision spectra | 20M simulations per species per null; no frozen discovery | [High precision](validation/high_precision/REPORT.md) |
| Full 255-spectrum survey | P4, P5, P5b pass; P1, P2, P3 fail | [Survey](validation/full_survey/REPORT.md) |
| 586 spectra, 94 elements | 171,405 pair comparisons | [Comparison](validation/high_precision/compare) |
| 102 and 164 previously unseen lists | Curve agreement 0.20 vs 0.06; 0.58 vs 0.08; the latter predicts k within 3% for 32% vs 4% | [Scaling law](validation/scaling_law/REPORT.md) |
| 420 lists and 52 neutral atoms | 1/16 and 1/4 original endpoints pass; conventional competitors limit interpretation | [Curvature–torsion](validation/curvature_torsion/REPORT.md) |
| Final 807-spectrum comparison | 325,221 pairs; 268 stable peaks; many depend on processing | [Physical closure](validation/physical_closure/REPORT.md) |
| 348 ion pairs | Uniform stretch fails; group-dependent shifts improve retrospective agreement | [Scale relations](validation/scale_relations/REPORT.md) |
| 74 + 14 blind ions | Collective models predict curves and frequencies; fixed-pair rule fails | [Physical](validation/physical_closure/REPORT.md), [Collective](validation/collective_closure/REPORT.md) |

| Frozen survey endpoint | Sample / effect | Raw p | Verdict |
|---|---|---:|---|
| P1 one k | 147 spectra, beats 63% of alternatives; 95% required | 0.29 | FAIL |
| P2 continuation past 50,000 cm⁻¹ | 35 spectra, none below 0.05 | 0.33 | FAIL |
| P3 excess above clumping | 148 spectra, 14 below 0.05 | 0.034 | FAIL at registered threshold |
| P4 isoelectronic similarity | 150 pairs, correlation 0.12 vs 0.05 | 0.0001 | PASS |
| P5 strength | 128 spectra, rank correlation 0.57 | 0.00005 | PASS |
| P5b coherence | 63 spectra, rank correlation 0.37 | 0.0015 | PASS |

![Detected log-frequency distribution](docs/research_inventory/frequency_counts.svg)

![Ion and element coverage in expanded study](validation/physical_closure/figures/fig3_periodic.png)

![Ion scaling and blind validation](validation/physical_closure/figures/fig9_blind.png)

![Blind prediction accuracy by charge](docs/research_inventory/blind_charge.svg)

The 164-list study masked wavelength/energy targets while using configuration labels; it is not described as a future catalogue release. The 74-ion test achieves 23% within 3% against 4.6% exchange chance but misses the 50% target; its one-ratio rule achieves 4.1% against 3.1%. Conventional all-line predictions across all 88 blind ions achieve about 30% against 4.1% exchange chance. Grouping and spin–orbit structure matter: the 74-ion hit rate falls from 23% to 11% without spin–orbit splitting and to 7% when groups are collapsed to points. These results are not uniquely WCT-derived.

### Curvature and torsion of electron orbits


[`validation/curvature_torsion/REPORT.md`](validation/curvature_torsion/REPORT.md) tests the operator
H = -d^2/ds^2 + (2/3)(kappa^2 + tau^2) with E = hbar c sqrt(lambda) and k = 4 pi n / |ln(lambda2/lambda1)|. Curvature and
torsion were calculated for the electron orbits of 4,278 atoms and ions. Nothing was fitted and no integer was chosen.

- **The tested electron-orbit mapping does not explain k.** The predicted k is within 10% for 9% of the lists; predictions for other ions do that in 10%.
  Hartree-Fock theory reaches 31%. Whole curves, phase and harmonics fail as well.
- **The tested electron-orbit mapping does not give the energies.** The gap is 296 times too large for neutral atoms, and 2s and 2p of hydrogen come out
  425 eV apart.
- **It does sort the lines.** 72% of the pairs of transition arrays are in the right order (guessing: 50%). The plain size of
  the same orbit gives 91%, Hartree-Fock 96%.
- **Frozen test on 420 NIST lists that nobody had opened:** one of 16 endpoints passed, the comparison with guessing.
- **Original lead, neutral atoms:** there the geometry sorts the lines nearly as well as Hartree-Fock and adds a little to it. A
  frozen test on new energy levels confirmed one endpoint of four, and three atoms (Co, Ni, Pt) carry most of the gain.

Paper-style account with the derivation: [`MANUSCRIPT.md`](validation/curvature_torsion/MANUSCRIPT.md)
([PDF](validation/curvature_torsion/MANUSCRIPT.pdf)).

The later PR #15 audit found that the neutral-atom improvement did not survive the global correction and dropped away against squared conventional quantities. See [final significance report](validation/complete_results/FREQUENTIST_SIGNIFICANCE_REPORT.md).

## 6. Molecular spectral investigations

- First cohort: 163 frozen predictions, 102 species with constants; M1–M7 pass, M8 fails.
- Later cohort: 177 new calculations attempted, 175 usable predictions plus 61 previously frozen candidates. Complete measured constants exist for 86 (84 new and two earlier predictions). The two unsuccessful calculations (KS and Cd₂) remain recorded; they are not silently excluded from coverage.
- Union: 338 unique predicted molecule/isotopologue keys, 188 with complete measured constants, 150 lacking constants. Isotopologues remain distinct; order-reversed chemical pairs are deduplicated.
- On the second cohort, V1 (curve), V2 (peak frequency) and V4 (ω/B) pass their frozen rules; V3 (improvement over a typical curve) fails, V5 (isotopes) remains open. W1–W5, covering the single-pair and WCT loop assignments, fail. After registry-wide correction V2 has p = 0.051.
- These are constructed spectra from reference constants, not 188 independently acquired raw transition-line lists.

![Atomic and molecular scaling](validation/scale_relations/figures/fig3_molecules.png)

![Second-cohort measured versus calculated results](validation/complete_results/figures/fig4_molecules.png)

[First report](validation/scale_relations/REPORT.md) · [Frozen second protocol](validation/complete_results/BLIND_VALIDATION_PROTOCOL.md) · [Second report](validation/complete_results/MOLECULAR_BLIND_VALIDATION_REPORT.md)

## 7. Statistical validation

### Fe II: retain every null and verdict

| Test | Raw p / one-sided σ | Interpretation |
|---|---|---|
| Original 120/160/200-bin scans, 0/5,000 each | 0.00019996 / 3.54σ | Frozen original PASS; independent lines |
| Original 20M Poisson trials, zero exceedances | 0.00000005 / 5.33σ | Conditional simulation resolution; null inadequate |
| Historical selection factor 1,200, frozen Poisson | 0.00006 / 3.846σ | Conditional on inadequate Poisson model; documented choices only |
| Original strongest completeness-field null (160 bins) | 0.0049 / 2.58σ | Alternative catalogue completeness model |
| Original log-Gaussian Cox null (160 bins) | 0.056 / 1.59σ | Alternative clustered model |
| Clumped scan, original extreme-tail audit | 0.055 at 160 bins; 0.16 across three binnings | No significant global result |
| Subsequent calibrated NIST clumped scan | 0.31 / 0.49σ | No evidence beyond clumping |
| Frozen Kurucz replication, independent-line null | 0.0002 / 3.54σ | Original protocol PASS; catalogue overlap and null limitations |
| Kurucz clumped null | 0.34 / 0.41σ | No significant result |
| Kurucz lines absent in NIST | 0.48 / 0.05σ | No significant result |
| Frozen bin-stability protocol, 10 settings | All criteria PASS | 93% of no-wave clumped lists also retain their strongest peak |

The 20M Poisson test yields a one-sided 95% upper bound on its true conditional tail probability of about 1.50 × 10⁻⁷. It is not an unconditional five-sigma detection. The Kurucz comparison uses 26,351 lines, of which roughly 86% connect levels also present in NIST; it is not an independent physical sample. [Extreme-tail audit](validation/extreme_tail_20m/REPORT.md), [Kurucz report](validation/complete_results/FEII_KURUCZ_NULL_AND_POWER.md), [bin-stability report](validation/complete_results/BIN_STABILITY_FROZEN_RESULT.md).

![Fe II competing nulls](validation/complete_results/figures/fig1_fe.png)

### Research-wide significance

The historical harvest contains 19,749 stored p-values from 699 files. These include alternative settings, copies, corrected values and repeated analyses. The final registry contains 164 statements in 14 families; 137 have an adequate null for the stated hypothesis. It gives local, family and registry-wide Holm corrections where applicable, and identifies dependence between tests. It is inappropriate to multiply p-values or treat each stored entry as an independent discovery.

| Selected endpoint | Local p | Registry-wide corrected p | Outcome |
|---|---:|---:|---|
| 88 blind ions, calculated-line curves, matched exchange controls | 0.000002 | 0.0003 | Conventional prediction; later control design |
| Molecular V1, calculated curves | 0.000005 | 0.0006 | Conventional prediction |
| Molecular V2, k within 3% | 0.0005 | 0.051 | Frozen PASS; not globally significant |
| Neutral curvature term N4 | 0.0021 | 0.21 | No corrected WCT-specific advantage |
| Molecular WCT loop W3–W5 | 1; 1; 0.99 | 1 | Failed tested mapping |
| Fe II, clumped NIST scan | 0.31 | 1 | Not significant |

Two geometry results outperform guessing after correction; they do not outperform appropriate conventional competitors. Exact values, model assumptions, power and per-statement verdicts are in the [significance report](validation/complete_results/FREQUENTIST_SIGNIFICANCE_REPORT.md), [results ledger](validation/complete_results/results.csv), [full statistical registry](validation/complete_results/registry.csv) and [historical p-value harvest](validation/complete_results/all_pvalues_roles.csv.gz).

![Significance overview](validation/complete_results/figures/fig2_overview.png)

## 8. Independent and blind predictions

The study sequence includes held-out line lists, pre-evaluation frozen models, masked targets, raw-table reimplementations and external catalogue checks. These designs are distinct from independent investigators or prospective releases.

| Cohort / protocol | Freeze reference | Status |
|---|---|---|
| 420 unopened atomic lists | [1e5f5ab](https://github.com/rickyjreyes/NIST/commit/1e5f5ab) | Evaluated once |
| Blind atomic levels (74 eligible) | [9fcae18](https://github.com/rickyjreyes/NIST/commit/9fcae18) | Evaluated |
| Additional 14 eligible blind ions | [82a87e2](https://github.com/rickyjreyes/NIST/commit/82a87e2) | Evaluated |
| 163 molecular predictions | [7481ce1](https://github.com/rickyjreyes/NIST/commit/7481ce1) | 102 evaluated |
| 175 new usable molecular predictions | [0defb24](https://github.com/rickyjreyes/NIST/commit/0defb24) | 84 new with constants; 2 earlier candidates also evaluated |
| Author's frozen Fe II protocols | [Protocol files](validation/complete_results/author_protocols) | PASS under their own rules |

The 88-ion exchange controls use 35 isoelectronic sequences rather than treating ions within sequences as independent. The 500,000 draws test conventional predictions against specified exchanges, not WCT itself. The control design was chosen after the original predictions had been evaluated. Separate implementations reproduced the key results, with documented parser and numerical corrections.

## 9. Complete experimental results

The complete 18-study chronology, including the historical adversarial branch, the final 164-hypothesis ledger, the 14-family multiplicity report and all 19,749 harvested entries are linked here rather than duplicating large tables:

- [Study chronology, coverage and evidence boundaries](docs/research_inventory/INVENTORY.md)
- [Original 18-study inventory](validation/complete_results/COMPLETE_SPECTRAL_RESULTS_INVENTORY.md)
- [Detailed experiment registry](validation/complete_results/registry.csv)
- [Compact results ledger](validation/complete_results/results.csv)
- [Significance and power ledger](validation/complete_results/FREQUENTIST_SIGNIFICANCE_REPORT.md)
- [Negative results](validation/complete_results/NEGATIVE_RESULTS.md)
- [Conventional versus WCT comparison](validation/complete_results/CONVENTIONAL_VS_WCT_COMPARISON.md)

## 10. Cross-domain scale–winding relevance

The same logarithmic phase and collective interference mathematics can describe atomic transition arrays, molecular rotational-vibrational structures and positive-observable populations at very different scales. The recurrence parameters may differ. The NIST work tests specific observable mappings, not the validity of the mathematical identities themselves or a universal identical value of k. The [cross-domain report](validation/complete_results/CROSS_DOMAIN_MECHANISM_STATUS.md) separates empirical findings from mappings that remain unidentified. See also the distinct [GWTC research repository](https://github.com/rickyjreyes/GWTC).

## 11. Limitations and negative results

- Log-periodic peaks arise in clumped atomic spectra without a physical periodic modulation. A statistically adequate null is necessary.
- Catalogue selection, missing transitions, shared energy levels, line-group structure and multiple frequency searches affect inference.
- The original Poisson tail, original Kurucz frozen pass and bin-stability pass remain part of the record. Later null models and overlap checks constrain their interpretation.
- The single-pair rule, fixed shared frequency, and tested curvature–torsion and loop assignments do not establish a distinctive physical prediction.
- Zr I remains a candidate requiring a separate suitable line list; Pt VIII's nominal significance did not pass the model-adequacy and holdout tests.
- Missing raw molecular transition lists, energy-level data and independent physical mappings limit the stated scope. No independent cross-domain physical mechanism has been established by this repository.

## 12. Reproduction

From the repository root:

```bash
python -m pip install -r requirements.txt
python -m pytest -q
python docs/research_inventory/build_inventory.py --check
```

To regenerate the coverage files and documentation figures (no downloading, no refitting):

```bash
python docs/research_inventory/build_inventory.py
```

Original canonical Fe II scanner example, with temporary outputs:

```bash
python scripts/nist_wct_log_spectral_scan_FIXED.py \
  --csv data/Fe_lines.csv --ion 2 --bins 160 --null-n 10 \
  --min-lines 100 --out-dir /tmp/nist-preview
```

The independent R implementation is in [R/](R), with [R tests](tests/testthat.R). Use the [original reproduction instructions at the PR #15 integration commit](https://github.com/rickyjreyes/NIST/blob/cee0fca94fc702bca4c5b872bded4cccb35fe450/README.md) for the complete Python, R and batch command recipes. Historical result files and protocol manifests remain unchanged. Run potentially writing validation scripts in an isolated checkout; do not overwrite frozen artifacts.

## 13. Repository navigation

| Path | Contents |
|---|---|
| [data](data), [scripts](scripts), [R](R), [outputs](outputs) | Canonical scanner, original data and historical results |
| [validation/full_survey](validation/full_survey) | Catalogue holdings and full 255-spectrum analysis |
| [validation/high_precision](validation/high_precision) | Large Monte Carlo runs and pair comparisons |
| [validation/scaling_law](validation/scaling_law) | Atomic energy-ratio and masked-target predictions |
| [validation/curvature_torsion](validation/curvature_torsion) | Geometric hypotheses and level-table tests |
| [validation/physical_closure](validation/physical_closure) | Expanded atomic inventory and blind ions |
| [validation/collective_closure](validation/collective_closure) | Collective predictions and cross-domain checks |
| [validation/scale_relations](validation/scale_relations) | Atomic and molecular scaling relations |
| [validation/complete_results](validation/complete_results) | Final protocols, molecular evaluation, statistical audit and conclusions |
| [docs/research_inventory](docs/research_inventory) | Reconciled datasets, figures, counting rules and receipts |

## 14. Publications and attribution

Author: **Richard J. Reyes**, ORCID [0009-0005-5975-8718](https://orcid.org/0009-0005-5975-8718). See the [publication and dataset index](docs/research_inventory/PUBLICATIONS.md) for cited WCT works, source records and unresolved bibliographic verification. Cite the underlying data sources, including [NIST ASD](https://doi.org/10.18434/T4W30F), [Kurucz atomic line data](https://kurucz.harvard.edu/linelists/gfnew/), [NIST Chemistry WebBook](https://webbook.nist.gov/chemistry/) and [NIST CCCBDB](https://cccbdb.nist.gov/), alongside the research.

## 15. Research status

Documentation reflects the integrated PR #15 snapshot at `cee0fca94fc702bca4c5b872bded4cccb35fe450`. The 150 predictions without complete molecular constants, reserved data, and any independently specified physical mapping remain separate future tests. No historical acceptance rule is changed by this consolidation. The evidence establishes valuable collective spectral prediction and scaling relationships within the tested regimes, while preserving the unresolved physical interpretation.

[Final conclusions](validation/complete_results/CONCLUSIONS.md) · [Documentation receipts](docs/research_inventory/VALIDATION.md)
