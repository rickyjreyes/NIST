# Reconciled research and dataset inventory

Source snapshot: `cee0fca94fc702bca4c5b872bded4cccb35fe450` (PR #15 integrated into the PR #14 branch). The documentation branch targets that integration, not main, to keep the diff documentation-only.

## Counting rules

- The original full-survey holdings include 1,093 entries with 300,833 line records. Fourteen isotope-specific entries account for 3,835 records. Natural element-ion keys number 1,079, of which 1,072 have an acquisition row in the final closure inventory; seven line lists remain reserved. The natural catalogue sum is 296,998. Eight of the 118 elements have no line entries in this snapshot.
- Raw acquired rows (293,652) and usable within-list wavenumbers (275,207) are distinct from catalogue counts; catalogue versions and filtering differ. Earlier scans use narrower windows. The 255-spectrum study's own receipt reports 249,880 catalogue records and 230,219 usable lines. The later final filter scans 254 of those 255 lists, and 807 in total. 272,027 usable lines belong to those scanned lists.
- The earlier comparison has 586 spectra, 94 elements and 171,405 unordered pairs. The expanded scan has 807 spectra, 98 elements and 325,221 unordered pairs. The comparisons overlap extensively; they must not be added.
- Level manifests contain 92 curvature-torsion, 196 physical-closure and 21 collective-closure level tables (309 distinct species, 41,800 entries). The collective manifest also describes 3,089 **line records** in a separate Fe II window. Its count is intentionally not added to energy levels. The catalogue metadata lists 6,036 level-table holdings and 120,306 level records, not all downloaded. The union of acquired line-list and level-table keys is 1,211.
- The atomic inventory includes the catalogue availability rows and level-only species; blank fields mean not present in the relevant archive, not zero. Catalogue-wide records cannot be asserted to be globally unique physical transitions. Different wavelengths in a spectrum may represent the same transition or different measured/intensity records. Kurucz is overlapping and is kept separate.
- Molecules are deduplicated by unordered element/isotope pair, retaining H and D separately. The 163 original predictions overlap the 236 later frozen predictions by 61; their union is 338. Complete measured constants exist for 102 + 86 = 188 distinct keys, not raw line lists. 150 remain without complete constants. Two of 177 new calculations were unsuccessful; they are not included among usable predictions.
- The 74 and 14 blind-ion results are 88 distinct species in 35 isoelectronic sequences. The frozen test populations differ from larger acquired level cohorts; the neutral test has 52 eligible atoms. Curvature-torsion, scaling-law and earlier surveys reuse species from the line-list catalogue; do not sum cohort sizes as unique observations.

Machine-readable: [atomic_datasets.csv](atomic_datasets.csv), [molecular_datasets.csv](molecular_datasets.csv), [coverage.json](coverage.json). The generation script reads archived metadata and verifies SHA-256 of the expanded line-list and energy-level files.

## Historical study index

| Stage | Source and design | Archived result |
|---|---|---|
| 1. Original Fe II and neighboring metals | Original 9,447-line window, 120/160/200 bins; exploratory neighbors | [RESULTS](../../RESULTS.md), [outputs](../../outputs) |
| 2. Expanded spectra | 16 additional spectra, shared-frequency search | [expanded_spectra](../../validation/expanded_spectra) |
| 3. Independent R implementation and adversarial audit | PR #6 branch, pinned separately; same source data and alternate binning | [PR #6](https://github.com/rickyjreyes/NIST/pull/6), [audit at 1896bb7](https://github.com/rickyjreyes/NIST/blob/1896bb79de3b24c8fa0392783330332947b098a9/reports/nist_final_adversarial_audit.qmd) |
| 4. Extreme-tail Fe II | 20 million primary trials, alternative nulls | [report](../../validation/extreme_tail_20m/REPORT.md) |
| 5. Atomic signatures | 79 spectra, 62 new | [report](../../validation/atomic_signatures/REPORT.md) |
| 6. Configuration selection | 32–94 spectra, 15 blind | [report](../../validation/configuration_selection/REPORT.md) |
| 7. Six high-precision spectra | 18 run receipts, fixed and scanned statistics | [report](../../validation/high_precision/REPORT.md) |
| 8. Full survey | 255 spectra, 161 new; six enumerated prediction endpoints | [report](../../validation/full_survey/REPORT.md) |
| 9. Pair comparison | 586 spectra, 171,405 pairs; expanded to 807 and 325,221 | [compare](../../validation/high_precision/compare), [physical report](../../validation/physical_closure/REPORT.md) |
| 10. Scaling law | Development 198 lists; 118 tier-A forecasts / 102 unseen; 245 tier-B forecasts / 164 unseen | [report](../../validation/scaling_law/REPORT.md) |
| 11. Curvature-torsion | 420 unopened line lists; 52 neutral atoms | [report](../../validation/curvature_torsion/REPORT.md) |
| 12. Physical closure | 556 examined ions; 74 blind; binning, charge and configuration structure | [report](../../validation/physical_closure/REPORT.md) |
| 13. Collective closure | 14 additional blind ions and conditional cross-domain comparisons | [report](../../validation/collective_closure/REPORT.md) |
| 14. Scale relations | 348 ion pairs; first 102 molecular references | [report](../../validation/scale_relations/REPORT.md) |
| 15. Independent raw-table reimplementations | Repeated evaluations of the underlying datasets | [inventory](../../validation/complete_results/COMPLETE_SPECTRAL_RESULTS_INVENTORY.md) |
| 16. PR #15 Fe II | Kurucz and bin-number frozen protocols; overlap and clumped controls | [Kurucz](../../validation/complete_results/FEII_KURUCZ_NULL_AND_POWER.md), [bin stability](../../validation/complete_results/BIN_STABILITY_FROZEN_RESULT.md) |
| 17. PR #15 ions and molecules | 88 ions re-evaluated; 86 additional molecular references | [molecular](../../validation/complete_results/MOLECULAR_BLIND_VALIDATION_REPORT.md), [significance](../../validation/complete_results/FREQUENTIST_SIGNIFICANCE_REPORT.md) |
| 18. Final hypothesis ledger | 164 statements, 14 families; 137 adequate nulls | [registry](../../validation/complete_results/registry.csv) |

This is a navigation chronology; the original project's [18-study inventory](../../validation/complete_results/COMPLETE_SPECTRAL_RESULTS_INVENTORY.md) uses a slightly different grouping. Neither is an independent-test count. PR #13 contains additional Fe II visualizations (pinned [62f94bb](https://github.com/rickyjreyes/NIST/tree/62f94bb4af21a01c32eef26427b5b28c8cae04a3)); visualization does not create another dataset.

## Simulation and statistical receipts

| Scope | Archived count | Counting caveat |
|---|---:|---|
| Original 120/160/200-bin Fe II tests | 5,000 nulls per setting | Repeated binning of the same measured list |
| Extreme-tail primary Fe II | 20,000,000 | Primary shared trial pool; not multiplied by bin count |
| Six high-precision spectra, three nulls | 360,000,000 | 18 distinct 20M run receipts; fixed and scan statistics share draws |
| Full survey | 38,402,000 | Reported simulated spectra in progress.json |
| Blind-ion matched exchange | 500,000 per control | Endpoints calculated on shared exchanged arrays; later control plan |
| Historical p-value harvest | 19,749, 699 files | Values are not independent tests |
| Final hypothesis registry | 164, 14 families | 137 adequate nulls; 27 inadequate |

Sources: [primary](../../validation/extreme_tail_20m/REPORT.md), [high-precision runs](../../validation/high_precision/runs), [survey progress](../../validation/full_survey/progress.json), [controls and all statistical results](../../validation/complete_results/FREQUENTIST_SIGNIFICANCE_REPORT.md). There is no justified exact grand total of independent Monte Carlo draws across all historical scripts: seed pools, multiple endpoints and copied receipts can overlap. The figures above are source-specific receipts and must not be summed as independent experiments. See the [raw harvest provenance](../../validation/complete_results/results/harvest.json) and [per-statement registry](../../validation/complete_results/registry.csv) for further counts and statistical results.

## Dataset custody and unresolved evidence

- The seven reserved line lists remain closed; 87 of 108 reserved ion level sets lacked enough levels in the documented cohort; 150 predictions await molecular constants.
- Original Fe II significance and all original verdicts are preserved separately from subsequent model adequacy assessments.
- No shared physical mechanism follows from log-Fourier identities alone. The scale–winding relation applies under explicit geometric and observable assumptions. Its tested assignments are recorded without reclassifying unsuccessful endpoints.
