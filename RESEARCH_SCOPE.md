# Research scope: invariant relationships, not fixed frequencies

**Maintainer clarification, 2026-12-25.** This is an interpretation and future-study scope correction, not a change to any completed experiment, frozen rule, dataset, numerical outcome, significance, or acceptance criterion. The original commits and frozen protocols remain the record of what was tested. The corrected Markdown reports and manuscripts govern interpretation; existing rendered PDFs are historical snapshots of their pre-correction wording.

## The actual question

Richard J. Reyes's *Scale-Invariant Spectral Geometry of Curvature–Torsion Confinement* establishes conditional spectral geometry and scale–winding relations. The empirical research question is whether independently identifiable physical inputs determine different characteristic scales through a common predictive relationship across physical systems, with invariant structure under physically justified transformations. It is not a claim that different systems have identical frequencies.

The conditional phase-closure relation is

```math
k_{i,n}=\frac{2\pi n}{|\beta_i\ln(\lambda_{i,2}/\lambda_{i,1})|}.
```

Its premises are a specified positive observable map, a specified pair or hierarchy, and an actual phase recurrence. It does not select modes or prove recurrence. It allows the observable exponent, eigenvalue ratio, winding assignment and selected mode to differ between systems. Uniform geometric dilation alone preserves ratios and therefore preserves this conditional k; different k values require changes in dimensionless structure, mapping or selection.

Fe II and GWTC are reference observations, not privileged universal numerical standards. GWTC k = 9.7 is frozen for its own prospective hypothesis. Do not change or repurpose that frozen prediction. Likewise, the failed frozen Fe II continuation prediction remains failed.

## What the existing studies did and did not test

| Tested restriction or model | Recorded outcome | Scope of the inference |
|---|---|---|
| Full survey P1: all atoms have k = 30.99248 | p = 0.29, failed | Fixed-frequency candidate only; universality of a governing relation does not imply universality of k. |
| Full survey P2 / old Fe II continuation | Failed under their respective frozen rules | These specific regional stability predictions; not every possible recurrence or scale map. |
| Physical closure T3: one selected ratio and one selected integer | 4.1% vs 3.1%, corrected p = 0.40 | That selection rule failed; the conditional phase-closure identity remains valid. |
| Physical closure: selected transition-group ratio predicts cross-ion frequency ratios | r = 0.04, p = 0.30 | The physical predictor failed, not the algebraic ratio identity when q is defined from observed k. |
| Equal log-spacing of group centres | p = 0.78 over sequences | No support for the tested progression; collective spectral structure need not be such a ladder. |
| Normalized universal shapes and harmonic families | Tested families not demonstrated beyond nulls as a general structure | Evidence against the particular shared-shape models; isoelectronic structure remains supported and can have conventional explanations. |
| Curvature–torsion mapping to electron orbits | 2 of 20 frozen checks passed; joint criterion failed | Evidence against this physical mapping, not the conditional operator theorem. |
| 50% hit-rate threshold | Not reached | Predefined performance gate, not a theoretical WCT requirement. |
| Collective closure N5: chosen single-loop template | Failed | Evidence against this specific operator-to-observable assignment. |
| Collective closure N6: atomic k multiples of GWTC 9.7 | Failed (corrected p = 0.80 in the blind endpoint table) | Fixed commensurability candidate only, not a necessary condition of a shared physical law. |
| Collective closure: shared harmonic transfers / selected numerical constants | Not supported after the stated controls | No evidence for those specific cross-domain transfers. |
| Collective closure: conventional atomic prediction N1–N4 | Passed on 14 eligible unopened ions; 9/14 k hits, 26/88 across both blind studies | Positive evidence for the conventional collective atomic predictor, not yet a WCT-specific gain. |
| GWTC frozen residual vs conventional mass-peak models | Conventional peak models score higher on later events in the retrospective model comparison | The tested alternatives fit better; the existing frozen GWTC result remains on its own track. Incremental value of the wave beyond conventional peaks remains unresolved. |

These negative results constrain the broader research program. They are not erased, reclassified as successes, or attributed to the author's core claims without a documented source or a logical derivation. The current evidence does not establish a common physical mechanism or a unique WCT prediction across domains. Neither does it establish the nonexistence of every possible common law. Do not use failure of an auxiliary restriction as a general proof of absence.

## Distinguish three kinds of scaling

For positive observations let `ell_i = ln(x_i/x0_i)`. Consider an independently specified coordinate map `ell_j = a + b ell_i`, with b nonzero and fixed without the response data. For the pushforward of the *same normalized weighted measure*,

```math
S_j(k)=e^{ika}S_i(bk),\qquad P_j(k)=P_i(bk).
```

For corresponding nonzero frequencies, `k_j = k_i/|b|`. The logarithmic density transforms with the Jacobian `1/|b|`. If comparing residual spectra, the baseline, window, weights, and measurement/selection operator must also be transformed appropriately. These identities follow from a change of variables; they are not evidence that different physical systems are related by such a map.

- Uniform multiplicative scaling of observations gives a log-coordinate translation (b = 1): power and frequencies are invariant for a genuinely corresponding measure.
- A change in log-coordinate slope (b different from 1) stretches the frequency axis. It requires a justified physical observable transformation.
- A change of physical structure can change relative separations, shapes, weights and phases; it need not be a single affine map. A physically derived map or predictive family must specify what is preserved.

The common plotting convention `u_i = k_i ell_i`, with k_i fitted to the same target spectrum, aligns fundamentals by construction. Neither this alignment nor the Fourier pair identity is evidence for a common physical mechanism. Pairwise transitivity obtained from fitted frequency quotients is also automatic. In the fundamental case q_i = exp(2π/k_i), k_i/k_j = ln(q_j)/ln(q_i) is an identity; a failed prediction using independently selected group ratios is a failure of the input model, not of that identity.

## Required discipline for the next investigation

This section is a design requirement, **not** a preregistered new empirical protocol or a completed test.

1. Reuse all eligible existing spectra and the documented null and uncertainty models. Preserve every prior failure and the original frozen acceptance rules. Do not access reserved data or alter existing frozen prediction files.
2. Name the proposed physical map, parameter-selection rule and domain of validity independent of target frequencies. For each candidate, state whether it is a WCT deduction, conventional mechanism, retrospective fit, exploratory restriction, or independent prediction. Cite its provenance. If no independent map can be derived, report physical closure as unresolved and stop rather than inventing one.
3. Predict spectra or groups and independent dimensionless observables (e.g. relative separations, phase-invariant harmonics, relative amplitudes, secondary frequency ratios, envelopes) including uncertainties. Allow multiple or unresolved peaks and distinct structural families. Do not require one universal curve.
4. Compare each predicted transformation and associated invariant against equivalent conventional models, catalogue/selection effects and realistic clustered/null catalogues. Do not award credit for a fitted fundamental, an algebraic identity, a nearest-number match, or post-hoc phase/winding selection.
5. Learn or derive on development data, document all candidate maps and testing multiplicities, then freeze a complete prediction and scoring protocol on a separate track before new observations are examined. The tested mapped structures must outperform conventional baselines in independent data to support a new physical law. Falsification and adequacy thresholds apply to the *specified model*, not to unrelated hypotheses.
6. Preserve GWTC's existing frozen recurrence evaluation separately; any competing or combined mass-population model must have its own fixed scoring rule. CMS and LHCb require independently justified detector/observable maps; a slope is not a frequency.
7. Report failures, null results, uncertainties, power limits, and model-specific conclusions even if they disfavor WCT. If nothing new survives, state that accurately.

The next question is **what determines the relationship between different scales**, not whether different scales are identical. No new physical law or positive empirical result is asserted by this clarification.
