# Collective interference in atoms, black holes and particle spectra: result

**No common physical law was established by the tested models.** The shared Fourier representation holds for any list of positive numbers. The specific failed mappings constrain the broader hypothesis but do not establish nonexistence of every possible common relationship.

Scope correction: see [RESEARCH_SCOPE.md](../../RESEARCH_SCOPE.md). Equality or fixed commensurability of characteristic frequencies is not required by the author's variable-scale hypothesis. All numerical outcomes and frozen endpoints below are retained.

* **Atoms: the collective calculation works.** 14 ions were predicted before their energies were read. The calculated k is right within 3% for 9 of them (64%, chance 3%); whole curves correlate by 0.79 (chance 0.14). The prediction is Hartree–Fock atomic physics. WCT is not used.
* **Black holes: a collective explanation exists, and it is an ordinary one.** Two peaks on a broken power law, or three Gaussians, fitted to the first 173 events, describe the 171 later ones better than the frozen wave k = 9.7 (score 29.0 and 34.1 against 15.5).
* **Specific additional candidate tests failed.** One curvature–torsion loop does not describe atomic lists or black hole masses. Fe II does not keep its frequency 31.33 in the newly opened region. Atomic frequencies are not multiples of 9.7. Harmonics do not agree across domains.

| Question of the request | Short answer | Section |
|---|---|---|
| 1. Do recurrences come from collective contributions in NIST and GWTC? | NIST: yes. GWTC: well described that way, not proven | 2, 4 |
| 2. Are they predictable from independent inputs? | NIST: yes, partly. GWTC: no | 1, 4 |
| 3. Does scale–winding describe the individual contributions? | Yes, exactly, as an identity. One pair is not enough | 2 |
| 4. Which invariants beyond Fourier are shared? | None found | 5 |
| 5. Can WCT derive them? | No independently predictive common invariant established; the tested parameter-free curve fails | 3 |
| 6. Does WCT beat conventional explanations? | No WCT-specific improvement established in these comparisons | 1, 3, 4 |
| 7. What survives independent validation? | The Hartree–Fock prediction of atomic k, curves, side peaks and harmonics | 1 |
| 8. What would falsify a specified cross-domain model? | Three tests constrain the named models; two failed and GWTC-7 is open | 7 |

Derivations: [`DERIVATION.md`](DERIVATION.md). Rules: [`PROTOCOL.md`](PROTOCOL.md). Paper: [`MANUSCRIPT.md`](MANUSCRIPT.md) ([historical PDF; pre-clarification wording](MANUSCRIPT.pdf)). Everything that did not work: [`NEGATIVE_RESULTS.md`](NEGATIVE_RESULTS.md).

## 1. The test on closed data

Order of the commits: rule, code and protocol (`82a87e2`), level tables downloaded (`1131fe6`), predictions (`0c1544b`), then the reserved Fe II lines were downloaded and everything was evaluated once (`44c618b`).

![Endpoints](figures/fig12_endpoints.png)

| | Endpoint | Value | Chance | p, corrected | |
|---|---|---|---|---|---|
| N1 | Curve of all calculated lines, correlation | 0.79 | 0.14 | 0.0003 | passed |
| N2 | k within 3% | 64% (9 of 14; 35–87%) | 3% | 0.0003 | passed |
| N3 | The four highest peaks | 64% | 11% | 0.0003 | passed |
| N4 | Harmonics 2 to 4, likeness | 0.58 | 0.08 | 0.0003 | passed |
| N5 | One WCT loop, part that needs the right k axis | 0.03 | 0 | 0.80 | failed |
| N6 | Multiples of 9.7, mean cosine | 0.06 | 0 | 0.80 | failed |
| N7 | Fe II beyond 50,000 cm⁻¹ from its known levels | 0.45 | 0.17 | 0.80 | failed |

*Chance* for N1 to N4: isoelectronic sequences exchange their predictions, 20,000 times.

![Fourteen ions](figures/fig10_blind.png)

**How to read the 64%.** The 74 ions of the earlier blind test gave 23%. The new ones are easier: 12 of 14 have 20 to 28 electrons, ions with an open 3d shell and thousands of lines. Both tests together: 26 of 88, 30%. The number for "any ion" is closer to 30% than to 64%. Fourteen ions from eight sequences are a small sample. The hit of Se VIII is trivial, because both curves fall from the lowest allowed k; without the two shortest lists it is 8 of 12.

"Lines" here are all allowed transitions between measured levels, not lines seen in a spectrograph.

**Fe II beyond 50,000 cm⁻¹** (2,738 lines in the tested region, never looked at before):

![Fe II](figures/fig11_iron.png)

* The old frozen prediction, that the wave k = 31.3265 goes on with its phase, **failed** by its own rule: statistic −211 where a positive value was needed, p = 0.90.
* The new collective predictions gave 38.3 (from known levels) and 32.0 (Hartree–Fock). Measured: 26.3. **Both missed.**
* With all 13,596 lines Fe II now has its highest peak at **k = 9.69**, not 31.17. That is close to the black hole value 9.70, so it needs a clear word: **this is not evidence.** It was seen afterwards. It is one of 807 lists. It moves between 9.4, 11.7, 24.6 and 31.2 with the range of lines. The frozen test for exactly this idea (N6) failed. The five other lists within 3% of 9.7 are all lithium-like ions with nearly the same 26 lines.

The 108 open predictions of the scaling-law study stay undecided by their own rule, which needs 20 lists with 60 measured lines. For information: on the 14 ions the old curves correlate by 0.49 (exchanged 0.19) and k is right for 21%.

## 2. Atoms: many groups, and no special order

![Shares](figures/fig1_shares.png)

632 lists with at least three named transition groups:

* Half of the peak comes from 2 groups in the middle list, 90% from 6. One group alone makes half in 13% of the lists.
* Taking away one group moves k in 80% of the lists.
* The strongest pair carries 9% of the power. Its own 2πn/ln q equals k in 59% of the lists. **With exchanged centres it does so in 69%.** So a matching pair is easy to find and proves nothing.
* The peaks are as high as with exchanged centres (mean rank 0.49, chance 0.50). The groups are not tuned to each other.

The scale–winding relation is therefore exact for every pair and collective for the list. In Fe II the strongest pair has 0.8% to 8% of the power, depending on how finely groups are named.

![Pairs](figures/fig14_pairs.png)

**What the law needs to know** (546 ions, no fit):

![Steps](figures/fig2_steps.png)

Centres alone give k of the full calculation in 22%, with widths 42%, with eight parts per group 76%. Against the *measured* list the gain stops after the widths: 14%, 24%, 23%, 25% with all lines. Energy errors of the calculation are the limit, not the law. Known sizes of these errors, included as a probability, do not help: stated 59%, found 24%.

**Mixing and spin–orbit** (from the previous study, unchanged): without spin–orbit splitting the hit rate falls from 23% to 11%, with groups collapsed to points to 7%. Configuration mixing gave +0.015 in the blind test (p = 0.38), no proven gain. The request quotes a gain from 0.46 to 0.58 by mixing; no record in this repository shows that. The development numbers were 0.401 and 0.438, and 0.58 belongs to a different study.

All 807 lists with k, range, three side peaks, harmonics, groups and k/9.7: [`spectra.csv`](spectra.csv). By element: [`elements.csv`](elements.csv). The ten strongest pairs of every list: `pairs.csv.gz`.

## 3. What WCT predicts by itself

A list that is the spectrum of one curvature–torsion loop has a complete curve without any free number, whatever its size ([derivation](DERIVATION.md), section 5). This is the only collective prediction that follows from the operator alone.

![Loops](figures/fig3_loops.png)

Circle and torus knots (2,3) and (3,2), three ways to count modes, three statistics:

* **Plain match:** two of nine templates lie above both kinds of null catalogues after correction: the modes of the circle (0.074 against 0.053, p = 0.045; barely, and 0.069 without the 21 lists named in section 9) and the differences of the knot (3,2) (0.200 against 0.145, p < 0.001).
* **But the right k axis is not needed for it.** The curves match as well when k is stretched by 10 or 20%. That is a broad shape, not a frequency. The part that does need the axis is never significant: the best is the even circle with single p = 0.0055, corrected 0.14, and on the closed ions p = 0.33.
* k itself is hit in 3 to 5%, as in null catalogues.
* As a model of black hole masses the loop is worse than the smooth background (−9.5).

With several loops the sizes must be put in by hand, and then any k can be had.

## 4. Black holes

344 events: k = 10.1 (68%: 9.9–10.6), amplitude 0.41.

![Masses](figures/fig4_masses.png)
![Scores](figures/fig6_scores.png)

| Model, fitted to 173 events | Fitted numbers | Score on 171 later events | Better than the wave in |
|---|---|---|---|
| Smooth background | 0 | 0 | 2% |
| Frozen wave, k = 9.7 | 3 | 15.5 | – |
| Two peaks, broken power law | 11 | 29.0 | 95% of resamplings |
| Three Gaussians | 8 | 34.1 | 99% |
| Ladder of repeated mergers, r = 1.903 | 9 | 26.3 | 99% |
| One WCT loop | 3 | −9.5 | 1% |

* If the wave were the true density, a lead of the ordinary models as large as this would occur in fewer than 1 of 2,000 catalogues. If the two-peak model is true, the lead is typical (p = 0.68).
* The opposite question, whether the wave adds something to ordinary peaks, is **open**. In cross-validation it adds 2 to 8 points with errors of 3 to 6. For the three-Gaussian model the gain on later events (+5.8) is larger than expected (p = 0.005), for the two-peak model it is +0.1 (p = 0.045).
* In the three-Gaussian model 64% of the power at 9.7 comes from the narrow peak at 8 M☉ **alone**, 32% from its interference with the peak at 30 M☉, 4% from the latter. There is no sequence of peaks in it.
* The published 3.184σ, 2.391σ and 3.955σ stay as they are. They compare the wave with a smooth background, not with peaks.

**Can repeated mergers derive 9.76?** With the retention candidate η = 0.95162 equal partners step by r = 2η, k = 2π/ln r = 9.7632. But:

![Ladder](figures/fig5_ladder.png)

* Mergers between neighbouring rungs sit half a turn off, for *every* energy loss. They cancel the fundamental. k = 9.76 needs a population that hardly mixes, put in by hand.
* In 32 simulated populations k came within 5% of 9.76 in 7, all with a narrow first peak and a strong preference for equal masses.
* In the peak near 28 M☉ (22.6 to 37.3) the ladder fit consists to 86% of repeated mergers. The spins allow at most 20% there, above it 27% where the fit has 62% (one-sided 95%; isotropic spins, best values of each event).
* The ladder is a published idea and still discussed: [Tiwari 2026](https://arxiv.org/abs/2606.18081) reports peaks near 7.5, 14 and 27 M☉ and a new one near 19, where mergers of the second with the third generation belong. Such mixed mergers are exactly the ones that weaken k = 9.76.

![Spins](figures/fig7_spin.png)

Mass peaks near 8 and 30 M☉ are standard results of population studies ([GWTC-4 population paper](https://arxiv.org/abs/2508.18083)).

## 5. Is anything common?

![Overlay](figures/fig8_overlay.png)

Writing u = k ln(x/x₀) puts every main wave on top of every other. That is a choice of units. Only what is left can be common:

* **Harmonics.** GWTC with NIST lists: likeness 0.218, null catalogues 0.210 ± 0.013 (p = 0.26). CMS and LHCb: negative. CMS is slightly less unlike than chance (p = 0.02 to 0.04, not corrected for six comparisons).
* **One domain from another.** Adding the mean atomic harmonics to the black hole wave raises its score from 15.5 to 16.9. Harmonics of random lists do better (17.6 to 17.8).
* **Constants.** 15 tests with 2, 3, √2, √3, √(3/2), √6, π, η and multiples of 9.7: smallest corrected p = 0.71.

![Ratios](figures/fig9_ratios.png)

**Decision for the hypotheses actually tested in point 10:** standard Fourier behaviour is the only shared structure established here. The tested transfers from one domain to the other did not supply a predictive invariant. Variable-scale physical closure with a separately derived transformation remains unresolved, not confirmed.

## 6. Old correspondences

They stay what they were: found afterwards.

| | Quoted | Status |
|---|---|---|
| GWTC | 9.7632 and 9.7000 | Retrospective. The condition behind it, no mixing between rungs, is not derived and conflicts with the spins |
| CMS | 7.0134 and 7.0258 | Retrospective. The background is not identifiable; the later test on LHCb with fixed phase gave amplitude 0 |
| Fe II | 30.992 and 31.327 | Retrospective. The frequency does not continue beyond 50,000 cm⁻¹ and is not the highest peak of the full list |
| LHCb | 1.224745 and 1.22829 | A slope, not a frequency. No evidence for a recurrence |

The author's own [cross-domain audit](https://github.com/rickyjreyes/geometry_of_resonance/tree/main/docs/cross_domain) reached "numerical convergence only", with leave-one-domain-out errors of 16% to 136%. This study agrees.

## 7. Frozen for the future

`predictions/gwtc7.csv.gz` holds eleven densities, `predictions/gwtc7.json` the rule: `python cc_future.py score FILE`.

![Future](figures/fig13_future.png)

With 200 new events the sign of one number separates the wave from ordinary peaks in 99% of simulated catalogues, with 50 in 87%. The GWTC repository's own GWTC-7 protocol is untouched.

**What constrains or falsifies the specific models tested:**

1. The frozen constant-frequency Fe II continuation predicts a fixed k and phase in a new region. *That particular prediction failed.* It is not a requirement of the general scale–winding relation.
2. The selected parameter-free loop template matches no better than its stretched copy. *Happened, twice.* This constrains that template and physical assignment.
3. Ordinary peaks beat the frozen wave on GWTC-7 as they did in the retrospective model comparison on GWTC-5 and 6. *Open.* This compares specified population models; it is not by itself a test of every cross-domain law.

**What would support a common physical relationship:** independently derive a map specifying how different characteristic scales and nontrivial dimensionless structures transform, then freeze predicted quantities and test them against each domain's ordinary model on genuinely new data. No such successful map was demonstrated here.

## 8. Class of every result

| Result | Class |
|---|---|
| S(k) as sum of groups; pairs with k = 2πn/ln q | Mathematical identity |
| P(k) independent of units; k → k/β; loop size turns only the phase | Proven geometric scaling property |
| Peak shift by width and background; mixed mergers half a turn off | Mathematical identity, numerically verified |
| Same k from separate code, all 807 lists and 14 new ions | Numerical verification |
| 9.7632, 7.0134, 30.992, 1.2247; Fe II at 9.69 with all lines | Retrospective correspondence |
| Atomic k from groups; mass peaks for GWTC | Conventional physical explanation |
| N1 to N4 | Independent physical prediction, prospectively validated |
| Ordinary models on GWTC-5 and 6 | Conventional explanation. The models were written after the events were public, so not prospective |
| GWTC-7 densities | Independent prediction, untested |
| Evidence for a common physical mechanism | None |
| Evidence uniquely supporting WCT | None |

## 9. Limits

* **A fault found on the way.** The fast scan of the earlier studies diverges at low k for 21 very short lists. Separate code with a safeguarded fit gives the same k for all 807 lists ([`recheck.csv`](recheck.csv)), so no result changes.
* **Power.** N5, N6 and N7 are weak tests. N6 with 14 ions needs a mean cosine above about 0.45. N7 needs a correlation above about 0.8, because the region is only 0.7 wide in ln E. Failure means "not seen", not "excluded". The old Fe II prediction is different: it had power, and it failed clearly.
* The ordinary black hole models were chosen by someone who knew that peaks near 8 and 30 M☉ exist. Only GWTC-7 is free of that.
* Best values of masses and spins were used, without their uncertainties.
* Hartree–Fock covers 546 of the 807 lists. Heavy open f shells are too large.
* CMS and LHCb enter with binned public data. For neither is the background known well enough to call any peak physical.

## 10. Repeat it

```
python cc_loops.py; python cc_shares.py; python cc_law.py steps; python cc_rule.py
python cc_population.py ladder|simulate|compare|folds|spin|calibrate
python cc_domains.py; python cc_blind.py develop; python cc_after.py
python cc_recheck.py; python cc_tables.py; python cc_figures.py; python cc_derive.py
python -m pytest tests/test_collective_closure.py
```

`steps` and `rule` need the line caches of `../physical_closure` (`python pc_groups.py lines`, about an hour). `cc_blind.py evaluate` was run once and should not be run to choose anything.
