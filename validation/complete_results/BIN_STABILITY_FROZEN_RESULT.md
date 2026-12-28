# The author's bin-stability protocol for Fe II

**Verdict by its own rules: PASS.** The peak at k = 31.33 is the highest at all ten bin numbers. **That shows a stable feature of the line list, not a wave:** 93% of lists without any wave, but with clumped lines, are just as stable.

Protocol: [`author_protocols/RESOLUTION_INVARIANT_PROTOCOL_V1.md`](author_protocols/RESOLUTION_INVARIANT_PROTOCOL_V1.md), frozen by the author on 4 October 2026, never run to the end before. All settings are the frozen ones: target, tolerance 2%, ten bin numbers, smoothing σ = 6B/160, 5,000 null lists and 3 × 2,000 lists with a planted wave for each bin number, both seeds, all limits.

## 1. Result

| Condition | Needed | Found | |
|---|---|---|---|
| Target is the highest peak | at least 80% of bin numbers | **100%** (10 of 10) | pass |
| Target among the five highest | at least 80% | **100%** | pass |
| Independent lines give a significant peak at the target | at most 5% | **0** of 50,000 | pass |
| The same in the lists planted with amplitude 0 | at most 5% | **0** of 20,000 | pass |
| Wave of the measured strength found at the right place | at least 80% | **100%** at every bin number | pass |

| Bins | σ in bins | Highest peak | D | Next peak at | its D | Found if half as strong |
|---|---|---|---|---|---|---|
| 60 | 2.25 | 31.29 | 289 | 21.9 | 116 | 65% |
| 80 | 3.00 | 31.39 | 304 | 9.8 | 112 | 71% |
| 100 | 3.75 | 31.33 | 312 | 9.8 | 116 | 80% |
| 120 | 4.50 | 31.33 | 316 | 9.8 | 115 | 81% |
| 140 | 5.25 | 31.33 | 305 | 9.8 | 113 | 72% |
| 160 | 6.00 | 31.33 | 316 | 9.8 | 116 | 79% |
| 180 | 6.75 | 31.33 | 317 | 21.9 | 116 | 79% |
| 200 | 7.50 | 31.29 | 322 | 21.9 | 116 | 79% |
| 220 | 8.25 | 31.29 | 321 | 21.9 | 117 | 81% |
| 240 | 9.00 | 31.29 | 322 | 21.9 | 119 | 81% |

Local scan p at each bin number: 0 of 5,000, p = 0.0002, with independent lines. The ten are one test repeated on the same lines.

**The older result stays:** with the smoothing fixed at 6 *bins* the target wins at 70% of the bin numbers. At 60, 80 and 100 bins the winner is k = 9.6 to 9.7. Six coarse bins are a much wider background. It follows the overall shape of the list badly, and the slow wave takes up the rest. So the frequency reported at coarse bins depended on the width of the background, not on the bins.

## 2. Stable peak or stable physics?

Rebinning uses the same lines again. A peak that is in the list stays in the list. The protocol tests whether the *procedure* invents or loses it. It does neither.

To see how much that says about a wave, we asked the same of 500 clumped lists without one. This was done **after** the protocol and is not part of it ([`cr_stable.py`](cr_stable.py), [`results/stable.json`](results/stable.json)). Target is the list's own highest peak at 160 bins, as for Fe II.

| | Own peak kept at 80% or more of the bin numbers | at all ten | with bins shifted by ¼, ½, ¾ |
|---|---|---|---|
| **Fe II** | yes | yes | yes |
| Clumped lists without a wave | **93%** | **80%** | 76% |
| Lists of independent lines | 99% | 98% | 86% |

**Bin stability cannot tell a wave from clumps.** It rules out a numerical artefact. The question whether the peak is stronger than clumps is answered in [`FEII_KURUCZ_NULL_AND_POWER.md`](FEII_KURUCZ_NULL_AND_POWER.md): no.

## 3. How it was run

* Commit `1896bb7` of the branch `agent/final-adversarial-stat-audit`, script and settings unchanged, NIST file with the same SHA-256 as here.
* Two helpers were exchanged for speed ([`run_bin_stability.R`](run_bin_stability.R), [`scan_k.c`](scan_k.c)): lists are spread over four processes, and the fit runs in C. Every list has its own seed, so the order does not matter. Checked against the original R code at 60, 160 and 240 bins, on the real list, 24 null lists and 24 planted lists each: largest difference 1·10⁻¹² in D.
* An earlier attempt with the original code stopped without a result. It wrote no output, so nothing was seen or selected.
* **What was known before the freeze:** the target comes from this list, and the peak at 120, 160 and 200 bins was known. A diagnostic with the same smoothing rule has been in the branch since 8 September. No output of it is stored, so we cannot say whether it was looked at. The result is frozen in its rules, but it is not blind.

All tables: [`author_protocols/output/`](author_protocols/output). The verdict is recomputed from them in `tests/test_complete_results.py`.
