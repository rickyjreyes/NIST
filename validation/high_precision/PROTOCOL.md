# Protocol: high-precision significance and what makes Fe II different

Committed before the runs below. Earlier results are not edited.

## 0. Already seen

This is **not blind**. All six frequencies were chosen from the same line lists they are tested on, and earlier p-values are known.
Under the clumped (Cox) background: Fe II 0.061, Co I 0.0006, Cu II 0.28, Ag II 0.011, Co II 0.24, Ti I 0.0031 (highest peak anywhere, 160 bins).
Pilot runs of up to 10,000 trials with other seeds were used to time the code and set the rescan margin.
More trials make these numbers more precise. They cannot make them smaller unless the tail has not been reached.

## 1. Frozen inputs, recovered from the repository

| Spectrum | k | Lines | Cox background (s, L) | Source |
|---|---|---|---|---|
| Fe II | 31.3265306122449 | 9,447 | 0.40, 0.07 | `atomic_signatures/results` |
| Co I | 47.96458583433373 | 397 | 0.55, 0.01 | `configuration_selection/blind_targets.json` |
| Cu II | 29.735894357743096 | 1,871 | 0.50, 0.03 | `atomic_signatures/results` |
| Ag II | 29.640456182472988 | 304 | 0.15, 0.005 | `configuration_selection/blind_targets.json` |
| Co II | 30.24489795918367 | 2,450 | 0.80, 0.02 | `atomic_signatures/results` |
| Ti I | 39.05702280912365 | 3,551 | 0.60, 0.003 | `atomic_signatures/results` |

The request lists Cu II near 29.6 and Ag II near 29.7. The records have them the other way round; the records are used.

Unchanged: ln(wavenumber), 160 bins, Gaussian baseline of 6 bins, linear drift, 2,500 frequencies in [0.5, 80], statistic = largest deviance improvement.
Fe II data stop at 49,990.73 per cm. **Fe II beyond 50,000 per cm is not accessed.**

## 2. Null models, 20,000,000 trials per species and model

| Name | Keeps | Randomizes |
|---|---|---|
| **`cox` (primary)** | smooth envelope, size and width of the line clumps | where clumps fall |
| `levels` | every listed transition, selection rules, fine structure within terms | each (configuration, term) energy, normal, sd 2,000 per cm. Lines without level labels stay |
| `poisson` | smooth envelope | every line independently. The historical test; kept for comparison |

`cox` is primary because it was the only model that passed all adequacy checks for Fe II in `extreme_tail_20m`. Baselines are re-estimated for every trial in `cox` and `levels`, and held fixed in `poisson`, as in the earlier work.

**Adequacy**, every species and model, 2,000 trials: base and harmonic dispersion; residual autocorrelation at lags 1, 2, 3; median deviance improvement for k in 0.5-8, 8-20, 20-45, 45-80;
largest improvement more than 2.9 from the reference. A model is *adequate* if at least 9 of these 10 observed values lie in its central 95%.

**Background uncertainty:** the four next-best Cox settings per species, 1,000,000 trials each.

## 3. Numbers reported

* **Fixed frequency:** trials whose improvement at the frozen k reaches the observed one. Local, and optimistic, because k came from these data.
* **Frequency scan:** trials whose highest peak anywhere reaches the observed one. This is the significance of one spectrum.
* p = (r + 1)/(N + 1), exact 95% Clopper-Pearson intervals, one-sided sigma. With r = 0 only the upper bound is meaningful.
* **Global:** scan p times 94 spectra. **Extended:** times 94 x 3 binnings x 2 statistics (scan, holdout) = 564. Fe II also with the 1,200 documented historical choices.

**Arithmetic:** double precision only. A frequency with a singular fit is not a candidate peak. A trial with no valid value, or none at the frozen k, is rejected, counted, and added to the exceedances in a conservative p.
**Speed:** every 8th frequency plus all below 3 and above 79.7 first; trials between 96% and 100% of the observed value are rescanned at all 2,500. In the pilot this grid kept at least 98.7% of the true maximum in 180,000 trials.
Every 100th batch (200,000 trials per run) is scanned in full. **Any audit mismatch invalidates the run.**
**Stopping:** exactly 20,000,000. No extension, no early stop. Entropy 20261223, spawn key (species, model, batch).

## 4. Acceptance, frozen

* `SURVIVES`: global p < 0.01 under `cox` and every other adequate model, peak stable at 120/160/200 bins, holdout p < 0.05.
* `CANDIDATE`: scan p < 0.01 under `cox` and stable, but not all of the above.
* `NOT_DISTINGUISHED_FROM_CLUMPING`: otherwise. This does not mean the pattern is absent.

## 5. Why does Fe II stand out?

1. **Line count.** Fe II is thinned at random to the size of each other target, and all spectra to 300, 1,000 and 1,871 lines where they have that many (1,000 draws). Compared: median peak height, how often the peak stays within 1.0 of k, rank of Fe II.
   A thinned Cox process is a Cox process with a scaled envelope, so its p-value uses the same (s, L). 20,000 trials. The same with whole multiplets removed instead of single lines.
2. **Level topology.** Term shifts of 500 and 2,000 per cm; whole-configuration shifts of 2,000; and *array envelopes*: each transition array keeps its mean and width in ln(wavenumber), lines inside it are redrawn from a normal. 1,000,000 trials (envelopes 100,000).
3. **Selection rules.** From the listed levels, as many lines as observed are drawn from (a) E1-allowed pairs, (b) parity-changing pairs with any J, (c) any pairs. 2,000 draws. Does the note at the frozen k appear?
4. **Completeness.** Weakest 25% and 50% of lines dropped; strongest 25% only; dominant reference only; all other references.
5. **Radial and angular proxies.** Share of the wave carried by s-p, p-d, d-f, f-g lines, and by the effective quantum number of the upper level. Each class is removed and compared with removing as many random lines.
   No measured confinement exists in the catalogue; these are proxies and are labelled so.
6. **Across the 94 spectra.** Rank correlation of -log10 p (`cox`) and of peak height per line with: lines, levels, lines per level, charge, Z, ionization energy, coverage, share of allowed lines that are listed, share of lines with changed d count, share with upper l >= 3.
   20,000 permutations, Holm.

## 6. Cu II and Ag II

* Chance that Ag II's peak lands within 0.0954 of Cu II's, from full Cox scans of Ag II (200,000).
* Number of pairs this close among all 94 spectra and among pairs with the same outer configuration, against Cox-simulated frequencies. The pair was noticed after the fact, so this count is the honest reference.
* Phases at 20,000 per cm; which transition arrays carry each note; whether one uniform scaling of the energies maps one line density onto the other (cross-correlation in ln x), against Cox simulations.

A shared mechanism is not assumed. It would need agreement in more than k.

## 7. Leaderboard, all 94 spectra

`cox`, `levels` (if at least 80% of lines have labels) and `poisson`, 200,000 trials each; the six targets use their 20,000,000. Holdout p from the earlier files, computed the same way for the blind spectra that lack one (4,000).

* **By significance:** scan p under `cox`, with Holm over 94.
* **By research priority**, one point each: `cox` scan p < 0.05; again < 0.01; holdout p < 0.05; stable peak; `levels` p < 0.05; same best k in the unlisted allowed lines. Ties by p. A guide to what to study next, not evidence.

All results are reported whatever they show.
