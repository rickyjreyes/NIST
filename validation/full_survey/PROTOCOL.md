# Full NIST survey: protocol

Frozen on 2026-12-23, before any of the 161 unseen line lists was downloaded. Changes after that are listed in `REPORT.md`, not here.

## 1. Inventory

* `holdings.py` reads the line counts of all 118 elements from NIST. Eligible: natural-element spectra with at least 200 catalogued lines, **255**. The other 824 and the isotope lists are inventoried with the reason.
* NIST's headline total is 300,833 lines. The 296,998 of the request leave out 14 isotope lists (D, T, 3He, 10B, 11B, 12C, 13C, 14C, 198Hg) with 3,835 lines. The two numbers agree exactly.
* 94 of the 255 were scanned in earlier work, between 5,000 and 50,000 per cm. **161 were never scanned.**
* **Fe II beyond 50,000 per cm stays reserved.** The download asks for wavelengths from 200 nm up only, and the loader stops if a reserved line is present.
* The rule in `configuration_selection/PROTOCOL.md` that other ions stay untouched is lifted by the request to survey all 255.
* While testing the download, 681 rows of Be II were fetched and the first three were seen. It was not scanned. It stays in the unseen set.

## 2. Data

Raw files are stored unchanged with checksums. Counted per spectrum: catalogued, retrieved, with observed and Ritz wavelength, uncertainty, intensity, transition probability, configurations, forbidden.
Excluded, in this order: no wavenumber; a wavenumber already listed (blends and unresolved components sit at one position and would be counted twice); the outer 0.5% of lines at each end, which can stretch the
window over empty decades. Ionization stages are never combined. Fewer than 200 usable lines: analysed, marked, left out of the tests in section 7.

## 3. Scan

Model rho = rho0 exp[A cos(k ln x + phi)], x in 1/cm.

* **Historical scan** (kept for comparison): lines from 5,000 to 50,000 per cm, 120, 160 and 200 bins, all 2,500 k from 0.5 to 80.
* **Survey scan** (primary): the full range of each list with 120, 160 and 200 bins **per decade**, so a bin has the same meaning everywhere. Same background (Gaussian, 6 bins), same statistic. A frequency counts only if
  the window holds at least **3 cycles**, which removes the low-k background solutions. Best k within 3 grid steps of an end is marked `at_edge`.
* Stable: best k at 120 and 200 within 2% of that at 160. Reported: k, 68% interval (profile, scaled by dispersion), lambda, A, phi, five highest peaks with width, ratio and separation.
* Double precision. A k with a singular fit is not a candidate; a trial with no valid value is rejected, counted, and counted against the signal.

## 4. Coherence

100 pairs of disjoint random subsets of 200, 500, 1,000, 2,000, 4,000, 6,000 and 8,000 lines, wherever twice that many exist. Same k: within ln(10)/R, R the length of the window in ln x (1.0 for one decade).
Reported: recovery, agreement, phase agreement at the full-sample k, amplitude, drift of k, effective number of competing modes (exponential of the entropy). One eighth of the lines removed at a time; lower against upper half.

**This is robustness, not replication.** Two random halves of one catalogue share its clumps. Sixty clumped catalogues without any wave are put through the same test, and only an excess over them counts.
Independent evidence comes from the holdout by region, and from section 7.

## 5. Null models

| Name | Meaning |
|---|---|
| `poisson` | historical bootstrap, fixed background |
| `resmooth` | selection-adjusted: background estimated again in every trial, highest peak over all k **and all three binnings** |
| `sources` | catalogue completeness: every source of lines keeps its own smooth density and its own sharp ends |
| `levels` | atomic structure: every (configuration, term) shifted by a normal energy, sd 8% of the median wavenumber (2,000 per cm for Fe II) |
| `cox` | clumped (log-Gaussian Cox) background. **Primary** |

* **The Cox tuning of the earlier studies is too lenient.** `fs_calibrate.py` drew 21,000 catalogues without a wave for each of three line densities. At a nominal 5% the old tuning raises a false alarm in 12 to 23% of them, at 1% in 4 to 12%.
  Six ways of tuning were compared on simulated data only. Used here: dispersion at three resolutions with each catalogue's **own** peak removed, plus noise power in four frequency bands (5 to 8% and 1.1 to 2.2%).
  An average over all settings is reported as a cautious p (below 1% false alarms at a nominal 5%, so little power).
* Because a small excess of false alarms remains, every population test compares each spectrum with **two clumped twins** that go through the same tuning (`fs_twins.py`).
* Adequate: at least 9 of 10 summaries of the data inside the central 95% of 500 simulated spectra. Two of the ten groups are also used in tuning, so this check is lenient for `cox`.
* **Stages:** 2,000, then 20,000, then 200,000 trials. The next stage runs only while fewer than 10 trials beat the data; the third only for adequate models. If fewer than 10 of 200,000 Cox trials beat a stable spectrum, it gets up to 20,000,000.
* p = (r + 1)/(N + 1), exact 95% intervals. Local: at the observed k. Global: over all k. Corrected: Holm over the 255.
* Holdout: k, phase and A learned on three of four blocks and scored on the fourth, 2,000 Cox trials.
* Power: waves of A = 0.15, 0.25, 0.40 in clumped spectra, 100 each.

A spectrum is `VALIDATED` if its Holm-corrected Cox p is below 0.01, it is stable, holds out at p < 0.05, and every other adequate model gives p < 0.01; `CANDIDATE` if Cox p < 0.01 and stable.

## 6. Physical properties (exploratory)

Rank correlations with 20,000 permutations, Holm over all tests, for best k, A, agreement of subsets of 200 lines, and Cox evidence, against: Z, mass, charge, electrons, valence electrons, open shell, orbital l, S, L, J, ionization energy,
measured fine-structure splitting (spin-orbit), levels, lines per level, effective number of transition arrays and of configurations (stand-ins for configuration interaction, which the lists do not give), share of allowed lines,
lines, coverage, sources. Within-element and isoelectronic comparisons against shuffled labels.

## 7. Frozen predictions

Tested once, by `fs_prospective.py`, on data nobody here has scanned. Each passes at p < 0.01 (0.05 shared by five). Isoelectronic sequences are treated as single clusters.

* **P1. One universal frequency (WCT candidate).** lambda = sqrt(3/2), k* = 4 pi/ln(3/2) = 30.99248. Unseen spectra score higher at k* than their twins, **and** k* beats 95% of other frequencies from 10 to 70.
  Reason to test: the 62 spectra of the earlier survey gave a combined p of 0.008 there. No equation in the WCT repositories derives k* for atoms; their own ledger calls it a numerical analogy.
* **P2. Each atom has its own note.** k, phase and A of each of the 93 other spectra, fixed from the old window (`predictions/own_notes.json`), predict its lines beyond 50,000 per cm. This is the idea that every atom has its own note and offset.
* **P3. More than clumping.** Highest peaks of unseen spectra beat those of their twins.
* **P4. Isoelectronic scaling.** Derived below. Ions of charge 3 or more with the same number of electrons have more similar curves D(k) than shuffled ones.
* **P5. Interference amplitude.** Derived below, no fitted constant. On unseen spectra with configurations for at least 80% of lines, predicted and observed A correlate after line count is removed, and the median ratio is 0.8 to 1.25.
  Secondary, P5b: the same number predicts which spectra are coherent (agreement of subsets of 200 lines).

### Derivations

**P4.** If the energies of ions with the same electrons scale as one common factor, E -> c E, then ln x -> ln x + ln c for every line. The magnitude of any sum of exp(i k ln x) is unchanged, so k and A stay the same and only the phase moves, by -k ln c.
The approximation is better at high charge, hence the limit.

**P5.** For small A the fitted wave is A = (2/N) |sum over lines of exp(i k ln x)|. Group the lines into transition arrays (same two configurations). If arrays are placed independently, their sums add with random phases:

    <A^2> = (4/N^2) * sum over arrays |sum over the lines of the array of exp(i k ln x)|^2

A spectrum made of a few narrow arrays has a large A; many broad overlapping arrays cancel each other. This is a rule for **coherence and its suppression**. The scan takes the highest of about K = 75 R/(2 pi) independent frequencies, whose median exceeds the mean by
ln(K/ln 2) in A^2. So A_max = sqrt(<A^2> ln(K/ln 2)), with <A^2> averaged over k from 5 to 80. The observed peak is not used. Within one array, spread s in ln x suppresses the wave as exp(-k^2 s^2/2), which also limits high k.
On 60 spectra already seen the median ratio is 0.99, the rank correlation 0.79 (0.62 without line count) and the scatter 0.32 in ln A. Grouping by multiplet or single line was tried there and did worse (1.35 and 2.21).
**It is ordinary wave addition. It needs no WCT and is not evidence for it.** If P5 passes and P1 to P3 fail, chance placement of arrays explains why some atoms are coherent.

### What WCT would have to add

A scale-invariant equation has solutions x^(ik) for **every** k. Boundaries select k = n pi/ln(b/a) (or 2 pi n/ln(b/a) for a closed circuit), so a frequency needs a physical ratio b/a for the atom. No WCT equation supplies one.
Torus modes N = a^2 + 2 b^2 give sqrt(6/4) only after two modes are picked by hand. Nothing here lets us predict which atom selects which mode, so only the fixed value k* can be tested.

## 8. Outcome

`FREQUENCY_LAW` if P1 or P4 passes (P4 alone is ordinary atomic scaling and is labelled so). `OWN_NOTES_CONFIRMED` if P2 passes. `COHERENCE_LAW` if P5 and P5b pass. `NO_PREDICTIVE_LAW` if none passes. Failures are reported with the same prominence as successes.
