# Protocol addendum: harmonic selection audit

Written while the corrected (double-precision) run was in progress. `PROTOCOL.md` is unchanged and its primary test stands.

**Already seen:** everything listed in PROTOCOL.md section 0, plus the partial results of the first, single-precision run, which
was stopped (23 of the 25 Tier A spectra and I I), and log lines only from the corrected run. No harmonic statistic has been computed.

## A. Numerical audit

Every spectrum, 120/160/200 bins: (1) the double-precision kernel against the canonical Python scanner, full curve, tolerance 1e-3 in
deviance; (2) share of non-finite single-precision scans under Cox, 500 simulations; (3) flag best k < 5 or within 1 of 80 as a boundary
solution; (4) the published `expanded_spectra` p-values against the corrected ones. The published files are not edited.

## B. Stable frequencies

Existing rule (`math` PR 124, `calc/frozen.py`), unchanged: max - min of best k over the three resolutions <= 2 max(sigma_k), and k > 5,
with sigma_k the overdispersion-scaled 68% profile half-width, at least half a grid step. Stable means reproducible across binnings. It does
not mean significant.

## C. Registered prediction H_CLE8 (`math` PR 124, section 8)

k* = 4 pi / ln(3/2) = 30.99248336. A spectrum counts if it is (i) stable, (ii) significant against Cox at the PR 12 threshold corrected for
the number of spectra examined, (iii) not previously scanned. It supports H_CLE8 if |k - k*| <= 2 sigma_k and refutes it as universal otherwise.

* PR 12 used 0.05 / (2 questions x 16 spectra). The new spectra number 62, so the threshold is 0.05 / 124 = 4.03e-4, free-frequency p at 160 bins.
* A new spectrum with p <= 0.002 from the standard run is rerun with 100,000 simulations, because the standard run cannot resolve the threshold.
* The 17 earlier spectra are reported but cannot confirm.
* Fixed-frequency p at k*, free-frequency p, agreement, phase stability and survey-wide significance (Bonferroni, and Fisher's combination) are reported separately.

## D. Harmonic map

`geometry_of_resonance/SM_Spectrum/_map.py` evaluates a fitted **mass** formula at h = n/j, n = 1..123, j = 1..6, h >= 1. It
contains no frequency, so k = k0 h is an added hypothesis. The nearest existing statement is the ledger entry nu_n = n nu_1 or nu_1/n, labelled
HYPOTHESIS. Families, fixed here:

| Family | h | Origin |
|---|---|---|
| full map | n/j, j <= 6, h >= 1 | `_map.py` |
| harmonics | n | ledger |
| subharmonics | 1/j, j <= 6 | ledger |
| odd, even | odd n; even n | requested; no WCT source found |
| half-integer | n + 1/2 | loop with a sign flip (Moebius or double cover); standard mathematics, no WCT source found |

* **Score.** Sum over stable spectra of ln[mean over levels of Normal(k_i; k0 h, sigma_i) x 75], levels restricted to 5 < k < 80.
  A dense family spreads its probability thinly, so flexibility is penalized. 1% of the probability is uniform. sigma_i is the larger of the
  profile sigma_k and the Cox 68% half-width.
* k0 is maximized over [5, 80]; also reported at k0 = k*, where nothing is fitted.
* **Null.** The same maximization over k0 and all families, on frequencies drawn from each spectrum's own Cox simulations (k > 5), 10,000 draws.
* **Generic control.** 1,000 random level sets with the same number of levels in the same range as the best family. WCT-specific information
  requires beating 95% of them.
* **Power.** The same test on simulated stable sets that truly follow each family, at random k0.
* Sensitivity: all Tier A spectra instead of stable ones; profile sigma only.

## E. Comparison of hypotheses

Leave-one-out log score per stable spectrum, relative to H1 (each spectrum has its own k: uniform on 5 to 80).

* H2: Normal(k*, sigma_i). H3: family and k0 fitted without the scored spectrum. H4: linear regression of k on one property, property
  chosen without the scored spectrum. All mixed with 1% uniform (H4 residual spread from the training set).
* p-values from the same Cox-drawn frequencies as in D.
* H0 is judged by the primary test and the free-frequency test.
* Properties added to PROTOCOL.md section 5: spin multiplicity and L of the ground term. Selection rules: best k of the delta J = -1, 0, +1 lines
  separately, stable spectra only, descriptive.

Every fitted k0, family or property is exploratory.

## F. Classification

First rule that applies:

1. `PHYSICAL_SELECTION_RULE_DERIVED`: H4 beats H1 at p < 0.01 and a derivation from an existing equation fixes the relation. Without the derivation this label is not available.
2. `HARMONIC_FAMILIES_SUPPORTED`: D passes at p < 0.01, beats 95% of generic sets, and H3 beats H1 out of sample.
3. `GEOMETRIC_RECURRENCE_SUPPORTED`: at least one new spectrum supports H_CLE8 and none refutes it.
4. `SYSTEM_SPECIFIC_SPECTRAL_STRUCTURE`: at least one spectrum passes the primary test of PROTOCOL.md.
5. `NO_REPRODUCIBLE_ORGANIZATION`: none of these, and the power in D is at least 80% for the full map and for harmonics.
6. `INSUFFICIENT_EVIDENCE`: otherwise.

The GWTC, CMS and LHCb extension is attempted only under outcome 1 or 2.
