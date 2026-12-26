# Log-periodic structure in atomic line lists: a survey of 255 NIST spectra with frozen predictions

*Draft. Authors, affiliations and acknowledgements to be added. Not submitted or deposited anywhere.*

## Abstract

The density of the Fe II lines in the NIST Atomic Spectra Database, plotted against the logarithm of wavenumber, contains an oscillation of frequency k = 31.3 that never arose in 20 million simulations of independent random lines. We ask whether such oscillations are a
property of atoms. We scanned all 255 NIST spectra with at least 200 catalogued lines (230,219 usable lines). Of these spectra, 161 had never been scanned. We tested five predictions that were fixed before those lists were downloaded. A universal frequency,
k* = 4π/ln(3/2) = 30.99, is not found (p = 0.29; a wave of relative amplitude 0.15 would have been found in 86% of trials). The frequency and phase of an atom do not continue beyond the range in which they were measured (p = 0.33; at half strength, 90% of trials would have found it).
Once the clumping of spectral lines is included in the noise model, no single spectrum is significant at 0.01 after correction and also passes a holdout test. The strongest cases, Pt VI to Pt VIII, are reproduced by three or four smooth groups of lines, 6s-6p and 5d-6p. Two predictions pass.
Highly charged ions with the same number of electrons have weakly similar frequency curves (p = 0.0001), as a common scaling of energies implies. The amplitude of the strongest oscillation follows, without a fitted constant, from adding the transition arrays with random phases (median ratio 0.92, p = 0.00005 in 128 unseen spectra),
and the same number indicates which spectra are coherent (p = 0.0015). Oscillations of this kind are what interference between a limited number of transition arrays looks like. One spectrum, Zr I at k = 45.2 (p = 0.041 after correction), stays open.

## 1. Introduction

A scale-invariant system can show structure that repeats in the logarithm of a variable. Line lists of complex atoms are a natural place to look, because they hold thousands of positions known to a few parts per million. In Fe II such a pattern is stable under changes of bin width, and in 20 million simulated
spectra of independent lines none is as strong [1]. This excludes independent lines. It does not say what replaces them. Lines are not independent: they come in multiplets and transition arrays, and any clumped set of points has peaks in its spectrum.

Three candidate restrictions or explanations make different predictions. (i) A particular fixed-frequency model gives one frequency in all atoms; this is not required by a universal governing mechanism. (ii) A specific persistent-frequency model assigns each atom its own frequency that continues outside the range where it was measured. (iii) The pattern reflects the placement of a finite number of line groups, with strength calculable from the groups. We test these candidates on every eligible NIST spectrum. See [RESEARCH_SCOPE.md](../../RESEARCH_SCOPE.md) for the distinction between these historical tests and the broader variable-scale question; their frozen outcomes are unchanged.

## 2. Data

We read the line counts of all 118 elements from the NIST database [2]: 1,079 spectra of natural elements with 296,998 lines, of which 255 have at least 200 lines. All 255 were downloaded, except the Fe II lines beyond 50,000 cm⁻¹, which stay reserved for a future test. We removed lines that share a
listed wavenumber (14,476) and the outer 0.5% at each end (2,094). Ionization stages were never combined. Of the 255 spectra, 242 keep at least 200 lines and enter the tests.

## 3. Method

**Scan.** With ℓ = ln(wavenumber), counts in bins of ℓ are described by a Poisson model with mean μ₀(ℓ) exp[c + A cos(kℓ + φ)], where μ₀ is the histogram smoothed with a Gaussian of 6 bins. The statistic is the largest gain in deviance over a grid of up to 2,500 values of k up to 80, with at least three cycles in the window. We use
120, 160 and 200 bins per decade and call a frequency stable if the three agree within 2%.

**Noise.** The primary null is a log-Gaussian Cox process: the smooth density multiplied by random clumps, whose strength and length are tuned per spectrum. Tuning matters. A version used earlier raised false alarms in 12 to 23% of wave-free catalogues at a nominal 5%, because the peak under test was part of the tuning data.
We remove each catalogue's own peak and also match the noise power in four frequency bands, which gives 5 to 8% (Figure 1). Other nulls: independent lines; independent lines with the background estimated again and three binnings searched; one density per literature source, for completeness; and terms shifted at random, for level structure.
A model counts only if at least 9 of 10 summaries of the data fall within its central 95%.

**Twins.** For each spectrum two wave-free copies go through the whole procedure, tuning included. Population tests compare spectra with their copies, using isoelectronic sequences as clusters.

**Monte Carlo.** 2,000 to 200,000 trials per model, going on while fewer than 10 trials exceed the data, and up to 20,000,000 for the strongest case; 38.4 million in total. p = (r + 1)/(N + 1), Holm correction over spectra.

**Predictions.** Fixed on 60 to 94 spectra scanned earlier and committed to a public repository before the unseen lists were downloaded:

* *P1:* unseen spectra score higher than their copies at k* = 4π/ln(3/2), and k* beats 95% of other frequencies.
* *P2:* k, phase and amplitude measured below 50,000 cm⁻¹ predict the lines above it.
* *P3:* peaks of unseen spectra are higher than those of their copies.
* *P4:* if the energies of two ions differ by a common factor c, every ℓ moves by ln c, so |Σ exp(ikℓ)| is the same at all k. Ions of charge 3 or more with the same number of electrons should have similar curves.
* *P5:* if transition arrays a, with line sums Sₐ(k) = Σ exp(ikℓ) over the lines of the array, add with random phases, then A² has the mean (4/N²) Σₐ |Sₐ(k)|², N being the number of lines. The scan picks the highest of about K = 75R/(2π) independent frequencies, R being the length of the window, which multiplies A² by ln(K/ln 2). Nothing is fitted.
  *P5b:* spectra with a larger predicted amplitude are more coherent, meaning that disjoint random subsets of 200 lines give the same frequency.

Each passes at p < 0.01.

![Figure 1](figures/fig9_calibration.png)

**Figure 1.** False alarms of six ways to tune the clumped noise model, on 21,000 wave-free catalogues at each of three line densities.

## 4. Results

### 4.1 Predictions

![Figure 2](figures/fig5_predictions.png)

**Figure 2.** Left: mean score of 147 unseen spectra at each frequency. Centre and right: p-values of the real spectra (blue) and of their copies (grey).

| | Spectra | Result | p | Pass |
|---|---|---|---|---|
| P1 universal frequency | 147 | above 63% of other frequencies | 0.29 | no |
| P2 own frequency goes on | 35 | none below 0.05 | 0.33 | no |
| P3 more than clumping | 148 | 14 below 0.05 | 0.034 | no |
| P4 isoelectronic similarity | 93 | mean correlation 0.12 against 0.05 | 0.0001 | yes |
| P5 amplitude from arrays | 128 | partial rank correlation 0.57, median ratio 0.92 | 0.00005 | yes |
| P5b coherence from arrays | 63 | partial rank correlation 0.37 | 0.0015 | yes |

Checks made after the result: P1 would have passed in 86% of trials for a universal wave of A = 0.15 and in 31% for A = 0.10. P2 would have passed in all trials at full and 90% at half amplitude. P4 is absent in the copies (p = 0.78, 0.35) and remains when labels are exchanged only between ions with windows of similar
length (p = 0.0002).

![Figure 3](figures/fig4_interference.png)

**Figure 3.** Amplitude found by the scan against the amplitude expected if transition arrays add with random phases. No constant is fitted. The scatter is a factor of 1.4.

### 4.2 Single spectra

![Figure 4](figures/fig1_significance.png)

**Figure 4.** Ordered p-values of 242 spectra. The copies were simulated 2,000 times each, so theirs stop at 0.0005.

Independent lines are rejected at 3 sigma in 159 of 242 spectra, so that test does not single out Fe II or any other atom. Against clumped lines 9 spectra are below 0.01, where the copies lead us to expect about 5. Eight are stable (Table 1). None is below 0.01 after correction and also passes the holdout test, in which k, phase and amplitude
are learned on three quarters of the range and scored on the rest.

Pt VIII shows why the size of a deviation is not enough. None of 20 million clumped spectra matches it, nominally more than 5 sigma. But the clumped model fails its adequacy check there, the wave does not predict lines held back (p = 0.95), and the pattern has an ordinary origin.

**Table 1.** Stable spectra with p < 0.01 against clumped lines.

| Spectrum | Lines | k | Cycles | p | Corrected | Holdout p | Model adequate | Remark |
|---|---|---|---|---|---|---|---|---|
| Pt VIII | 353 | 15.93 | 3.4 | below 1.8 x 10^-7 (0 of 20,000,000) | 1.2 x 10^-5 | 0.95 | no | three groups of lines |
| Pt VII | 759 | 17.04 | 3.6 | 4.1 x 10^-5 (80 of 2,000,000) | 0.0098 | 0.99 | no | three groups of lines |
| Zr I | 455 | 45.23 | 9.5 | 0.00017 (33 of 200,000) | 0.041 | 0.001 | yes | open, see below |
| Pt VI | 1,387 | 18.70 | 3.8 | 0.00053 (105 of 200,000) | 0.13 | 0.22 | no | three groups of lines |
| Hg II | 546 | 32.89 | 13.0 | 0.0018 (35 of 20,000) | 0.43 | 0.01 | yes |  |
| Nb I | 505 | 25.89 | 5.5 | 0.002 (39 of 20,000) | 0.47 | 0.88 | no | no level assignments |
| Ca III | 667 | 30.98 | 19.0 | 0.0055 (10 of 2,000) | 1 | 0.44 | yes | partly from line groups |
| Kr III | 838 | 17.68 | 8.1 | 0.0055 (109 of 20,000) | 1 | 0.016 | yes |  |

*Platinum.* Pt IV to VIII contain two groups of lines, 6s-6p and 5d-6p, with a gap between them, and the first group is double (Figure 5). If each group is replaced by at most two smooth bumps, the scan returns the observed k in 89 to 100% of simulations. The oscillation measures the distance between three groups; it does not repeat. The decrease of k from 23.5 to 15.9 along
the sequence follows the drift of these groups with charge.

![Figure 5](figures/fig11_platinum.png)

**Figure 5.** Lines of Pt IV to Pt VIII and the crests of the fitted wave.

*Zr I.* k = 45.2 is stable in bin width, in both halves of the range and when any eighth of the lines is removed, and it passes the holdout test (p = 0.001). After correction p = 0.041. The list has 455 lines from one source and no level assignments. Among 242 spectra one such case is not surprising, but it is the natural target for a test with an independent list.

*Fe II.* Over its full range p = 0.31 against clumped lines; in the original window, 0.23. The frequency is recovered from half of the lines because the list is long: two sets of 4,000 lines agree in 99% of cases, two sets of 200 in 6%. In Pr II, Pt VII, Zn I and Ga IV sets of 200 lines agree in more than 90%.

### 4.3 Atomic properties

The best frequency falls with atomic number (rank correlation −0.45) and the amplitude with the number of lines (−0.54), but wave-free copies show most of these trends, which reflect the length and span of the lists. With line count and span removed, k still rises with the effective number of transition arrays (0.35, p = 0.037 corrected) and falls with fine-structure splitting
(−0.34, p = 0.045). Both are exploratory. The best frequency of an ion does not predict that of the next ionization stage.

![Figure 6](figures/fig6_periodic.png)

**Figure 6.** Best frequency, amplitude and coherence for the largest spectrum of each element.

## 5. Discussion

The survey rules out the two simplest readings of the Fe II pattern as a law: one frequency shared by atoms with an amplitude of 0.15 or more, and a private frequency that continues outside the measured range. What remains is interference. A list with a few narrow arrays has one strong peak that survives when the list is divided; a list with many broad arrays, such as Th I, has many
weak ones that compete. Fe II is 1.7 times as strong as this rule predicts, within the spread of other atoms.

Scale invariance alone cannot do better. An equation without a scale has solutions x<sup>ik</sup> for every k, and a boundary condition selects k = nπ/ln(b/a), so a prediction needs a ratio b/a from atomic physics. Wave Confinement Theory, which motivated k*, does not supply this ratio for atoms at present. Such a relation would be testable with the material published here, if it
were written down first.

**Limitations.** For a single spectrum the clumped null has little power: a wave of A = 0.4 is found at p = 0.01 in 10% of cases (median). NIST lists reflect what has been observed and classified. The platinum analysis was designed after seeing the lists. The false-alarm rate at 1% is 1.1 to 2.2%, which is why population tests use copies.

## 6. Conclusion

No NIST spectrum provides validated evidence for a log-periodic law, and neither a universal nor a persistent private frequency is found. The amplitude and coherence of the observed oscillations follow from ordinary addition of transition arrays. An independent, classified line list of Zr I, and the reserved Fe II lines beyond 50,000 cm⁻¹, are the next decisive tests.

## Data and code

Everything is in `validation/full_survey`: raw lists with checksums, frozen protocol, code, results of all spectra, simulation counts, tests, and machine-checked proofs of the identities behind P4 and P5. Deviations from the protocol are listed in `REPORT.md`, section 9.

## References

1. Earlier studies in this repository: `validation/extreme_tail_20m`, `validation/atomic_signatures`, `validation/configuration_selection`; doi:10.5281/zenodo.20435463.
2. A. Kramida, Yu. Ralchenko, J. Reader and NIST ASD Team, *NIST Atomic Spectra Database*, https://physics.nist.gov/asd, retrieved 23 December 2026, doi:10.18434/T4W30F.
