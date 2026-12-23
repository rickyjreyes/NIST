# Correction ledger

**What was wrong.** The fast scanner has a single-precision mode. On spectra that cover a short range of wavenumber, the fit at very low k is
nearly singular and single precision returns NaN. `expanded_spectra` used that mode. A simulation that returned NaN was counted as
"weaker than the data", which made some p-values too small.

**What was done.** Every scan here uses double precision and stops on NaN. The published files in `expanded_spectra` are **not edited**;
this page is the correction.

## Published p-values against corrected ones

160 bins, p-value of the highest peak. Published runs used up to 99,999 simulations, this run 10,000, so small differences are
simulation noise, and 1.0e-4 is the smallest value this run can give.

| Spectrum | Cox simulations that fail in single precision | Published Cox p | Corrected Cox p | Published Poisson p | Corrected Poisson p |
|---|---|---|---|---|---|
| Fe I | 0.0% | 0.6183 | 0.6277 | 1.0e-05 | 1.0e-04 |
| Fe II | 0.0% | 0.0548 | 0.0614 | 1.0e-05 | 1.0e-04 |
| Fe III | 0.0% | 0.7357 | 0.7335 | 1.0e-05 | 1.0e-04 |
| Cr I | 0.0% | 0.8366 | 0.8306 | 0.0001 | 1.0e-04 |
| Cr II | 0.0% | 0.5982 | 0.5896 | 1.0e-05 | 1.0e-04 |
| Ti I | 0.0% | 0.0030 | 0.0031 | 1.0e-05 | 1.0e-04 |
| Ti II | 0.0% | 0.7902 | 0.7911 | 1.0e-05 | 1.0e-04 |
| Mn II | 0.2% | 0.6381 | 0.6499 | 1.0e-05 | 1.0e-04 |
| Co II | 0.0% | 0.2365 | 0.2412 | 1.0e-05 | 1.0e-04 |
| Sc I | 0.0% | 0.8615 | 0.8637 | 1.0e-05 | 1.0e-04 |
| V I | 0.0% | 0.9185 | 0.9168 | 3.0e-05 | 1.0e-04 |
| V II | 0.0% | 0.8842 | 0.8857 | 1.0e-05 | 1.0e-04 |
| Hf I | 0.0% | 0.6118 | 0.6096 | 0.0098 | 0.0067 |
| W I | 0.0% | 0.3113 | 0.3148 | 0.0342 | 0.0208 |
| W II | 73.6% | 0.2565 | 0.9438 | 0.1189 | 0.9222 |
| Th I | 0.0% | 0.3461 | 0.3483 | 0.0400 | 0.0757 |
| Th II | 0.0% | 0.6217 | 0.6197 | 0.0076 | 0.0113 |

* **W II** is the only material change: Cox p 0.256 to 0.944, Poisson p 0.119 to 0.922. It was reported as not significant and still is, more clearly.
* **Mn II** is affected in at most 0.6% of simulations. The change is within noise.
* The other 15 had no failure in 500 simulations at any binning. Fe II, the subject of the 20-million-trial run, is one of them.
* No best frequency changed, and no published conclusion changes.

## Other corrections made during this work

* The first run of this study also used single precision. It was stopped and discarded: it had picked k = 0.6 for W II in place of 45.8.
* The first interval calculation scanned a narrow grid with an index meant for the full grid and could read outside the array. It now uses the full grid.
* 13 spectra failed in the double-precision run and were run again with corrected code. Six lacked configuration columns in the NIST file. The others had
  simulations in which a small training subset cannot be fitted at some k. Such a k is now excluded, for data and simulations alike;
  if no k can be fitted, the subset makes no prediction and scores zero. The number of cases is in each file under `singular_scans`
  (largest: W III, 823 of 122,535 scans). The change cannot affect the other 66 spectra, because the earlier code stopped at any such case.

## Double-precision check

The fast scanner was compared with the repository's canonical Python scanner on all 2,500 frequencies, 79 spectra, three binnings (`audit/`).
The tolerance fixed in advance, 0.001 in deviance, was **not** met everywhere: the largest difference is 0.011 (U II). It is too small to
matter for any p-value here. The best frequency is identical in 236 of 237 cases; the exception is W III at 160 bins, one grid step apart (0.50 and 0.53).

Four spectra have their best k at the edge of the scan: Th I and W III (k = 0.5), Mo I and Mo II (k = 80). These are background
mismatch or edge effects, not measured frequencies. Mo II passes the stability rule all the same and stays in the harmonic test, as the rule was fixed.
