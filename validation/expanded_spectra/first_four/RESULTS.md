# Results: Fe I, Fe III, Cr I, Ti I

Rules: RULES.md (written before the scans). Primary: 160 bins, Cox background, threshold p < 0.00625.

| Spectrum | Lines | Best k (120/160/200 bins) | Peak at 160 | Q1: p at k = 31.33 | Q2: p, any k | Chance of detecting an Fe II-strength harmonic |
|---|---|---|---|---|---|---|
| Fe II (control) | 9,447 | 31.3 / 31.3 / 31.3 | 315.7 | not a test: k was chosen here | 0.056 | 50% |
| Fe I | 8,368 | 11.2 / 50.9 / 50.9 | 91.0 | 0.66 | 0.62 | 75% |
| Fe III | 1,524 | 18.7 / 35.3 / 53.0 | 54.7 | 0.25 | 0.65 | 10% |
| Cr I | 3,892 | 15.4 / 15.5 / 56.7 | 26.6 | 0.26 | 0.56 | 99% |
| Ti I | 3,551 | 39.0 / 39.1 / 39.1 | 105.0 | 0.061 | **0.0030** | 94% |

- No spectrum shares the Fe II frequency.
- Ti I passes question 2, at k = 39.1 (ratio 1.174).
- Against Poisson, all four have p of 0.00015 or less for question 2 at 160 bins.
- The Cox model resembles the data on 12 of 12 checks, except Cr I (10 of 12).
- Caution on Ti I: its tuned Cox correlation length, 0.003, is the smallest value in the frozen grid, so the
  best background may lie outside the grid. This needs checking before the result is relied on.
- The detection chance uses the question 1 test at the 0.00625 threshold, with random phase.
