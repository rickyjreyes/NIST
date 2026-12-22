# Results of the expanded test

Rules: RULES_EXPANDED.md. 160 bins, Cox background, threshold p < 0.00156. No spectrum passes either question.

| Spectrum | Lines | Best k (120/160/200) | p at 31.33 | p any k | Poisson p any k | Chance of detecting an Fe II-strength harmonic | Cox checks passed (of 12) |
|---|---|---|---|---|---|---|---|
| Fe II (control) | 9,447 | 31.3 / 31.3 / 31.3 | not a test | 0.0548 | 0.00001 | 27% | 12 |
| Fe I | 8,368 | 11.2 / 50.9 / 50.9 | 0.6552 | 0.6183 | 0.00001 | 58% | 12 |
| Fe III | 1,524 | 18.7 / 35.3 / 53.0 | 0.3357 | 0.7357 | 0.00001 | 2% | 12 |
| Cr I | 3,892 | 15.4 / 15.5 / 56.7 | 0.4375 | 0.8366 | 0.00011 | 73% | 12 |
| Ti I | 3,551 | 39.0 / 39.1 / 39.1 | 0.0601 | 0.0030 | 0.00001 | 86% | 12 |
| Ti II | 1,578 | 16.0 / 66.3 / 66.2 | 0.4413 | 0.7902 | 0.00001 | 1% | 12 |
| Cr II | 3,898 | 19.1 / 19.2 / 23.8 | 0.5507 | 0.5982 | 0.00001 | 1% | 12 |
| Mn II | 2,584 | 14.9 / 15.1 / 23.6 | 0.6884 | 0.6381 | 0.00001 | 0% | 12 |
| Co II | 2,450 | 30.2 / 30.2 / 30.2 | 0.1350 | 0.2365 | 0.00001 | 0% | 10 |
| Sc I | 1,751 | 14.8 / 26.2 / 26.1 | 0.6891 | 0.8615 | 0.00001 | 8% | 10 |
| V I | 3,663 | 14.9 / 35.6 / 74.8 | 0.5265 | 0.9185 | 0.00003 | 50% | 12 |
| V II | 2,751 | 16.5 / 16.5 / 45.5 | 0.6010 | 0.8842 | 0.00001 | 10% | 12 |
| Hf I | 5,102 | 16.8 / 27.7 / 27.7 | 0.2354 | 0.6118 | 0.00984 | 100% | 12 |
| W I | 6,840 | 16.7 / 73.3 / 73.4 | 0.6184 | 0.3113 | 0.03419 | 100% | 11 |
| W II | 2,604 | 21.6 / 45.8 / 67.2 | 0.4312 | 0.2565 | 0.11892 | 100% | 8 |
| Th I | 12,252 | 0.5 / 0.5 / 0.5 | 0.9009 | 0.3461 | 0.03999 | 100% | 8 |
| Th II | 6,230 | 20.8 / 49.8 / 49.7 | 0.4045 | 0.6217 | 0.00763 | 100% | 12 |

- The simulation floor is p = 0.00001.
- Ti I: p = 0.0030 passes the earlier 0.00625 threshold but not this one. Over its five best Cox settings p runs from 0.0008 to 0.032, so it is not robust.
- W II and Th I: the Cox model is more uneven than the data (8 of 12 checks) even at the lowest strength allowed (0.15). Neither beats the 0.00156 threshold against Poisson either.
- The detection chance uses question 1 at the 0.00156 threshold, with random phase.
