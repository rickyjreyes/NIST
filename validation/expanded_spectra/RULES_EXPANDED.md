# Rules for the expanded test (written before any scan of the new spectra)

Known at this point: line counts of all candidates, the earlier four-spectrum results, and the historical best k of Ti II, Cr II, Mn II, Co II.

**Selection.** Every candidate with at least 1,000 lines between 200 and 2,000 nm. Candidates: neutral and singly
ionized Sc, V, Zr, Nb, Mo, Ru, Rh, Pd, Hf, Ta, W, Re, Os, Ir, Ce, Nd, Sm, Eu, Gd, Dy, Er, Th, U; neutral H, He, Li, Na, Mg, Ca, Mn;
plus the spectra already in the repository.
- New: Sc I, V I, V II, Hf I, W I, W II, Th I, Th II.
- Never tested against Cox: Ti II, Cr II, Mn II, Co II.
- Retested with the wider background: Fe I, Fe III, Cr I, Ti I.
- Control, not a test: Fe II.

**Scan.** Unchanged: 120/160/200 bins, 160 primary, 2,500 k values from 0.5 to 80.

**Wider Cox background.** Strength 0.15 to 1.20 (was 0.15 to 0.65); correlation length 0.001 to 0.5 (was 0.003 to 0.3).
100,000 simulations each.

**Decision.** 16 spectra x 2 questions = 32 tests, so p < 0.05/32 = 0.00156, Cox, 160 bins.
"Shares the Fe II frequency": question 1 significant AND best k within 1.0 of 31.33 at all three resolutions.
"Strong peak": question 2 significant.
Ti I is also reported against its earlier threshold, 0.00625.

**Robustness.** Any spectrum below 0.00625 on either question is rerun with the five best-fitting Cox settings
(20,000 simulations each). It is called robust only if the largest of the five p-values is still below the threshold.
All results are reported, including misses.
