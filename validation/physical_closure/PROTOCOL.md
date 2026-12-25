# Protocol: do transition groups supply the inputs of the scale–winding relation?

Starting point is the relation of R. J. Reyes, *Scale-Invariant Spectral Geometry of Curvature–Torsion Confinement* (manuscript, 24 December 2026):

```math
k_n=\frac{2\pi n}{|\beta\ln(\lambda_2/\lambda_1)|},\qquad x=C\lambda^{\beta},\qquad q=\sqrt{\lambda_2/\lambda_1}.
```

Its mathematics is taken as given and not tested again. A single regular loop cannot give an endless geometric progression of modes, so the inputs λ₂/λ₁, β and n need a physical selection. The question here is whether the groups of lines of an atom (transition arrays: all lines between two electron configurations) supply it.

Part A uses spectra that earlier studies already examined. **Whatever it shows is a description after the fact, not a prediction.** Part B is a blind test and is frozen separately before its data are downloaded.

## What is kept from earlier studies

Unchanged and not run again: universal k = 30.99248 fails (p = 0.29); the ions' own notes beyond the old window fail (0.33); the curvature–torsion energies as physical input passed 2 of 20 checks and failed the joint criterion. Also unchanged: transition groups predict k within 3% for 32% of 164 new lists (chance 4%); isoelectronic lists resemble each other (p = 0.0001); wave addition predicts strength (p = 0.00005) and coherence (p = 0.0015). Code used from them is imported, not copied.

## Part A. Examined spectra

**A1. Data.** Every NIST line list of a natural element once (`lists.csv`), with the cleaning of the full survey. Lists with at least 20 usable lines over at least 0.3 in ln E are scanned. Closed: the seven lists of the open predictions and Fe II beyond 50,000 per cm.

**A2. Frequency.** ℓ = ln E. Reference value k: highest peak of the survey's scan at 160 bins per decade, 0.5 ≤ k ≤ 80, at least three cycles in the list. Repeated with 60, 80, 120, 160, 200, 320 and 640 bins per decade, each with four shifts of the bins (0, ¼, ½, ¾ bin), and without bins, always with the same background (Gaussian, width 0.0863 in ln E). A list is called *steady* if at least 26 of these 29 values lie within 3% of the reference. Uncertainty: 100 random reweightings of the lines (exponential weights). Secondary frequencies: the next three peaks further away than 2π/R (R: length of the list in ln E).

**A3. Harmonics, without bins.** c_m = (1/N) [Σ exp(i m k ℓ) − the same for the smooth background], m = 1 to 4; r_m = |c_m|/|c_1|; ψ_m = arg c_m − m arg c_1, which does not change if all energies are multiplied by a factor.

**A4. Inputs from transition groups.** For groups a, b with N lines, mean ln E μ and width s, the two-group form of the interference law is the relation above with

```math
|\beta\ln(\lambda_2/\lambda_1)|\;\to\;\ln(E_b/E_a).
```

Pair and integer are chosen by one fixed rule that never sees the observed k: the largest expected interference term

```math
(a,b,n)=\arg\max\;N_aN_b\,e^{-k_n^2(s_a^2+s_b^2)/2}\,\big(1-e^{-k_n^2Q^2/2}\big)^2,\qquad k_n=\frac{2\pi n}{|\ln(E_b/E_a)|},\qquad \max(0.5,6\pi/R)\le k_n\le80 .
```

This is the *pair rule*. The *group rule* takes the highest point of the same law with all groups, the *line rule* the scan of all calculated lines. Energies: Hartree–Fock; Hartree–Fock corrected with the neighbour in the isoelectronic sequence (A5); measured means, which are no prediction and show how far the rule itself can go. Controls: size of the orbit, Slater's rules, hydrogen formula.

**A5. Neighbour correction.** ln E is corrected by the error of Hartree–Fock for the same group in ions of other elements with the same number of electrons: mean over those within ±4 in Z, weights f/(f+2)/ΔZ² (f lines), each error multiplied by (charge + 1)/(charge + 1 of the ion to be predicted), total shrunk by a factor per charge class that is fitted without the element. No line of the element itself is used.

**A6. Exponent.** Only the product β ln(λ₂/λ₁) can be seen in a spectrum. β is fixed by definition: 1/2 if λ is the eigenvalue of a wave operator with E ∝ √λ, 1 if x is the photon energy itself. What can be measured is whether calculated ratios have to be stretched: slope of measured on calculated ln(E_b/E_a), expected 1. Along isoelectronic sequences, the exponent p of E ∝ (charge + 1)^p of every group.

**A7. Progression or single interval.** A recurrence needs three or more groups at equal steps in ln E. Test per list: highest value of |Σ N_a exp(ikμ_a − k²s_a²/2)|²(…)² over the allowed k, against 1,000 lists of groups with the same N and s and centres drawn at random (from the ion's own smoothed distribution of centres). If centres are no more regular than random, the p-values are uniform.

**A8. Pairs.** All pairs of scanned lists: α = k_i/k_j; similarity of the harmonics (cosine between the complex vectors r_m exp(iψ_m), m = 2 to 4); similarity of D(k/k*) with the fundamental left out; similarity of the density against kℓ with the fundamental subtracted and any shift by whole cycles allowed. Predicted ratios α = (n_i/n_j) ln q_j / ln q_i from A4.

**A9. Families and templates.** For a withheld list the template is the mean structure of the other lists of its class: same electron number, same charge, same element, same type of leading pair. Lists of the same element (or, for the class "same element", of the same charge) never enter. Score: mean similarity with the own template minus that with templates of exchanged classes. Classes found from the data (average-linkage clustering) are compared with those found in null catalogues.

**A10. Null catalogues.** The complete chain from the scan to the classes is run on catalogues without any wave: (i) clumped lines (log-Gaussian Cox process with the strength and range of every list), (ii) clusters of lines with random centres (Neyman–Scott process with the number and widths of the list's own groups). Completeness: only lines with an observed wavelength; the stronger half; all lines that the levels of a list allow, listed or not.

**A11. Counting.** p-values of all tests of Part A are corrected together (Holm). Lists of the same isoelectronic sequence are copies of each other to a large part, so exchanges keep sequences together.
