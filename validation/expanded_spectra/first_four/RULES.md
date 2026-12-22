# Rules for the four-spectrum test (written before any scan)

Spectra: Fe I, Fe III, Cr I, Ti I, from the repository's existing `data/*_lines.csv`.
Control: Fe II, must reproduce the published result (peaks 355.7 / 315.7 / 259.2; Cox: about 5.6% at 160 bins).

**Scan.** Unchanged frozen procedure: ln(wavenumber), 120/160/200 bins over each spectrum's own range,
Gaussian background of 6 bins, 2,500 k values from 0.5 to 80. 160 bins is primary.

**Question 1, same frequency?** Improvement at the fixed Fe II value k = 31.3265.
**Question 2, any strong peak?** Highest improvement at any k.

**Backgrounds.** 100,000 simulations each of Poisson and Cox. Cox is tuned to each spectrum with the
same grid and method as for Fe II, after removing that spectrum's own best harmonic.

**Decision.** Based on Cox only, at 160 bins. Eight tests, so p < 0.05/8 = 0.00625 counts as significant.
"Shares the Fe II frequency" needs both: question 1 significant, AND best k within 1.0 of 31.33 at all
three resolutions. Poisson results are reported but decide nothing.

**Also reported.** How often a harmonic of Fe II's strength (0.26) at k = 31.33 would be detected under Cox
(2,000 injections); whether the Cox model resembles the data (12 checks); and, as a sensitivity check only,
the best k over the common range 5,722 to 49,970 per cm. All results are reported, including misses.
