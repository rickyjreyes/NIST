# Protocol of the new tests

Scope: [`RESEARCH_SCOPE.md`](../../RESEARCH_SCOPE.md). Committed before the new data were opened.

**What is left to open.** All 1,072 line lists of NIST have been used. Of the 108 ions reserved until now, 21 were opened in the earlier blind test. The other 87 have 2 to 5 known levels each and cannot give a frequency. *New* atomic data therefore exist only in other catalogues, which hold the same atoms. New systems are molecules.

## Part A. Fe II in another catalogue

**A1. The author's protocol**, written on 4 October 2026 and never run: [`INDEPENDENT_ATOMIC_REPLICATION_V1.md`](author_protocols/INDEPENDENT_ATOMIC_REPLICATION_V1.md). k = 31.3265306122449 fixed, Kurucz `gfall.dat`, 5,000 Poisson lists, pass at p ≤ 0.05. It is run with the author's own script, unchanged. The file is hashed and the hash committed before it is read. Source: `http://kurucz.harvard.edu/linelists/gfall/gfall.dat`, dated 19 September 2012, the date the protocol names.

**A2. The author's second protocol**, also never run: [`RESOLUTION_INVARIANT_PROTOCOL_V1.md`](author_protocols/RESOLUTION_INVARIANT_PROTOCOL_V1.md). It uses the NIST list that is already known. It tests robustness, not replication.

**Added here** (`cr_kurucz.py`), because lines in independent positions are a null that Fe II is known to violate:

| | Statement | Null |
|---|---|---|
| K2 | The deviance at the same fixed k is higher than in clumped lists | 20,000 log-Gaussian Cox lists, clumps fitted with the list's own peak removed (`../full_survey`) |
| K3 | The same with the lines that NIST does not list (no NIST line within 0.1 per cm; at least 500 needed) | same |

**Reading, fixed now.** Kurucz's energies are measured levels of the same ion, largely the same measurements. A pass of A1 is expected for any catalogue of the same atom. It shows that NIST's selection of lines does not make the frequency, no more. K3 is the strictest of the three: other lines, same levels.

## Part B. Molecules nobody here has opened

**B1. Molecules.** 177 pairs of atoms (`cr_potential.py`): 40 elements with Cl, Br, I and S, light ones with N and C, and 24 heavier pairs of equal atoms. In addition the 61 molecules whose predictions were frozen on 26 December (`../scale_relations/predictions.csv`) and for which the WebBook has no constants.

**B2. Data.** Constants ω, ωx, B, α, D of the electronic ground state. First the NIST Chemistry WebBook, with the corrected reader of `../scale_relations/sr_read.py`; if it has none, the table of diatomic constants of the NIST Computational Chemistry Comparison Database (`expdiatomicsx.asp`). Needed: ω, B, α. Lists of lines, grid, statistic: as in `../scale_relations/PROTOCOL.md`, Part B.

**B3. Predictions,** frozen by hash. *Direct:* B3LYP/def2-TZVP and the radial equation, no spectroscopic number. *Generic:* mean measured curve of the molecules examined earlier (hydrides for hydrides, all others for the rest); what one predicts without knowing which molecule it is. *Isotope:* hydride constants and masses.
*One pair:* line groups are the lines with the same change of v, energies from the direct calculation; pair and whole number from the rule of `../physical_closure`, unchanged.
*Fundamental:* k = 2π/ln q for the two groups with the most lines, no whole number.
*Loop:* modes of a circular loop, H = −∂ₛ² + ⅔(κ² + τ²), E = √λ, weights 1/E. The size drops out, so nothing is adjusted. *Ladder:* the same loop without the curvature term, which is the row of whole numbers 1, 2, 3 …

**B4. Endpoints.** Holm correction over all of B4 together with K2 and K3, 5%.

| | Statement | Null | Speaks for |
|---|---|---|---|
| V1 | *Direct* curves match better than exchanged ones | exchange **within a class** (chlorides with chlorides …), 200,000 | conventional |
| V2 | *Direct* k within 3%, more often | same | conventional |
| V3 | *Direct* matches better than *generic* | signs, by molecule | conventional, beyond what all molecules share |
| V4 | The molecule nearest in calculated ω/B has a more similar curve than the one nearest in reduced mass | signs | the ratio as the governing quantity; seen after the fact in the first set |
| V5 | *Isotope* beats the unchanged hydride (new deuterides; at least 6 needed) | signs | conventional |
| W1 | *One pair*: k within 3% more often than exchanged | exchange within a class | relation with one ratio and one whole number |
| W2 | *Fundamental*: the same | same | k = 2π/ln q |
| W3 | *Loop* matches, and the match is lost when its k axis is stretched by 0.8, 0.9, 1.1, 1.2 | signs | WCT operator as source |
| W4 | *Loop* matches better than *ladder* | signs | the curvature term itself |
| W5 | *Loop* explains part of the curve that *direct* does not (partial correlation, minus stretched) | signs | WCT beyond conventional physics |

**B5. Reading.** WCT-specific information needs W3, W4 and W5. W1 or W2 alone supports the relation with conventional inputs. If V1 to V3 pass and W1 to W5 fail, the frequencies are ordinary molecular physics as far as these data can tell.
The assignment "photon energy = √λ of one loop" is ours; the manuscript does not name an observable for molecules. A failure of W3 to W5 is a failure of this assignment, not of the theorems.

**B6. What the examined molecules lead us to expect** (102, development only): direct 0.93 and 75%; one pair 11%; fundamental 0%; loop 0.03, ladder 0.49, loss by stretching −0.13, partial −0.04. So W2 to W5 are expected to fail. They are tested because they are the only WCT-specific statements available, and new data could contradict the expectation.

**B7. Order.** Protocol and code; predictions with hashes; download; constants; one evaluation. Each step is a commit of its own.

**B8. Code and power** (written while part A ran and before any molecule was opened). `cr_blind.py` and `cr_models.py` compute the endpoints; `python cr_blind.py develop` gives the numbers of B6 and what the test can see. A curve in which the loop makes up 20% and conventional physics 80% is found by W3 and W5 with 40 molecules in practically every trial. W5 finds 10%. W4 needs about 50%. The exchange within a class is a hard control: molecules of one class resemble each other, so chance is 0.83 for V1 and 47% for V2 on the examined molecules.
Kinds with fewer than 3 molecules are left out of V1, V2, W1 and W2. In V4 only molecules count whose two nearest neighbours differ. A missing D is set to 4B³/ω², and so is a D more than 100 times larger; a missing ωx is zero.

**B9. Reading of the data** (after the download, before any k was calculated; the endpoints above are unchanged). [`cr_read.py`](cr_read.py) found complete constants for 86 molecules: 84 of the 175 new ones (70 WebBook, 14 CCCBDB) and 2 of the 61 older ones (CCCBDB). All readings were checked by eye. For ZnS the CCCBDB prints B = 0.0038 cm⁻¹ with α = 0.0011 cm⁻¹. B must be wrong, since α/B is 280 parts in a thousand instead of 2 to 15. The rules have no clause for this, so ZnS stays in the evaluation as printed, and the result without ZnS is given next to it. The second program (`cr_verify.py`) was committed before the constants were read.
