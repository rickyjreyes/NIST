# Molecules: the frozen test

**Ordinary quantum mechanics predicts the recurrence of molecules it has not seen. The single-pair rule and the WCT loop do not.** On 86 newly opened molecules three of the four conventional endpoints passed, and all five endpoints for one pair and for the loop failed.

Protocol: [`BLIND_VALIDATION_PROTOCOL.md`](BLIND_VALIDATION_PROTOCOL.md), part B. Result file: [`results/blind.json`](results/blind.json). Each molecule: [`molecules.csv`](molecules.csv).

## 1. What happened to the 177

| | Molecules |
|---|---|
| Registered | 177 |
| Predicted and frozen | **175** |
| No prediction possible | 2: K–S (the solver found no complete set of levels) and Cd–Cd (hardly bound in this theory) |
| Complete constants exist in the sources | **84** |
| Constants missing or incomplete | 91 |
| Evaluated in addition: frozen on 26 December, constants found only now | 2 of 61 |
| **Evaluated** | **86** |

**Order of the steps**

| Step | Commit | Time (UTC) |
|---|---|---|
| Protocol | `436e3ae` | 27 December |
| Predictions, with hashes of all files | `0defb24` | 27 December, 23:43:52 |
| Second program | `5783a01` | 23:55:41 |
| Constants read, list of readings, before any k | `04ebfd0` | 23:59:56 |
| Result, evaluated once | `81560d4` | 28 December, 00:00:29 |

* **No overlap** with the 102 molecules or the 10 isotope pairs of [`../scale_relations`](../scale_relations/REPORT.md).
* **No partial opening.** The WebBook pages of the 61 older molecules were opened on 26 December and had no constants. Their two values now come from the CCCBDB, which had not been opened.
* **Changes after the first protocol:** B8 (code, power) before the download and B9 (reading) after it, before any k. Neither changes the list, a prediction, a limit or a statistic.
* **What "blind" cannot mean here.** The constants are public and decades old. Blind means that this program never used them. The theory (B3LYP) was developed on molecules in general, some of which may be among these.
* The commit times are those of this machine. The pushes to GitHub are an independent witness.

## 2. Result

p corrected: Holm over eleven tests, as registered: V1 to V4, W1 to W5 and the two Kurucz tests K2 and K3. V5 had too few molecules and was not tested.

| | Endpoint | n | Value | By chance | p | Corrected | |
|---|---|---|---|---|---|---|---|
| V1 | Calculated curve agrees | 82 | **0.926** | 0.876 | 5·10⁻⁶ (0 of 200,000) | 5·10⁻⁵ | **pass** |
| V2 | Calculated k within 3% | 82 | **88%** | 80% | 0.0005 | 0.005 | **pass** |
| V3 | Better than the typical curve of earlier molecules | 86 | +0.0006 | 0 | 0.46 | 1 | **fail** |
| V4 | Nearest in ω/B beats nearest in mass | 75 | +0.039 | 0 | 0.0006 | 0.005 | **pass** |
| V5 | Isotopes | 0 | – | – | – | – | not tested: no new deuteride has constants |
| W1 | One pair and a whole number, k within 3% | 82 | 24% | 21% | 0.029 | 0.23 | **fail** |
| W2 | k = 2π/ln q | 82 | 0% | 0% | 1 | 1 | **fail** |
| W3 | WCT loop beats the loop with stretched k | 86 | −0.138 | 0 | 1 | 1 | **fail** |
| W4 | Term ⅔(κ² + τ²) beats no term | 86 | −0.598 | 0 | 1 | 1 | **fail** |
| W5 | Loop adds to the calculation | 86 | −0.025 | 0 | 0.99 | 1 | **fail** |

Chance is high because the exchange stays within a class, for example chloride with chloride. That is the hard comparison: it asks for the individual molecule.

## 3. Reading it

* **V3 is a real limit.** New molecules are nearly all heavy and resemble each other. A typical curve of the earlier ones fits as well as the calculation (0.926 and 0.926). For the *position* of the highest peak it is no use: 12% against 87%.
* **V4 supports the relation between scales.** Molecules with equal ω/B have equal curves, also in the new set. The relation is a consequence of rotation and vibration.
* **W1 is conventional too.** Its pair comes from calculated molecular energies. It would not have counted for WCT alone.
* **W3 to W5 are no near misses.** The loop is worse than the same loop with a wrong scale. A test with 40 molecules finds a loop that makes up 10% (W5), 20% (W3) or 50% (W4) of the curve. These numbers were calculated beforehand.
* **What W3 to W5 test:** a circle with the term ⅔ and modes n = 1, 2, 3 …, chosen by us because WCT names no curve for a molecule. Their failure excludes this candidate, not every curve.

## 4. Checks

| Check | V1 | V2 (p) | V4 (p) | W3 |
|---|---|---|---|---|
| All 86 | 0.926 | 0.0005 | 0.0006 | −0.138 |
| Without ZnS (printed B is wrong, see B9) | 0.926 | 0.0006 | 0.0003 | −0.138 |
| WebBook only, 70 | 0.924 | 0.0011 | 0.0013 | −0.137 |
| Nothing filled in or marked uncertain, 49 | 0.924 | 0.0060 | **0.22** | −0.134 |

V4 is no longer clear with 49 molecules (+0.022 instead of +0.039). The other conclusions do not change.

A second program written before the constants were read ([`cr_verify.py`](cr_verify.py)) finds the same k for all 86 molecules, the same values and p-values within the scatter of the simulation, for V2 0.0007 instead of 0.0005 and for V4 0.0007 instead of 0.0006: [`results/verify.json`](results/verify.json).

**In the list of all statements** V1 also survives the correction for everything tested in this repository. V2 (0.051) and V4 (0.060) just miss it. Their registered criterion was the correction above.
