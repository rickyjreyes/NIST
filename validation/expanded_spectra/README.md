# Does any other spectrum share the Fe II frequency?

The frozen Fe II scan, applied to 16 other spectra. **None shares k = 31.33, and none has a strong
peak that survives the correlated (Cox) background.** The full table is in [RESULTS.md](RESULTS.md); the
decision rules, written before the scans, are in [RULES_EXPANDED.md](RULES_EXPANDED.md).

* Hf I, W I, W II, Th I and Th II would almost certainly have shown a harmonic as strong as Fe II's.
  Ti I (86%) and Cr I (73%) probably would have.
* Fe I does not show it either; the chance of detecting it there was 58%.
* Fe III, Ti II, Cr II, Mn II, Co II, Sc I and V II are inconclusive: the test would miss such a harmonic
  at least 90% of the time.
* Ti I has a peak at k = 39.1 (p = 0.0030). It misses the threshold and depends on the background setting.
* Eleven of the 16 beat the Poisson background (p < 0.00156), so rejecting it is not specific to Fe II.

Not tested: spectra on the candidate list with fewer than 1,000 lines, Ni II (too few lines), and Fe II
beyond 50,000 per cm, which was not downloaded or examined.

## Files

| Path | Contents |
|---|---|
| `results/` | one JSON and one scan curve per spectrum |
| `nist/` | line lists for the eight new spectra, 200 to 2,000 nm, NIST Atomic Spectra Database, 22 December 2026 |
| `first_four/` | the earlier test of Fe I, Fe III, Cr I and Ti I with a narrower Cox range, superseded by this one |

The other spectra come from `data/`. The scan, background and simulation code is imported from
`../extreme_tail_20m/`, which is unchanged.

## Reproduce

Needs `g++`, numpy, scipy, pandas and matplotlib. Seeds are fixed.

    python run.py Fe_II --quick    # about a minute, checks that everything works
    python run.py                  # all 17 spectra, about 20 minutes on 4 cores

New output goes to `results_check/`, so the committed results are never overwritten.
