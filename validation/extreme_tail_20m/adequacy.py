"""Does each null reproduce the observed background of the scan curve?

Post-protocol diagnostic (not in PROTOCOL.md; added after a 100-trial smoke test
of the alternative nulls). For each null, 500 datasets are scanned over the full
grid. In each frequency band the median of ΔD(k) is compared with the same median
for the observed data, leaving out |k - k_ref| < 2.9. A null whose 500 band
medians never reach the observed one cannot describe the data at those scales.
"""

from __future__ import annotations

import json
import os
from multiprocessing import get_context

import numpy as np
import pandas as pd

import alt_nulls as A
import etv

N = 500
BANDS = [(0.5, 8.0), (8.0, 20.0), (20.0, 45.0), (45.0, 80.01)]


def run(job):
    name, index = job
    S, lgcp, scanners = A._W["S"], A._W["lgcp"], A._W["scan"]
    rng = etv.rng_for(600, index)
    if name == "frozen_poisson":
        Y, B = S.joint.draw(rng, N), [r.baseline for r in S.res]
    else:
        Y, B = A.generate(name, S, rng, N, lgcp)
    rows = []
    keep = np.abs(etv.K_GRID - etv.K_REF) >= 2.9
    for r, sc, y, base in zip(S.res, scanners, Y, B):
        curves = sc.scan(y, base, curves=True)[3]
        obs = etv.observed_canonical(r)[0].deltaD.to_numpy()
        for lo, hi in BANDS:
            m = keep & (etv.K_GRID >= lo) & (etv.K_GRID < hi)
            sim = np.median(curves[:, m], axis=1)
            o = float(np.median(obs[m]))
            rows.append({"null": name, "bins": r.bins, "k_lo": lo, "k_hi": min(hi, 80.0),
                         "observed_median_deltaD": o, "null_median": float(np.median(sim)),
                         "null_q025": float(np.quantile(sim, 0.025)), "null_q975": float(np.quantile(sim, 0.975)),
                         "frac_null_ge_observed": float(np.mean(sim >= o))})
    return rows


def main():
    etv.build_kernel()
    S = A.Setup()
    lgcp = json.loads((A.OUT / "lgcp_fit.json").read_text())
    jobs = [(name, i) for i, name in enumerate(["frozen_poisson", *A.NAMES])]
    with get_context("fork").Pool(os.cpu_count(), initializer=A.init_worker, initargs=(S, lgcp)) as pool:
        rows = [row for out in pool.map(run, jobs, chunksize=1) for row in out]
        pool.close()
        pool.join()
    pd.DataFrame(rows).to_csv(etv.HERE / "artifacts" / "null_adequacy.csv", index=False)


if __name__ == "__main__":
    main()
