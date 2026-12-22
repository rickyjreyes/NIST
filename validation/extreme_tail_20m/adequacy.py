"""Does each null reproduce the data apart from the tested harmonic?

Post-protocol diagnostic (not in PROTOCOL.md; added after a 100-trial smoke test
of the alternative nulls). For each null, 500 datasets go through the same
pipeline as the real data. Observed and simulated values of each statistic are
computed identically:

* line count;
* Pearson dispersion of the base model and of the model with the frozen harmonic;
* residual autocorrelation at lags 1-3 (harmonic-model Pearson residuals);
* median of ΔD(k) in four frequency bands, and the largest ΔD(k), all leaving out
  |k - k_ref| < 2.9.

A statistic is "consistent" when the observed value is inside the central 95% of
the 500 simulated ones.
"""

from __future__ import annotations

import json
import os
from multiprocessing import get_context

import numpy as np
import pandas as pd

import alt_nulls as A
import etv
import fixedk

N = 500
BANDS = [(0.5, 8.0), (8.0, 20.0), (20.0, 45.0), (45.0, 80.01)]
ALL = ["frozen_poisson", *A.NAMES]
KEEP = np.abs(etv.K_GRID - etv.K_REF) >= 2.9


def statistics(Y, B, r, curves):
    _, _, mu0, mu1 = fixedk.fit(Y, B, r.ell)
    res = (Y - mu1) / np.sqrt(mu1)
    res = res - res.mean(1, keepdims=True)
    out = {
        "n_lines": Y.sum(1),
        "dispersion_base": ((Y - mu0) ** 2 / mu0).sum(1) / (r.bins - 2),
        "dispersion_harmonic": ((Y - mu1) ** 2 / mu1).sum(1) / (r.bins - 4),
    }
    for lag in (1, 2, 3):
        out[f"residual_acf_lag{lag}"] = (res[:, lag:] * res[:, :-lag]).sum(1) / (res ** 2).sum(1)
    for lo, hi in BANDS:
        m = KEEP & (etv.K_GRID >= lo) & (etv.K_GRID < hi)
        out[f"median_deltaD_k{lo:g}_{min(hi, 80):g}"] = np.median(curves[:, m], axis=1)
    out["largest_other_deltaD"] = curves[:, KEEP].max(1)
    return out


def run(job):
    name, index = job
    S, lgcp, scanners = A._W["S"], A._W["lgcp"], A._W["scan"]
    rng = etv.rng_for(600, index)
    if name == "frozen_poisson":
        Y, B = S.joint.draw(rng, N), [r.baseline for r in S.res]
    else:
        Y, B = A.generate(name, S, rng, N, lgcp)
    rows, bands = [], {}
    for r, sc, y, base in zip(S.res, scanners, Y, B):
        curves = sc.scan(y, base, curves=True)[3]
        sim = statistics(y, base, r, curves)
        obs_curve = etv.observed_canonical(r)[0].deltaD.to_numpy()[None, :]
        obs = statistics(r.y[None, :], r.baseline, r, obs_curve)
        for key, v in sim.items():
            o = float(obs[key][0])
            lo, med, hi = np.quantile(v, [0.025, 0.5, 0.975])
            rows.append({"null": name, "bins": r.bins, "statistic": key, "observed": o, "null_median": med,
                         "null_q025": lo, "null_q975": hi, "frac_null_ge_observed": float(np.mean(v >= o)),
                         "consistent": bool(lo <= o <= hi)})
        bands[f"{name}_{r.bins}"] = np.quantile(curves, [0.025, 0.5, 0.975], axis=0).astype(np.float32)
    return rows, bands


def main():
    etv.build_kernel()
    S = A.Setup()
    lgcp = json.loads((A.OUT / "lgcp_fit.json").read_text())
    jobs = [(name, i) for i, name in enumerate(ALL)]
    with get_context("fork").Pool(os.cpu_count(), initializer=A.init_worker, initargs=(S, lgcp)) as pool:
        out = pool.map(run, jobs, chunksize=1)
        pool.close()
        pool.join()
    table = pd.DataFrame([row for rows, _ in out for row in rows])
    table.to_csv(etv.HERE / "artifacts" / "null_adequacy.csv", index=False)
    bands = {k: v for _, b in out for k, v in b.items()}
    np.savez_compressed(etv.HERE / "artifacts" / "null_curve_bands.npz", **bands)
    print(table.groupby("null", sort=False).consistent.agg(["sum", "count"]))


if __name__ == "__main__":
    main()
