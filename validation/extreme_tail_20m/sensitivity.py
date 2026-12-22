"""Sensitivity of the observed statistic (PROTOCOL.md). Nothing here replaces the
frozen analysis; it reports how the same statistic behaves when one input moves.
"""

from __future__ import annotations

import json
import os
from multiprocessing import get_context

import numpy as np
import pandas as pd

import etv

OUT = etv.HERE / "artifacts"
N_NULL = 100_000
BATCH = 1000


def scan_one(scanner, y, base):
    mx, arg, fx = scanner.scan(y, base, double=True)
    return float(mx[0]), float(etv.K_GRID[arg[0]]), float(fx[0])


def poly_envelope(y, ell, degree):
    """Poisson polynomial envelope in ell, used as an alternative baseline."""
    X = np.polynomial.legendre.legvander(2 * (ell - ell.min()) / (ell.max() - ell.min()) - 1, degree)
    beta = np.zeros(degree + 1)
    beta[0] = np.log(y.mean())
    for _ in range(200):
        mu = np.exp(X @ beta)
        step = np.linalg.solve(X.T @ (mu[:, None] * X), X.T @ (y - mu))
        beta += step / max(1.0, np.abs(step).max())
        if np.abs(step).max() < 1e-10:
            break
    return np.exp(X @ beta)


def baselines(r):
    width = r.edges[1] - r.edges[0]
    for s in (3, 4, 5, 6, 7, 8, 10, 12):
        yield f"gauss_bins_{s}", etv.baseline_of(r.y, s)
    for s in (0.05, 0.065, 0.081, 0.108, 0.15):
        yield f"gauss_ell_{s}", etv.baseline_of(r.y, s / width)
    for d in range(3, 9):
        yield f"poly_{d}", poly_envelope(r.y, r.ell, d)


_SCANNERS = {}  # one kernel context per resolution per worker


def null_batch(args):
    ell, mu0, base, obs, stream, batch = args
    scanner = _SCANNERS.get(len(ell))
    if scanner is None:
        scanner = _SCANNERS[len(ell)] = etv.Scanner(ell)
    Y = etv.rng_for(stream, batch).poisson(mu0, size=(BATCH, len(mu0))).astype(float)
    mx, _, fx = scanner.scan(Y, base)
    return int((mx >= obs).sum()), int((fx >= obs).sum()), float(mx.max()), float(np.median(mx))


def baseline_table(lines, pool):
    rows, stream = [], 300
    for bins in etv.BINS:
        r = etv.Resolution(lines, bins)
        scanner = etv.Scanner(r.ell)
        X0 = etv.canon.design_poly(r.ell, etv.DEGREE)
        for name, base in baselines(r):
            obs, k_best, at_ref = scan_one(scanner, r.y, base)
            _, d0, mu0 = etv.canon.fit_poisson_loglinear(r.y, base, X0)
            stream += 1
            out = pool.map(null_batch, [(r.ell, mu0, base, obs, stream, i) for i in range(N_NULL // BATCH)])
            rows.append({
                "bins": bins, "baseline": name, "scan_max": obs, "k_best": k_best, "deltaD_at_k_ref": at_ref,
                "base_dispersion": float(np.sum((r.y - mu0) ** 2 / mu0) / (bins - 2)),
                "poisson_null_n": N_NULL, "exceed": sum(o[0] for o in out),
                "null_max": max(o[2] for o in out), "null_median": float(np.median([o[3] for o in out])),
                "stream": stream,
            })
            print(rows[-1], flush=True)
    return pd.DataFrame(rows)


def subset_table():
    raw = etv.canon.read_nist_csv(etv.DATA)
    lines = etv.load_lines()
    inten = etv.canon.to_float_series(lines["intens"])
    subsets = {"all_lines": lines}
    for q in (0.10, 0.25, 0.50):
        subsets[f"drop_weakest_{int(q * 100)}pct"] = lines[inten.isna() | (inten >= inten.quantile(q))]
    main_ref = lines["line_ref"] == "L18349c139"
    subsets["dominant_reference_only"] = lines[main_ref]
    subsets["all_other_references"] = lines[~main_ref]
    for name, col in (("ritz_air_wavelength", "ritz_wl_air(nm)"), ("observed_air_wavelength", "obs_wl_air(nm)")):
        sub = raw.drop(columns=["wn(cm-1)"]).copy()
        sp = etv.canon.to_float_series(sub["sp_num"])
        sub = sub[sp == etv.ION]
        wn = 1.0e7 / etv.canon.to_float_series(sub[col])
        sub = sub.assign(**{"wn(cm-1)": wn.map(lambda v: "" if pd.isna(v) else repr(float(v)))})
        sub = sub[sub["wn(cm-1)"] != ""]
        subsets[name] = etv.canon.clean_lines(sub, ion=None)
    rows = []
    for name, sub in subsets.items():
        for bins in etv.BINS:
            r = etv.Resolution(sub, bins)
            obs, k_best, at_ref = scan_one(etv.Scanner(r.ell), r.y, r.baseline)
            rows.append({"subset": name, "n_lines": len(sub), "bins": bins, "scan_max": obs, "k_best": k_best,
                         "deltaD_at_k_ref": at_ref,
                         "base_dispersion": float(np.sum((r.y - r.mu0) ** 2 / r.mu0) / (bins - 2))})
    return pd.DataFrame(rows)


def local_noise():
    lines = etv.load_lines()
    out = []
    for bins in etv.BINS:
        r = etv.Resolution(lines, bins)
        scan, best = etv.observed_canonical(r)
        delta_ell = r.ell.max() - r.ell.min()
        n_eff = 79.5 * delta_ell / (2 * np.pi)
        for name, mask in (("k_20_45", (scan.k >= 20) & (scan.k <= 45)), ("k_ge_8", scan.k >= 8)):
            m = mask & (np.abs(scan.k - etv.K_REF) >= 2.9)
            med = float(np.median(scan.deltaD[m]))
            s = med / (2 * np.log(2))
            p_one = float(np.exp(-best["deltaD"] / (2 * s)))
            out.append({"bins": bins, "window": name, "observed": best["deltaD"], "median_deltaD_window": med,
                        "scale": s, "p_single_frequency": p_one, "independent_frequencies": float(n_eff),
                        "p_scan_adjusted": float(min(1.0, n_eff * p_one)),
                        "second_largest_outside_window": float(scan.deltaD[m].max())})
    return pd.DataFrame(out)


def main():
    OUT.mkdir(exist_ok=True)
    etv.build_kernel()
    lines = etv.load_lines()
    local_noise().to_csv(OUT / "local_noise_calibration.csv", index=False)
    subset_table().to_csv(OUT / "sensitivity_subsets.csv", index=False)
    with get_context("fork").Pool(os.cpu_count()) as pool:
        table = baseline_table(lines, pool)
        pool.close()
        pool.join()
    table.to_csv(OUT / "sensitivity_baselines.csv", index=False)


if __name__ == "__main__":
    main()
