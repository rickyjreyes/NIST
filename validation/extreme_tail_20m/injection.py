"""Do the null constructions absorb the frozen harmonic?  Injection-recovery.

The frequency is fixed at k_ref throughout; nothing here searches for or changes
a prediction. Post-protocol diagnostic, added at the requester's direction.

1. transfer:  amplitude returned by the pipeline (baseline re-estimated) for a
              noiseless harmonic injected on the smooth envelope.
2. leakage:   coherent harmonic left in each null's own realisations, and how
              much of an extra harmonic injected into the input data survives
              into them.
3. removal:   each null rebuilt from data with the fitted harmonic divided out.
4. recovery:  harmonic injected into draws of each null, then detection rates.
"""

from __future__ import annotations

import copy
import json
import os
from multiprocessing import get_context

import numpy as np
import pandas as pd

import alt_nulls as A
import etv
import fixedk

OUT = etv.HERE / "artifacts"
ALL = ["frozen_poisson", *A.NAMES]
REFIT = [n for n in A.NAMES if not n.startswith("nb_")]  # nulls that re-estimate the baseline
N_COHERENT, N_THRESHOLD, N_INJECT = 4000, 20_000, 2000
AMPLITUDES = [0.05, 0.10, 0.15, 0.20, 0.26, 0.30]
EXTRA = 0.20


def modulation(ell, amp, phase):
    return amp * np.cos(etv.K_REF * ell - phase)


def reweighted(S, weight_of_ell):
    """A copy of the setup as if the data themselves carried the given weights."""
    T = copy.copy(S)
    T.res = []
    for r in S.res:
        q = copy.copy(r)
        q.y = r.y * weight_of_ell(r.ell)
        q.y *= r.y.sum() / q.y.sum()
        q.baseline = etv.baseline_of(q.y)
        _, _, mu0, mu1 = fixedk.fit(q.y[None, :], q.baseline, q.ell)
        q.mu0, q.mu1 = mu0[0], mu1[0]
        T.res.append(q)
    primary = T.res[etv.BINS.index(etv.PRIMARY_BINS)]
    centers = T.lo + T.cell * (np.arange(A.FINE) + 0.5)
    env = np.exp(np.interp(centers, primary.ell, np.log(primary.mu0)))
    T.envelope = env * primary.mu0.sum() / env.sum()
    T.phi_h0 = [float(np.sum((q.y - q.mu0) ** 2 / q.mu0) / (q.bins - 2)) for q in T.res]
    T.phi_h1 = [float(np.sum((q.y - q.mu1) ** 2 / q.mu1) / (q.bins - 4)) for q in T.res]
    w = weight_of_ell(S.ell)
    T.line_weights = w * len(w) / w.sum()
    T.joint = etv.JointPoisson(T.res)
    return T


def draw(name, S, rng, n, lgcp):
    if name == "frozen_poisson":
        return S.joint.draw(rng, n), [r.baseline for r in S.res]
    return A.generate(name, S, rng, n, lgcp)


def coherent(Y, B, r):
    """Mean (cos, sin) coefficient over realisations, and its standard error."""
    v = fixedk.fit(Y, B, r.ell)[1][:, 2:]
    return v.mean(0), float(np.sqrt((v.var(0) / len(v)).sum()))


def data_vector(r):
    return fixedk.fit(r.y[None, :], r.baseline, r.ell)[1][0, 2:]


def inject(rng, y, ell, amp):
    """Multiply the intensity behind integer counts by 1 + amp cos(k ell - phase)."""
    phase = rng.uniform(0, 2 * np.pi, size=(len(y), 1))
    m = amp * np.cos(etv.K_REF * ell[None, :] - phase)
    n = np.rint(y).astype(np.int64)
    return (n + rng.poisson(n * np.clip(m, 0, None)) - rng.binomial(n, np.clip(-m, 0, None))).astype(float)


def run_saved(job):
    """One null at a time, written when finished, so an interrupted run resumes."""
    path = OUT / "injection" / f"{job[0]}.json"
    if not path.exists():
        leak, removal, recovery = run(job)
        tmp = path.with_suffix(".tmp")
        tmp.write_text(json.dumps([leak, removal, recovery]) + "\n")
        os.replace(tmp, path)
        print("done", job[0], flush=True)
    return json.loads(path.read_text())


def run(job):
    name, index = job
    S, lgcp, scanners = A._W["S"], A._W["lgcp"], A._W["scan"]
    observed_vec = [data_vector(r) for r in S.res]
    primary = etv.BINS.index(etv.PRIMARY_BINS)
    amp_hat = float(np.hypot(*observed_vec[primary]))
    phase_hat = float(np.arctan2(observed_vec[primary][1], observed_vec[primary][0]))
    leak, removal, recovery = [], [], []

    # ---- leakage and survival of an extra injected harmonic
    base_Y, base_B = draw(name, S, etv.rng_for(700, index), N_COHERENT, lgcp)
    extra_phase = phase_hat + np.pi / 2
    T = reweighted(S, lambda ell: 1 + modulation(ell, EXTRA, extra_phase))
    new_Y, new_B = draw(name, T, etv.rng_for(700, index), N_COHERENT, lgcp)  # common random numbers
    for b, r in enumerate(S.res):
        v0, se = coherent(base_Y[b], base_B[b], r)
        v1, _ = coherent(new_Y[b], new_B[b], r)
        data_change = data_vector(T.res[b]) - observed_vec[b]
        leak.append({"null": name, "bins": r.bins,
                     "observed_amplitude": float(np.hypot(*observed_vec[b])),
                     "null_coherent_amplitude": float(np.hypot(*v0)), "standard_error": se,
                     "leakage_fraction_of_observed": float(np.hypot(*v0) / np.hypot(*observed_vec[b])),
                     "injected_survival_fraction": float(np.hypot(*(v1 - v0)) / np.hypot(*data_change))})

    # ---- thresholds, then the same null rebuilt from harmonic-removed data
    R = reweighted(S, lambda ell: 1 / (1 + modulation(ell, amp_hat, phase_hat)))
    thresholds = []
    for label, setup in (("original", S), ("harmonic_removed", R)):
        rng = etv.rng_for(800, index)
        mx, fx = [[], [], []], [[], [], []]
        for start in range(0, N_THRESHOLD, 2000):
            Y, B = draw(name, setup, rng, 2000, lgcp)
            for b, sc in enumerate(scanners):
                m, _, f = sc.scan(Y[b], B[b])
                mx[b].append(m)
                fx[b].append(f)
        for b, r in enumerate(S.res):
            m, f = np.concatenate(mx[b]), np.concatenate(fx[b])
            row = {"null": name, "bins": r.bins, "data": label, "n": N_THRESHOLD,
                   "scan_median": float(np.median(m)), "scan_q999": float(np.quantile(m, 0.999)),
                   "fixed_median": float(np.median(f)), "fixed_q999": float(np.quantile(f, 0.999)),
                   "scan_exceed_observed": int(np.sum(m >= S.obs[b])),
                   "fixed_exceed_observed": int(np.sum(f >= S.obs[b]))}
            removal.append(row)
            if label == "original":
                thresholds.append((row["scan_q999"], row["fixed_q999"]))

    # ---- recovery
    rng = etv.rng_for(900, index)
    for amp in AMPLITUDES:
        Y, B = draw(name, S, rng, N_INJECT, lgcp)
        for b, (r, sc) in enumerate(zip(S.res, scanners)):
            y = inject(rng, Y[b], r.ell, amp)
            base = etv.baseline_of(y) if name in REFIT else B[b]
            m, arg, f = sc.scan(y, base)
            v = fixedk.fit(y, base, r.ell)[1][:, 2:]
            recovery.append({
                "null": name, "bins": r.bins, "injected_amplitude": amp, "n": N_INJECT,
                "median_recovered_amplitude": float(np.median(np.hypot(v[:, 0], v[:, 1]))),
                "power_fixed_k_at_null_q999": float(np.mean(f > thresholds[b][1])),
                "power_scan_at_null_q999": float(np.mean(
                    (m > thresholds[b][0]) & (np.abs(etv.K_GRID[arg] - etv.K_REF) <= 0.02 * etv.K_REF))),
                "frac_fixed_k_reaching_observed": float(np.mean(f >= S.obs[b]))})
    return leak, removal, recovery


def transfer(S):
    rows = []
    phases = np.linspace(0, 2 * np.pi, 16, endpoint=False)
    for r in S.res:
        for sig in (3, 4, 5, 6, 7, 8, 10, 12):
            for amp in (0.05, 0.26):
                clean = r.mu0[None, :]
                v0 = fixedk.fit(clean, etv.baseline_of(clean, sig), r.ell)[1][0, 2:]
                Y = r.mu0 * (1 + np.array([modulation(r.ell, amp, p) for p in phases]))
                v = fixedk.fit(Y, etv.baseline_of(Y, sig), r.ell)[1][:, 2:]
                want = amp * np.column_stack([np.cos(phases), np.sin(phases)])
                gain = np.sum((v - v0) * want, axis=1) / amp ** 2
                rows.append({"bins": r.bins, "baseline_sigma_bins": sig, "injected_amplitude": amp,
                             "transfer_mean": float(gain.mean()), "transfer_min": float(gain.min()),
                             "transfer_max": float(gain.max())})
    return pd.DataFrame(rows)


def main():
    etv.build_kernel()
    S = A.Setup()
    lgcp = json.loads((A.OUT / "lgcp_fit.json").read_text())
    transfer(S).to_csv(OUT / "injection_transfer.csv", index=False)
    jobs = [(name, i) for i, name in enumerate(ALL)]
    (OUT / "injection").mkdir(exist_ok=True)
    with get_context("fork").Pool(os.cpu_count(), initializer=A.init_worker, initargs=(S, lgcp)) as pool:
        out = pool.map(run_saved, jobs, chunksize=1)
        pool.close()
        pool.join()
    for i, name in enumerate(("leakage", "removal", "recovery")):
        pd.DataFrame([row for o in out for row in o[i]]).to_csv(OUT / f"injection_{name}.csv", index=False)


if __name__ == "__main__":
    main()
