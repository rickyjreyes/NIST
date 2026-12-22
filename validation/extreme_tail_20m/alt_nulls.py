"""Alternative null models (audit). Definitions are those of PROTOCOL.md.

Each null writes artifacts/alt/<name>.json when complete; finished nulls are
skipped, so the script is resumable at the level of one null.
"""

from __future__ import annotations

import argparse
import json
import os
import time
from multiprocessing import get_context

import numpy as np
from scipy.signal import lfilter

import etv

OUT = etv.HERE / "artifacts" / "alt"
BATCH = 1000
N_MAIN = 1_000_000
N_COMPLETE = 100_000
EDGES = np.arange(0.0, 3000.25, 0.25)
NAMES = ["resmooth", "nb_h0", "nb_h1", "lgcp", "multiplet", "level_500", "level_1000", "level_2000",
         "level_4000"] + [f"complete_L{L}_s{s}" for L in (0.05, 0.1, 0.2) for s in (0.1, 0.2, 0.3)]
FINE = 2400  # least common multiple of 120, 160, 200


class Setup:
    """Frozen quantities shared by all generators."""

    def __init__(self):
        lines = etv.load_lines()
        self.res = [etv.Resolution(lines, b) for b in etv.BINS]
        self.obs = np.array([etv.observed_canonical(r)[1]["deltaD"] for r in self.res])
        primary = self.res[etv.BINS.index(etv.PRIMARY_BINS)]
        self.lo, self.hi = primary.edges[0], primary.edges[-1]

        # common envelope for point-process nulls: log-interpolated 160-bin base fit
        width = (self.hi - self.lo) / FINE
        centers = self.lo + width * (np.arange(FINE) + 0.5)
        env = np.exp(np.interp(centers, primary.ell, np.log(primary.mu0)))
        self.envelope = env * primary.mu0.sum() / env.sum()
        self.cell = width

        # dispersion for the gamma-Poisson nulls
        self.phi_h0 = [float(np.sum((r.y - r.mu0) ** 2 / r.mu0) / (r.bins - 2)) for r in self.res]
        self.phi_h1 = [float(np.sum((r.y - r.mu1) ** 2 / r.mu1) / (r.bins - 4)) for r in self.res]

        # line-level structure
        self.ell = lines["ell"].to_numpy(float)
        self.wn = lines["wavenumber_cm"].to_numpy(float)
        key = lambda *cols: lines[list(cols)].fillna("").astype(str).agg("|".join, axis=1)
        mult = key("conf_i", "term_i", "conf_k", "term_k")
        self.mult_id = np.unique(mult.to_numpy(), return_inverse=True)[1]
        self.n_mult = int(self.mult_id.max()) + 1
        lower, upper = key("conf_i", "term_i").to_numpy(), key("conf_k", "term_k").to_numpy()
        ids = np.unique(np.concatenate([lower, upper]), return_inverse=True)[1]
        self.lower_id, self.upper_id = ids[: len(lower)], ids[len(lower):]
        self.n_terms = int(ids.max()) + 1
        self.h_mult = etv.SIGMA * (self.hi - self.lo) / etv.PRIMARY_BINS


def fine_to_bins(counts):
    return [counts.reshape(len(counts), b, FINE // b).sum(2).astype(float) for b in etv.BINS]


def ou_field(rng, T, s, L, cell):
    """Stationary Ornstein-Uhlenbeck (exponential covariance) field on the fine grid."""
    rho = np.exp(-cell / L)
    eps = rng.standard_normal((T, FINE)) * s * np.sqrt(1.0 - rho * rho)
    eps[:, 0] = rng.standard_normal(T) * s
    return lfilter([1.0], [1.0, -rho], eps, axis=1)


def cox_counts(S, rng, T, s, L):
    lam = S.envelope * np.exp(ou_field(rng, T, s, L, S.cell) - 0.5 * s * s)
    return fine_to_bins(rng.poisson(lam))


def positions_to_bins(S, ell, keep, weights=None):
    """ell, keep: [T, lines]. Histogram each row at all three resolutions.
    weights (one per line) is used only by the leakage diagnostics."""
    T = len(ell)
    out = []
    for b in etv.BINS:
        idx = np.minimum(((ell - S.lo) / (S.hi - S.lo) * b).astype(np.int64), b - 1)
        idx = np.where(keep, idx, b) + (b + 1) * np.arange(T)[:, None]
        w = None if weights is None else np.broadcast_to(weights, idx.shape).ravel()
        out.append(np.bincount(idx.ravel(), weights=w, minlength=T * (b + 1)).reshape(T, b + 1)[:, :b].astype(float))
    return out


def generate(name, S, rng, T, lgcp):
    """Return (counts per resolution, baselines per resolution)."""
    if name == "resmooth":
        Y = S.joint.draw(rng, T)
    elif name in ("nb_h0", "nb_h1"):
        phi = S.phi_h0 if name == "nb_h0" else S.phi_h1
        Y = [rng.poisson(rng.gamma(r.mu0 / (p - 1.0), p - 1.0, size=(T, r.bins))).astype(float)
             for r, p in zip(S.res, phi)]
        return Y, [r.baseline for r in S.res]
    elif name == "lgcp":
        Y = cox_counts(S, rng, T, lgcp["s"], lgcp["L"])
    elif name.startswith("complete_"):
        _, L, s = name.split("_")
        Y = cox_counts(S, rng, T, float(s[1:]), float(L[1:]))
    elif name == "multiplet":
        ell = S.ell + rng.normal(0.0, S.h_mult, size=(T, S.n_mult))[:, S.mult_id]
        span = S.hi - S.lo
        u = np.mod(ell - S.lo, 2 * span)
        ell = S.lo + np.where(u > span, 2 * span - u, u)  # reflect at both ends
        Y = positions_to_bins(S, ell, np.ones_like(ell, bool), getattr(S, "line_weights", None))
    elif name.startswith("level_"):
        d = float(name.split("_")[1])
        shift = rng.normal(0.0, d, size=(T, S.n_terms))
        wn = S.wn + shift[:, S.upper_id] - shift[:, S.lower_id]
        keep = (wn >= np.exp(S.lo)) & (wn <= np.exp(S.hi))
        ell = np.log(np.where(keep, wn, np.exp(S.lo)))
        Y = positions_to_bins(S, ell, keep, getattr(S, "line_weights", None))
    else:
        raise ValueError(name)
    return Y, [etv.baseline_of(y) for y in Y]


# ------------------------------------------------------------------ LGCP fit
def fit_lgcp(S, reps=200):
    """Simulated method of moments for (s, L) against the harmonic-model Pearson dispersion."""
    def phi_of(y, b, ell):
        base = etv.baseline_of(y)
        X0 = etv.canon.design_poly(ell, etv.DEGREE)
        X = np.column_stack([X0, np.cos(etv.K_REF * ell), np.sin(etv.K_REF * ell)])
        mu = etv.canon.fit_poisson_loglinear(y, base, X)[2]
        return np.sum((y - mu) ** 2 / mu) / (b - 4)

    target = np.array([phi_of(r.y, r.bins, r.ell) for r in S.res])
    best, table = None, []
    for i, s in enumerate(np.arange(0.15, 0.66, 0.05)):
        for j, L in enumerate([0.003, 0.005, 0.0075, 0.01, 0.015, 0.02, 0.03, 0.045, 0.07, 0.1, 0.15, 0.2, 0.3]):
            Y = cox_counts(S, etv.rng_for(50, i * 100 + j), reps, s, L)
            sim = np.array([np.mean([phi_of(y, r.bins, r.ell) for y in Yb]) for Yb, r in zip(Y, S.res)])
            loss = float(np.sum((sim - target) ** 2))
            table.append([float(s), float(L), *sim.tolist(), loss])
            if best is None or loss < best["loss"]:
                best = {"s": float(s), "L": float(L), "loss": loss, "phi_sim": sim.tolist()}
    best["phi_target"] = target.tolist()
    best["grid"] = table
    return best


# -------------------------------------------------------------------- driver
_W = {}


def init_worker(S, lgcp):
    S.joint = etv.JointPoisson(S.res)
    _W.update(S=S, lgcp=lgcp, scan=[etv.Scanner(r.ell) for r in S.res])


def run_batch(job):
    name, stream, batch, size = job
    S = _W["S"]
    Y, B = generate(name, S, etv.rng_for(stream, batch), size, _W["lgcp"])
    M, A, F = np.empty((3, size)), np.empty((3, size), np.int32), np.empty((3, size))
    rechecked = 0
    for b, (sc, y, base) in enumerate(zip(_W["scan"], Y, B)):
        M[b], A[b], F[b] = sc.scan(y, base)
        near = np.flatnonzero((np.abs(M[b] - S.obs[b]) < 1.0) | ~np.isfinite(M[b]))
        if len(near):
            bn = base if base.ndim == 1 else base[near]
            M[b, near], A[b, near], F[b, near] = sc.scan(y[near], bn, double=True)
            rechecked += len(near)
    assert np.isfinite(M).all()
    exceed = M >= S.obs[:, None]
    return {
        "exceed": exceed.sum(1), "exceed_fixed": (F >= S.obs[:, None]).sum(1),
        "any": int(exceed.any(0).sum()), "all": int(exceed.all(0).sum()),
        "any_min_obs": int((M >= S.obs.min()).any(0).sum()),
        "hist": np.stack([np.histogram(np.minimum(m, EDGES[-1] - 1e-6), EDGES)[0] for m in M]),
        "hist_fixed": np.stack([np.histogram(np.clip(f, 0, EDGES[-1] - 1e-6), EDGES)[0] for f in F]),
        "argk": np.stack([np.bincount(a, minlength=len(etv.K_GRID)) for a in A]),
        "max": M.max(1), "max_fixed": F.max(1), "rechecked": rechecked,
        "lines": float(Y[0].sum(1).sum()),
    }


def quantile(hist, q):
    c = np.cumsum(hist)
    return float(EDGES[np.searchsorted(c, q * c[-1]) + 1])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", nargs="*", default=NAMES)
    ap.add_argument("--workers", type=int, default=os.cpu_count())
    ap.add_argument("--scale", type=float, default=1.0, help="multiply N (testing)")
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    etv.build_kernel()
    S = Setup()
    lgcp_path = OUT / "lgcp_fit.json"
    if lgcp_path.exists():
        lgcp = json.loads(lgcp_path.read_text())
    else:
        lgcp = fit_lgcp(S)
        lgcp_path.write_text(json.dumps(lgcp, indent=1) + "\n")
    print("lgcp fit", {k: lgcp[k] for k in ("s", "L", "phi_sim", "phi_target")}, flush=True)

    meta = {"observed": S.obs.tolist(), "phi_h0": S.phi_h0, "phi_h1": S.phi_h1, "n_multiplets": S.n_mult,
            "n_terms": S.n_terms, "multiplet_jitter_ell": S.h_mult}
    (OUT / "setup.json").write_text(json.dumps(meta, indent=2) + "\n")

    for name in args.only:
        path = OUT / f"{name}.json"
        if path.exists():
            print("skip", name, flush=True)
            continue
        stream = 100 + NAMES.index(name)
        n = int((N_COMPLETE if name.startswith("complete_") else N_MAIN) * args.scale)
        jobs = [(name, stream, i, min(BATCH, n - i * BATCH)) for i in range((n + BATCH - 1) // BATCH)]
        t0, total, top, top_fixed = time.time(), None, np.zeros(3), np.zeros(3)
        with get_context("fork").Pool(args.workers, initializer=init_worker, initargs=(S, lgcp)) as pool:
            for out in pool.imap(run_batch, jobs):
                top = np.maximum(top, out.pop("max"))
                top_fixed = np.maximum(top_fixed, out.pop("max_fixed"))
                total = out if total is None else {k: total[k] + out[k] for k in total}
            pool.close()
            pool.join()
        k = etv.K_GRID
        near_ref = np.abs(k - etv.K_REF) <= 0.02 * etv.K_REF
        per_res = {}
        for b, bins in enumerate(etv.BINS):
            h = total["hist"][b]
            per_res[str(bins)] = {
                "observed": float(S.obs[b]), "exceed_scan": int(total["exceed"][b]),
                "exceed_fixed_k": int(total["exceed_fixed"][b]),
                "fixed_k_median": quantile(total["hist_fixed"][b], 0.5),
                "fixed_k_q999": quantile(total["hist_fixed"][b], 0.999), "fixed_k_max": float(top_fixed[b]),
                "null_median": quantile(h, 0.5), "null_q999": quantile(h, 0.999), "null_max": float(top[b]),
                "frac_peak_within_2pct_of_k_ref": float(total["argk"][b][near_ref].sum() / n),
                "median_argmax_k": float(k[np.searchsorted(np.cumsum(total["argk"][b]), n / 2)]),
            }
        result = {"name": name, "n": n, "stream": stream, "batch": BATCH, "per_resolution": per_res,
                  "exceed_any": int(total["any"]), "exceed_all": int(total["all"]),
                  "exceed_any_vs_min_observed": int(total["any_min_obs"]),
                  "joint_across_resolutions": not name.startswith("nb_"),
                  "mean_lines_per_realization": total["lines"] / n,
                  "float64_rechecks": int(total["rechecked"]), "seconds": time.time() - t0}
        np.savez_compressed(OUT / f"{name}_hist.npz", hist=total["hist"], hist_fixed=total["hist_fixed"],
                            argk=total["argk"], edges=EDGES)
        path.write_text(json.dumps(result, indent=2) + "\n")
        print(name, f"{result['seconds']:.0f}s",
              {b: (v["exceed_scan"], v["null_median"], v["null_max"]) for b, v in per_res.items()}, flush=True)


if __name__ == "__main__":
    main()
