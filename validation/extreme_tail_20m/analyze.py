"""Turn the primary checkpoint state into the reported numbers and artifacts."""

from __future__ import annotations

import gzip
import hashlib
import io
import json

import matplotlib
import numpy as np
import pandas as pd
from scipy.stats import beta, norm

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

import etv  # noqa: E402
import run_primary as rp  # noqa: E402

OUT = etv.HERE / "artifacts"
STATE = etv.HERE / "checkpoints" / "primary_state.npz"
HISTORICAL = {"datasets": 10, "bin_counts": 10, "baseline_sigmas": 4, "drift_degrees": 3}


def cp_upper(r: int, n: int, conf: float, two_sided: bool = False) -> float:
    """Clopper-Pearson upper limit. one-sided by default; two_sided gives the
    upper end of the central interval."""
    alpha = 1.0 - conf
    if two_sided:
        alpha /= 2.0
    return 1.0 if r >= n else float(beta.ppf(1.0 - alpha, r + 1, n - r))


def sigma(p: float) -> float:
    """One-sided Gaussian equivalent."""
    return float(norm.isf(p))


def summarize(r: int, n: int) -> dict:
    p = (r + 1) / (n + 1)
    out = {"exceedances": int(r), "trials": int(n), "p_add_one": p, "sigma_add_one": sigma(p)}
    for conf in (0.95, 0.99):
        key = f"cp{int(conf * 100)}"
        one, two = cp_upper(r, n, conf), cp_upper(r, n, conf, two_sided=True)
        out[f"{key}_upper_one_sided"] = one
        out[f"{key}_sigma_one_sided"] = sigma(one)
        out[f"{key}_upper_two_sided_interval"] = two
        out[f"{key}_sigma_two_sided_interval"] = sigma(two)
    return out


def main():
    z = np.load(STATE, allow_pickle=False)
    state = {k: z[k] for k in rp.SUM_KEYS}
    ledger, top = json.loads(str(z["ledger"])), json.loads(str(z["top"]))
    fp, seconds = json.loads(str(z["fingerprint"])), float(z["seconds"])
    n = sum(v["size"] for v in ledger.values())
    res, obs = rp.setup()

    rows = {}
    for b, bins in enumerate(etv.BINS):
        rows[f"conditional_fixed_k_bins{bins}"] = summarize(int(state["exceed_fixed"][b]), n)
        rows[f"scan_adjusted_bins{bins}"] = summarize(int(state["exceed"][b]), n)
    rows["selection_any_of_three_own_observed"] = summarize(int(state["any"]), n)
    rows["selection_any_of_three_vs_smallest_observed"] = summarize(int(state["any_min_obs"]), n)
    rows["all_three_exceed"] = summarize(int(state["all"]), n)

    factor = int(np.prod(list(HISTORICAL.values())))
    base = rows["selection_any_of_three_own_observed"]
    historical = {"documented_choices": HISTORICAL, "bonferroni_factor": factor}
    for label, key in (("p_add_one", "p_add_one"), ("cp95", "cp95_upper_one_sided"),
                       ("cp99", "cp99_upper_one_sided")):
        adj = min(1.0, factor * base[key])
        historical[f"{label}_adjusted_p"] = adj
        historical[f"{label}_adjusted_sigma"] = sigma(adj)
    historical["choices_until_sigma_below"] = {
        str(s): float(norm.sf(s) / base["cp95_upper_one_sided"]) for s in (5, 4, 3, 2)}

    edges_m = rp.MAX_EDGES
    dist = {}
    for b, bins in enumerate(etv.BINS):
        h = state["hist_max"][b]
        c = np.cumsum(h) / n
        q = lambda p: float(edges_m[np.searchsorted(c, p) + 1])
        dist[str(bins)] = {
            "observed": float(obs[b]), "largest_null": float(top[b][0][0]),
            "observed_over_largest_null": float(obs[b] / top[b][0][0]),
            "median": q(0.5), "q99": q(0.99), "q999999": q(0.999999),
            "mean": float(state["s1"][b] / n),
        }
    mean = state["s1"] / n
    cov = state["s2"] / n - np.outer(mean, mean)
    corr = cov / np.sqrt(np.outer(np.diag(cov), np.diag(cov)))

    # Exploratory only: P(max >= x) ~ M exp(-x/2) fitted to the simulated tail.
    tail = {}
    for b, bins in enumerate(etv.BINS):
        surv = np.cumsum(state["hist_max"][b][::-1])[::-1] / n
        x = edges_m[:-1]
        m = (surv < 1e-2) & (surv > 2e-6)
        slope, icpt = np.polyfit(x[m], np.log(surv[m]), 1)
        tail[str(bins)] = {"fitted_slope": float(slope), "chi2_2_slope": -0.5,
                           "effective_frequencies": float(np.exp(np.mean(np.log(surv[m]) + x[m] / 2))),
                           "log10_p_at_observed_extrapolated": float((icpt + slope * obs[b]) / np.log(10))}

    digest = hashlib.sha256("".join(ledger[str(i)]["sha256"] for i in range(len(ledger))).encode()).hexdigest()
    results = {
        "n_trials": n, "complete": n == etv.N_PRIMARY, "batches": len(ledger),
        "observed_deltaD": dict(zip(map(str, etv.BINS), obs.tolist())),
        "rows": rows, "historical_selection": historical, "null_distribution": dist,
        "correlation_of_scan_maxima_120_160_200": corr.tolist(),
        "tail_extrapolation_exploratory": tail,
        "float64_rechecks": int(state["rechecked"]),
        "compute_seconds": seconds, "trials_per_second": n / seconds,
        "fingerprint": fp, "combined_batch_checksum": digest,
    }
    OUT.mkdir(exist_ok=True)
    (OUT / "primary_results.json").write_text(json.dumps(results, indent=2) + "\n")
    pd.DataFrame([{"quantity": k, **v} for k, v in rows.items()]).to_csv(OUT / "primary_significance.csv",
                                                                        index=False)
    buf = io.StringIO()
    buf.write("batch,size,sha256_float32_maxima,max_120,max_160,max_200,exceed_120,exceed_160,exceed_200,any\n")
    for i in range(len(ledger)):
        v = ledger[str(i)]
        buf.write(f"{i},{v['size']},{v['sha256']},{','.join(map(str, v['max']))},"
                  f"{','.join(map(str, v['exceed']))},{v['any']}\n")
    with open(OUT / "primary_batch_ledger.csv.gz", "wb") as f:
        with gzip.GzipFile(fileobj=f, mode="wb", mtime=0) as g:
            g.write(buf.getvalue().encode())
    pd.DataFrame([{"bins": bins, "rank": i + 1, "scan_max": r[0], "batch": r[1], "trial": r[2],
                   "k": float(etv.K_GRID[r[3]])}
                  for b, bins in enumerate(etv.BINS) for i, r in enumerate(top[b])]
                 ).to_csv(OUT / "primary_largest_maxima.csv", index=False)
    used = np.flatnonzero(state["hist_max"].sum(0))
    pd.DataFrame({"deltaD_lo": edges_m[used], "deltaD_hi": edges_m[used + 1],
                  **{f"count_{bins}": state["hist_max"][b][used] for b, bins in enumerate(etv.BINS)}}
                 ).to_csv(OUT / "primary_null_histogram.csv", index=False)
    pd.DataFrame({"k": etv.K_GRID, **{f"count_{bins}": state["hist_argk"][b] for b, bins in enumerate(etv.BINS)}}
                 ).to_csv(OUT / "primary_argmax_k_histogram.csv", index=False)

    fig, axes = plt.subplots(3, 1, figsize=(9, 8), sharex=True)
    for b, (bins, ax) in enumerate(zip(etv.BINS, axes)):
        h = state["hist_max"][b]
        ax.step(edges_m[:-1], np.maximum(h, 0.5), where="post", color="tab:blue")
        ax.set_yscale("log")
        ax.axvline(obs[b], color="tab:red", ls="--")
        ax.set_title(f"{bins} bins: {n:,} Poisson nulls; largest {top[b][0][0]:.1f}, observed {obs[b]:.1f}",
                     fontsize=10)
        ax.set_ylabel("trials per 0.25")
    axes[-1].set_xlabel("scan maximum of ΔD")
    axes[-1].set_xlim(0, 380)
    fig.tight_layout()
    fig.savefig(OUT / "primary_null_distribution.png", dpi=160)

    print(json.dumps({"n": n, "rows": {k: (v["exceedances"], v["p_add_one"], round(v["sigma_add_one"], 3),
                                           round(v["cp95_sigma_one_sided"], 3)) for k, v in rows.items()},
                      "historical": historical, "dist": dist, "tail": tail,
                      "corr": np.round(corr, 3).tolist(), "seconds": seconds, "digest": digest}, indent=1))


if __name__ == "__main__":
    main()
