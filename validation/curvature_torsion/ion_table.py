"""One row per spectrum with an observed k, predicted k by every rule, and a summary per element: python ion_table.py. Writes spectra.csv, elements.csv, results/ion_table.json.

R1 and R2 need nothing from a list, so they exist for all spectra: 255 of the survey and the later lists that were long enough for a k.
R3 and R4 need the names of the configurations: 199 + 243 lists.
error = ln(k predicted / k observed). Null for R1 and R2: predictions exchanged between spectra, and between whole elements (ions of an element are alike).
k_low, k_high: 68% interval of the observed k, known for the survey only."""
import json

import numpy as np
import pandas as pd

from arrays import PRIMARY
from energies import OUT
from geometry import CT, SL

RULES = {"R1": "R1 two modes", "R2": "R2 two orbitals, nothing from the list", "R3": f"R3 {PRIMARY}", "R4": f"R4 {PRIMARY}", "density": "R4 density ground rest", "size": "R4 size of the orbit", "HF": "R4 HF total energy", "measured energies": "R4 measured"}


def table():
    A = pd.read_csv(SL.parent / "full_survey" / "ranking.csv")[["spectrum", "lines", "k", "k_lo", "k_hi", "stable", "p_cox_holm"]].rename(columns=dict(k_lo="k_low", k_hi="k_high")).assign(set="survey")
    B = pd.read_csv(SL / "prospective.csv")
    B = B[B.k.notna()][["spectrum", "lines", "k"]].assign(set="later")
    T = pd.concat([A, B], ignore_index=True)
    I = pd.read_csv(CT / "ions.csv").set_index("ion")
    K = pd.read_csv(OUT / "k_each.csv.gz").set_index("spectrum")
    M = pd.read_csv(OUT / "match_each.csv.gz").set_index("spectrum")
    J = I.reindex(T.spectrum)
    T.insert(1, "element", T.spectrum.str.split("_").str[0])
    for c in ("Z", "charge", "electrons", "configuration", "outer"):
        T[c] = J[c].to_numpy()
    T["sqrt_lambda0_per_a0"], T["orbit_a0"], T["kappa_rms_per_a0"], T["tau_rms_per_a0"] = np.sqrt(J.lam3).to_numpy(), J.a.to_numpy(), np.sqrt(J.k2).to_numpy(), np.sqrt(J.tau2).to_numpy()
    T["ionization_eV"], T["geometric_gap_eV"] = J.ionization_energy.to_numpy(), J["ionization " + PRIMARY].to_numpy()
    T["k_R1"], T["k_R2"] = J.k_two_modes.to_numpy(), J.k_two_orbitals.to_numpy()
    for c in ("R3", "R4", "density", "size", "HF", "measured energies"):
        T[f"k_{c}"] = K[RULES[c]].reindex(T.spectrum).to_numpy()
    for c, v in (("geometry", PRIMARY), ("density", "density ground rest"), ("size", "size of the orbit"), ("HF", "HF total energy"), ("measured", "measured")):
        T[f"match_{c}"] = M[v].reindex(T.spectrum).to_numpy()
    return T.sort_values(["Z", "charge"]).reset_index(drop=True)


def test(k, p, element, draws=20000, seed=5):
    """Hits within 3 and 10 percent and median error, against predictions exchanged between spectra and between elements."""
    ok = np.isfinite(p) & (p > 0)
    k, p, element = np.log(k[ok]), np.log(p[ok]), element[ok]
    g = np.random.default_rng(seed)
    e = np.abs(p - k)
    out = dict(spectra=int(ok.sum()), median_error=float(np.median(e)), signed_median=float(np.median(p - k)))
    z = np.array([p[g.permutation(len(p))] - k for _ in range(draws // 4)])
    u = np.unique(element)
    where = {v: np.flatnonzero(element == v) for v in u}
    y = []
    for _ in range(draws // 4):  # element v gets the predictions of element w, repeated or cut to its number of ions
        o = g.permutation(u)
        q = np.empty(len(p))
        for v, w in zip(u, o):
            q[where[v]] = np.resize(p[where[w]], len(where[v]))
        y.append(q - k)
    for t in (.03, .1):
        s = float((e < t).mean())
        out[f"within_{int(100 * t)}pct"] = dict(share=s, exchanged=float((np.abs(z) < t).mean()), p=float((np.sum((np.abs(z) < t).mean(1) >= s - 1e-12) + 1) / (len(z) + 1)), p_elements=float((np.sum((np.abs(y) < t).mean(1) >= s - 1e-12) + 1) / (len(y) + 1)))
    from scipy.stats import spearmanr
    out["rank_correlation"] = float(spearmanr(k, p).statistic)
    zr = np.array([spearmanr(k, p[g.permutation(len(p))]).statistic for _ in range(1000)])
    out["rank_correlation_p"] = float((np.sum(np.abs(zr) >= abs(out["rank_correlation"])) + 1) / 1001)
    return out


def uncertainty(d, draws=5000, seed=6):
    """Does the predicted k lie in the 68% interval of the observed one, or within three times its width? A perfect theory: 68% and nearly all."""
    g, out = np.random.default_rng(seed), dict(half_width_of_the_interval=float(np.median(np.log(d.k_high / d.k_low)) / 2))
    for r in RULES:
        q = d[np.isfinite(d[f"k_{r}"])]
        p, k, lo, hi = (np.log(q[c].to_numpy(float)) for c in (f"k_{r}", "k", "k_low", "k_high"))
        out[r] = dict(spectra=len(q))
        for name, w in (("inside", 1), ("inside_three_times", 3)):
            f = lambda p: np.mean((p >= k + w * (lo - k)) & (p <= k + w * (hi - k)))
            z = np.array([f(p[g.permutation(len(p))]) for _ in range(draws)])
            out[r][name] = dict(share=float(f(p)), exchanged=float(z.mean()), p=float((np.sum(z >= f(p) - 1e-12) + 1) / (draws + 1)))
    return out


def rough(draws=1000):
    """Rank correlation and typical error of the k from rule R4, with the energies where they belong and exchanged within the ion. Whatever remains after the
    exchange comes from the number and the widths of the arrays, not from their energies."""
    from scipy.stats import rankdata

    from arrays import read
    from compare import Lists, null_within
    neutral = read().query("charge == 0").spectrum.unique()
    out = {}
    for tag in ("survey", "later"):
        L, out[tag] = Lists.read(tag), {}
        for v in (PRIMARY, "density ground rest", "size of the orbit", "HF total energy", "measured"):
            M, K = null_within(L, v, draws)  # K: ln(predicted / measured) for the real assignment, then for the exchanged ones
            ok, n0 = np.isfinite(K).all(0), np.isin(L.names, neutral)
            rho = np.array([np.corrcoef(rankdata(p), rankdata(L.k[ok]))[0, 1] for p in K[:, ok] + np.log(L.k[ok])])
            err = np.median(np.abs(K[:, ok]), 1)
            out[tag][v] = dict(spectra=int(ok.sum()), rank=dict(own=float(rho[0]), exchanged=float(rho[1:].mean()), p=float((np.sum(rho[1:] >= rho[0]) + 1) / (draws + 1))),
                               median_error=dict(own=float(err[0]), exchanged=float(err[1:].mean()), p=float((np.sum(err[1:] <= err[0]) + 1) / (draws + 1))))
            for name, x in (("neutral_curve", M[:, n0].mean(1)), ("neutral_within_10pct", np.nanmean(np.abs(K[:, n0]) < .1, 1))):
                out[tag][v][name] = dict(lists=int(n0.sum()), own=float(x[0]), exchanged=float(x[1:].mean()), p=float((np.sum(x[1:] >= x[0] - 1e-12) + 1) / (draws + 1)))
    return out


def main():
    T = table()
    T.to_csv(CT / "spectra.csv", index=False, float_format="%.5g")
    R = {}
    for tag, d in (("survey", T[T.set == "survey"]), ("later", T[T.set == "later"]), ("together", T)):
        R[tag] = {r: test(d.k.to_numpy(float), d[f"k_{r}"].to_numpy(float), d.Z.to_numpy()) for r in RULES}
    R["uncertainty"], R["rough"] = uncertainty(T[T.set == "survey"]), rough()
    err = lambda d, c: float(np.exp(np.abs(np.log(d[c] / d.k)).median())) if d[c].notna().any() else np.nan
    E = [dict(Z=int(z), element=d.element.iloc[0], spectra=len(d), k_lowest=d.k.min(), k_highest=d.k.max(), **{f"typical_factor_{r}": err(d, f"k_{r}") for r in RULES}, **{c: d[c].mean() for c in d if c.startswith("match_")}) for z, d in T.groupby("Z")]
    pd.DataFrame(E).to_csv(CT / "elements.csv", index=False, float_format="%.4g")
    (OUT / "ion_table.json").write_text(json.dumps(R, indent=1) + "\n")
    print({r: [(round(x[c]["share"], 3), round(x[c]["exchanged"], 3), round(x[c]["p"], 4)) for c in ("inside", "inside_three_times")] for r, x in R["uncertainty"].items() if isinstance(x, dict)}, R["uncertainty"]["half_width_of_the_interval"])
    for tag in ("survey", "later", "together"):
        for r, x in R[tag].items():
            print(tag, f"{r:18s} n {x['spectra']} median |ln| {x['median_error']:.2f} signed {x['signed_median']:+.2f} 3%: {x['within_3pct']['share']:.3f}/{x['within_3pct']['exchanged']:.3f} p {x['within_3pct']['p']:.4f} {x['within_3pct']['p_elements']:.4f} 10%: {x['within_10pct']['share']:.3f}/{x['within_10pct']['exchanged']:.3f} p {x['within_10pct']['p']:.4f} {x['within_10pct']['p_elements']:.4f} rank {x['rank_correlation']:+.2f} p {x['rank_correlation_p']:.3f}")


if __name__ == "__main__":
    main()
