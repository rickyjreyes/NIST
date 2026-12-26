"""Turn raw counts into p-values, intervals, corrections, verdicts and leaderboards: python hp_summary.py

Writes significance.json, significance.csv, leaderboard.csv.
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import beta, norm

HP = Path(__file__).resolve().parent
CS, SIG = HP.parent / "configuration_selection", HP.parent / "atomic_signatures"
TARGETS = ["Fe_II", "Co_I", "Cu_II", "Ag_II", "Co_II", "Ti_I"]
NULLS = ("cox", "levels", "poisson")
SPECTRA, EXTENDED, HISTORICAL = 94, 94 * 3 * 2, 1200


def tail(r, n, invalid=0):
    """p = (r+1)/(n+1), exact 95% Clopper-Pearson interval, one-sided sigma. Rejected trials count against the signal in p_conservative."""
    p = (r + 1) / (n + 1)
    lo = 0.0 if r == 0 else float(beta.ppf(.025, r, n - r + 1))
    hi = 1.0 if r == n else float(beta.ppf(.975, r + 1, n - r))
    return dict(exceedances=int(r), trials=int(n), p=p, ci95=[lo, hi], sigma=sigma(p), sigma_at_upper_bound=sigma(hi), p_conservative=(r + invalid + 1) / (n + invalid + 1))


def sigma(p):
    return float(norm.isf(p)) if p < 1 else None


def corrected(p, m):
    q = min(1.0, p * m)
    return dict(factor=m, p=q, sigma=sigma(q))


def holm(p):
    p = np.asarray(p, float)
    o = np.argsort(p)
    q = np.empty(len(p))
    q[o] = np.minimum(1, np.maximum.accumulate(p[o] * (len(p) - np.arange(len(p)))))
    return q


def verdict(cox_scan, others, stable, holdout):
    """Frozen rules of PROTOCOL.md section 4. others: scan p of every other adequate model."""
    if all(min(1, p * SPECTRA) < .01 for p in [cox_scan, *others]) and stable and holdout < .05:
        return "SURVIVES"
    return "CANDIDATE" if cox_scan < .01 and stable else "NOT_DISTINGUISHED_FROM_CLUMPING"


def priority(cox_p, holdout, stable, levels_p, unlisted):
    return int(cox_p < .05) + int(cox_p < .01) + int(holdout < .05) + int(stable) + int(levels_p < .05) + int(unlisted)


def sigma_k(n):
    p = SIG / "audit" / f"{n}.json"
    return json.loads(p.read_text())["bins"][1]["sigma_k"] if p.exists() else json.loads((CS / "blind_targets.json").read_text())[n]["sigma_k"]


def main():
    F = pd.read_csv(HP / "compare" / "features.csv").set_index("spectrum")
    L = json.loads((HP / "compare" / "leaderboard.json").read_text())
    adequate = {(a["species"], a["null"]): a["adequate"] for a in json.loads((HP / "compare" / "adequacy.json").read_text())}
    hold = {}
    for n in F.index:
        p = SIG / "results" / f"{n}.json"
        hold[n] = json.loads(p.read_text())["cox"]["p"]["T4"] if p.exists() else (L[n]["holdout"]["exceed_scan"] + 1) / (L[n]["holdout"]["trials"] + 1)
    out, rows = {}, []
    for n in TARGETS:
        R = {q: json.loads((HP / "runs" / f"{n}_{q}.json").read_text()) for q in NULLS}
        assert all(r["trials"] == 20_000_000 and r["audit_mismatches"] == 0 for r in R.values())
        v = dict(k=R["cox"]["k_reference"], lines=R["cox"]["lines"], observed=R["cox"]["observed_scan"], stable=bool(F.stable[n]), p_holdout=hold[n], models={})
        for q, r in R.items():
            m = dict(adequate=adequate[n, q], invalid=r["invalid"], largest_null=r["largest_null"], scan=tail(r["exceed_scan"], r["trials"], r["invalid"]), fixed=tail(r["exceed_fixed"], r["trials"], r["invalid"]))
            m["global_94"] = corrected(m["scan"]["p"], SPECTRA)
            m["extended_564"] = corrected(m["scan"]["p"], EXTENDED)
            if n == "Fe_II":
                m["historical_1200"] = corrected(m["scan"]["p"], HISTORICAL)
            v["models"][q] = m
            for s in ("fixed", "scan"):
                rows.append(dict(spectrum=n, k=v["k"], model=q, adequate=m["adequate"], statistic=s, exceedances=m[s]["exceedances"], trials=m[s]["trials"], invalid=m["invalid"], p=m[s]["p"], ci95_lo=m[s]["ci95"][0], ci95_hi=m[s]["ci95"][1],
                                 sigma=m[s]["sigma"], sigma_at_upper_bound=m[s]["sigma_at_upper_bound"], global_p_94=m["global_94"]["p"] if s == "scan" else np.nan, global_sigma_94=m["global_94"]["sigma"] if s == "scan" else np.nan, extended_p_564=m["extended_564"]["p"] if s == "scan" else np.nan))
        v["verdict"] = verdict(v["models"]["cox"]["scan"]["p"], [v["models"][q]["scan"]["p"] for q in ("levels", "poisson") if v["models"][q]["adequate"]], v["stable"], v["p_holdout"])
        out[n] = v
    (HP / "significance.json").write_text(json.dumps(out, indent=1) + "\n")
    pd.DataFrame(rows).to_csv(HP / "significance.csv", index=False, float_format="%.6g")

    B = []
    for n in F.index:
        c = {}
        for q in NULLS:
            if n in TARGETS:
                r = out[n]["models"][q]
                c[q], bad = r["scan"], r["invalid"]
            else:
                r = L[n][q]
                c[q], bad = (tail(r["exceed_scan"], r["trials"], r["invalid"]) if r["trials"] else None), r["invalid"]
        ku = F.k_unlisted[n]
        same = bool(np.isfinite(ku) and abs(ku - F.k[n]) <= 2 * sigma_k(n))
        lv = c["levels"]["p"] if c["levels"] else np.nan
        B.append(dict(spectrum=n, k=F.k[n], lines=int(F.lines[n]), stable=bool(F.stable[n]), amplitude=F.amplitude[n], peak=F.peak[n], trials=c["cox"]["trials"], exceed_cox=c["cox"]["exceedances"], p_cox=c["cox"]["p"], ci95_lo=c["cox"]["ci95"][0], ci95_hi=c["cox"]["ci95"][1],
                      sigma_cox=c["cox"]["sigma"], exceed_levels=c["levels"]["exceedances"] if c["levels"] else np.nan, p_levels=lv, exceed_poisson=c["poisson"]["exceedances"], p_poisson=c["poisson"]["p"], p_holdout=hold[n], same_k_in_unlisted_lines=same,
                      priority=priority(c["cox"]["p"], hold[n], F.stable[n], lv, same)))
    B = pd.DataFrame(B)
    W = pd.read_csv(HP.parent / "full_survey" / "ranking.csv").set_index("spectrum").loc[B.spectrum]  # all NIST lines, corrected test; shown for comparison, not used for either ranking
    for a, b in (("lines", "lines"), ("k", "k"), ("p_cox", "p"), ("verdict", "verdict")):
        B[f"survey_{b}"] = W[a].to_numpy()
    B["p_cox_holm"] = holm(B.p_cox)
    B["sigma_cox_holm"] = [sigma(p) for p in B.p_cox_holm]
    B["rank_significance"] = B.p_cox.rank(method="min").astype(int)
    B = B.sort_values(["priority", "p_cox"], ascending=[False, True])
    B["rank_priority"] = np.arange(1, len(B) + 1)
    B = B.sort_values("p_cox")
    B.to_csv(HP / "leaderboard.csv", index=False, float_format="%.6g")
    for n, v in out.items():
        print(n, v["verdict"], "holdout", round(v["p_holdout"], 4), {q: (m["adequate"], m["fixed"]["exceedances"], m["scan"]["exceedances"], f"p {m['scan']['p']:.3g}", f"{m['scan']['sigma']:.2f}s", f"glob {m['global_94']['p']:.3g}") for q, m in v["models"].items()})
    print(B[["rank_significance", "spectrum", "k", "lines", "stable", "p_cox", "p_cox_holm", "p_levels", "p_poisson", "p_holdout", "priority", "rank_priority"]].head(16).to_string(index=False))
    print(B.sort_values("rank_priority")[["rank_priority", "spectrum", "priority", "p_cox"]].head(12).to_string(index=False))


if __name__ == "__main__":
    main()
