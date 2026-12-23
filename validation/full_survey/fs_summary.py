"""Rankings, verdicts and progress of the survey: python fs_summary.py. Writes ranking.csv, coherence.csv, simulations.json, progress.json."""
import json

import numpy as np
import pandas as pd
from scipy.stats import beta, norm

from fs_engine import FS, K_STAR
from fs_prospective import load
from relations import holm


def ci(r, n):
    return (0.0 if r == 0 else float(beta.ppf(.025, r, n - r + 1))), float(beta.ppf(.975, r + 1, n - r))


def main():
    T, rows, coh = load(), [], []
    deep = json.loads((FS / "deep.json").read_text()) if (FS / "deep.json").exists() else {}
    for d in T:
        for m, v in deep.get(d["spectrum"], {}).items():
            d["nulls"][m] |= v
        q = d["nulls"]
        p = {m: (v["scan"] + v["invalid"] + 1) / (v["trials"] + 1) for m, v in q.items()}
        c = q["cox"]
        lo, hi = ci(c["scan"], c["trials"] - c["invalid"])
        r = dict(spectrum=d["spectrum"], unseen=d["unseen"], lines=d["lines"], k=d["k"], k_lo=d["k_68"][0], k_hi=d["k_68"][1], recurrence_ratio=d["recurrence_ratio"], amplitude=d["amplitude"], phase=d["phase"], cycles=d["cycles"], stable=d["stable"], at_edge=d["at_edge"], peak=d["peak"],
                 second_peak=d["peaks"][1]["height"] / d["peak"] if len(d["peaks"]) > 1 else np.nan, trials_cox=c["trials"], exceed_cox=c["scan"], p_cox=p["cox"], ci95_lo=lo, ci95_hi=hi, sigma_cox=float(norm.isf(p["cox"])), p_local=(c["own"] + 1) / (c["trials"] + 1), p_k_star=(c["star"] + 1) / (c["trials"] + 1),
                 p_cautious=d["p_cox_averaged"], p_holdout=d["holdout"]["p"], **{f"p_{m}": p.get(m, np.nan) for m in ("levels", "sources", "poisson", "resmooth")}, **{f"adequate_{m}": q[m]["adequate"] if m in q else np.nan for m in ("cox", "levels", "sources", "poisson")},
                 at_old_window=d["old_window"].get("k_by_bins", [None, np.nan])[1], amplitude_interference=d["amplitude_interference"])
        r["other_adequate_models_below_01"] = all(p[m] < .01 for m in ("levels", "sources", "poisson") if m in q and q[m]["adequate"])
        rows.append(r)
        by = {v["n"]: v for v in d["coherence"]}
        e = d["coherence_reference"]
        coh.append(dict(spectrum=d["spectrum"], lines=d["lines"], k=d["k"], reference_size=e["n"], agreement=e["agreement"], agreement_clumped=e["clumped_mean"], p_clumped=e["p"], **{f"agreement_{n}": by[n]["agreement"] if n in by else np.nan for n in (200, 500, 1000, 2000, 4000, 6000, 8000)},
                        **{f"recovery_{n}": by[n]["recovery"] if n in by else np.nan for n in (200, 500, 1000, 2000, 4000)}, phase_agreement_200=by[200]["phase_agreement_45deg"] if 200 in by else np.nan, modes_200=by[200]["effective_modes"] if 200 in by else np.nan,
                        survives_removal=d["regions"]["survives_removal"], k_lower_half=d["regions"]["halves"][0]["k"], k_upper_half=d["regions"]["halves"][1]["k"], phase_difference_halves_deg=d["regions"]["phase_difference_halves_deg"], halves_agree=bool(max(abs(h["k"] - d["k"]) for h in d["regions"]["halves"]) <= np.log(10) / (d["decades"] * np.log(10) / 2))))
    R = pd.DataFrame(rows)
    ok = R.lines >= 200
    R["p_cox_holm"] = np.nan
    R.loc[ok, "p_cox_holm"] = holm(R.p_cox[ok].to_numpy())
    R["sigma_corrected"] = norm.isf(R.p_cox_holm.clip(upper=1 - 1e-12)).clip(min=0)
    R["verdict"] = np.where(~ok, "TOO_FEW_LINES", np.where((R.p_cox_holm < .01) & R.stable & (R.p_holdout < .05) & R.other_adequate_models_below_01, "VALIDATED", np.where((R.p_cox < .01) & R.stable, "CANDIDATE", "NOT_DISTINGUISHED_FROM_CLUMPING")))
    R = R.sort_values(["p_cox", "p_holdout"])
    R.insert(0, "rank", np.arange(1, len(R) + 1))
    R.to_csv(FS / "ranking.csv", index=False, float_format="%.6g")
    C = pd.DataFrame(coh).sort_values(["agreement_200", "agreement"], ascending=False, na_position="last")
    C.insert(0, "rank", np.arange(1, len(C) + 1))
    C.to_csv(FS / "coherence.csv", index=False, float_format="%.4g")
    sims = {d["spectrum"]: {m: {k: v[k] for k in ("trials", "scan", "own", "star", "invalid", "adequacy")} | dict(mismatches=v.get("mismatches")) for m, v in d["nulls"].items()} for d in T}
    (FS / "simulations.json").write_text(json.dumps(sims) + "\n")
    tot = sum(v["trials"] for q in sims.values() for v in q.values())
    M = json.loads((FS / "data" / "manifest.json").read_text())
    P = dict(spectra_done=len(T), spectra_eligible=255, lines_analysed=int(R.lines.sum()), lines_catalogued=sum(M[d["spectrum"]]["catalogued"] for d in T), simulated_spectra=tot, rejected_trials=sum(v["invalid"] for q in sims.values() for v in q.values()), audited_trials=200 * sum(len([m for m in q if m != "resmooth"]) for q in sims.values()),
             audit_mismatches=sum(v["mismatches"] or 0 for q in sims.values() for v in q.values()), stable=int(R.stable.sum()), at_edge=int(R.at_edge.sum()), verdicts=R.verdict.value_counts().to_dict(), below_05=int((R.p_cox[ok] < .05).sum()), below_01=int((R.p_cox[ok] < .01).sum()),
             above_sigma={m: {s: int((norm.isf(R[f"p_{m}"][ok]) >= s).sum()) for s in (3, 4, 5)} for m in ("cox", "levels", "sources", "poisson", "resmooth")}, adequate={m: int((R[f"adequate_{m}"] == True).sum()) for m in ("cox", "levels", "sources", "poisson")},  # noqa: E712
             near_k_star=int((np.abs(R.k - K_STAR)[R.stable] <= 1).sum()))
    (FS / "progress.json").write_text(json.dumps(P, indent=1) + "\n")
    print(json.dumps(P))
    print(R[["rank", "spectrum", "unseen", "lines", "k", "stable", "p_cox", "p_cox_holm", "p_cautious", "p_levels", "p_sources", "p_holdout", "verdict"]].head(25).round(5).to_string(index=False))
    print(C[["rank", "spectrum", "lines", "k", "agreement_200", "agreement_500", "agreement_clumped", "p_clumped", "phase_agreement_200", "modes_200", "halves_agree"]].head(15).to_string(index=False))


if __name__ == "__main__":
    main()
