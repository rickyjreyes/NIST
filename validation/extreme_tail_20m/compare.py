"""Cross-null comparison table and consistency tests, built from the artifacts."""

from __future__ import annotations

import json

import numpy as np
import pandas as pd
from scipy.stats import chisquare

import alt_nulls as A
import etv
from analyze import summarize

OUT = etv.HERE / "artifacts"
HIST_FACTOR = 1200


def by_null():
    primary = json.loads((OUT / "primary_results.json").read_text())
    adequacy = pd.read_csv(OUT / "null_adequacy.csv")
    leak = pd.read_csv(OUT / "injection_leakage.csv")
    removal = pd.read_csv(OUT / "injection_removal.csv")
    rec = pd.read_csv(OUT / "injection_recovery.csv")
    rows = []

    def diagnostics(name):
        a = adequacy[adequacy.null == name]
        lk = leak[(leak.null == name) & (leak.bins == etv.PRIMARY_BINS)].iloc[0]
        rm = removal[(removal.null == name) & (removal.bins == etv.PRIMARY_BINS)].set_index("data")
        rc = rec[(rec.null == name) & (rec.bins == etv.PRIMARY_BINS) & (rec.injected_amplitude == 0.26)].iloc[0]
        return {
            "adequacy_consistent": int(a.consistent.sum()), "adequacy_total": len(a),
            "leakage_fraction": lk.leakage_fraction_of_observed,
            "injected_survival": lk.injected_survival_fraction,
            "fixed_q999": rm.loc["original", "fixed_q999"],
            "fixed_q999_harmonic_removed": rm.loc["harmonic_removed", "fixed_q999"],
            "scan_q999": rm.loc["original", "scan_q999"],
            "scan_q999_harmonic_removed": rm.loc["harmonic_removed", "scan_q999"],
            "power_fixed_k_amp026": rc.power_fixed_k_at_null_q999,
            "power_scan_amp026": rc.power_scan_at_null_q999,
        }

    def row(name, n, per_bin_scan, per_bin_fixed, any_count, joint, extra):
        out = {"null": name, "trials": n, "joint_across_resolutions": joint}
        for bins, r_s, r_f in zip(etv.BINS, per_bin_scan, per_bin_fixed):
            s, f = summarize(r_s, n), summarize(r_f, n)
            out.update({f"scan_exceed_{bins}": r_s, f"scan_p_{bins}": s["p_add_one"],
                        f"scan_sigma_{bins}": s["sigma_add_one"],
                        f"scan_sigma_cp95_{bins}": s["cp95_sigma_one_sided"],
                        f"fixed_exceed_{bins}": r_f, f"fixed_p_{bins}": f["p_add_one"],
                        f"fixed_sigma_{bins}": f["sigma_add_one"]})
        sel = summarize(any_count, n)
        adj = min(1.0, HIST_FACTOR * sel["p_add_one"])
        adj95 = min(1.0, HIST_FACTOR * sel["cp95_upper_one_sided"])
        from scipy.stats import norm
        out.update({"any_of_three_exceed": any_count, "any_p": sel["p_add_one"], "any_sigma": sel["sigma_add_one"],
                    "any_sigma_cp95": sel["cp95_sigma_one_sided"], "historical_adjusted_p": adj,
                    "historical_adjusted_sigma": float(norm.isf(adj)),
                    "historical_adjusted_sigma_cp95": float(norm.isf(adj95))})
        out.update(extra)
        return out

    r = primary["rows"]
    rows.append(row("frozen_poisson (primary)", primary["n_trials"],
                    [r[f"scan_adjusted_bins{b}"]["exceedances"] for b in etv.BINS],
                    [r[f"conditional_fixed_k_bins{b}"]["exceedances"] for b in etv.BINS],
                    r["selection_any_of_three_own_observed"]["exceedances"], True,
                    diagnostics("frozen_poisson")))
    for name in A.NAMES:
        d = json.loads((A.OUT / f"{name}.json").read_text())
        rows.append(row(name, d["n"], [d["per_resolution"][str(b)]["exceed_scan"] for b in etv.BINS],
                        [d["per_resolution"][str(b)]["exceed_fixed_k"] for b in etv.BINS],
                        d["exceed_any"], d["joint_across_resolutions"], diagnostics(name)))
    return pd.DataFrame(rows)


def significance_long():
    """Every exceedance count with its p-value, sigma and exact bounds."""
    primary = json.loads((OUT / "primary_results.json").read_text())
    rows = []

    def add(null, bins, quantity, r, n):
        rows.append({"null": null, "bins": bins, "quantity": quantity, **summarize(r, n)})

    for b in etv.BINS:
        for quantity, key in (("scan", "scan_adjusted"), ("fixed_k", "conditional_fixed_k")):
            v = primary["rows"][f"{key}_bins{b}"]
            add("frozen_poisson", b, quantity, v["exceedances"], v["trials"])
    add("frozen_poisson", "any_of_3", "scan",
        primary["rows"]["selection_any_of_three_own_observed"]["exceedances"], primary["n_trials"])
    for name in A.NAMES:
        d = json.loads((A.OUT / f"{name}.json").read_text())
        for b in etv.BINS:
            v = d["per_resolution"][str(b)]
            add(name, b, "scan", v["exceed_scan"], d["n"])
            add(name, b, "fixed_k", v["exceed_fixed_k"], d["n"])
        add(name, "any_of_3", "scan", d["exceed_any"], d["n"])
    return pd.DataFrame(rows)


def marginal_check():
    """Do the canonical 5,000-null bootstrap and the joint 20M null share one law?

    Chi-square over 20 equal-probability cells of the 20M histogram."""
    hist = pd.read_csv(OUT / "primary_null_histogram.csv")
    rows = []
    for bins in etv.BINS:
        canon = pd.read_csv(etv.HERE / "reproduction" / f"fe_ion2_{bins}" / "nist_null.csv").null_max_deltaD
        counts = hist[f"count_{bins}"].to_numpy(float)
        cdf = np.cumsum(counts) / counts.sum()
        cut = np.unique(np.searchsorted(cdf, np.linspace(0, 1, 21)[1:-1]))
        edges = np.concatenate([[-np.inf], hist.deltaD_hi.to_numpy()[cut], [np.inf]])
        prob = np.diff(np.concatenate([[0.0], cdf[cut], [1.0]]))
        obs = np.histogram(canon, edges)[0]
        stat = chisquare(obs, prob / prob.sum() * obs.sum())
        rows.append({"bins": bins, "canonical_n": len(canon), "joint_n": int(counts.sum()),
                     "cells": len(prob), "chi2": float(stat.statistic), "p_value": float(stat.pvalue),
                     "canonical_median": float(canon.median()),
                     "joint_median": float(hist.deltaD_hi.to_numpy()[np.searchsorted(cdf, 0.5)])})
    return pd.DataFrame(rows)


def main():
    table = by_null()
    table.to_csv(OUT / "summary_by_null.csv", index=False)
    marginal_check().to_csv(OUT / "marginal_consistency.csv", index=False)
    significance_long().to_csv(OUT / "significance_by_null.csv", index=False)
    with pd.option_context("display.width", 250):
        print(table[["null", "scan_exceed_120", "scan_exceed_160", "scan_exceed_200", "fixed_exceed_160",
                     "any_of_three_exceed", "any_sigma", "historical_adjusted_sigma", "adequacy_consistent",
                     "leakage_fraction", "power_fixed_k_amp026"]].to_string(index=False))


if __name__ == "__main__":
    main()
