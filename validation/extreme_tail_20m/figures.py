"""Figures, drawn only from committed artifacts."""

from __future__ import annotations

import json

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

import alt_nulls as A  # noqa: E402
import etv  # noqa: E402

OUT = etv.HERE / "artifacts"
ALL = ["frozen_poisson", *A.NAMES]


def null_ranges():
    primary = json.loads((OUT / "primary_results.json").read_text())
    rem = pd.read_csv(OUT / "injection_removal.csv")
    fig, axes = plt.subplots(1, 3, figsize=(13, 7), sharey=True)
    for bins, ax in zip(etv.BINS, axes):
        for y, name in enumerate(ALL):
            if name == "frozen_poisson":
                d = primary["null_distribution"][str(bins)]
                med, q, top, obs = d["median"], d["q999999"], d["largest_null"], d["observed"]
            else:
                d = json.loads((A.OUT / f"{name}.json").read_text())["per_resolution"][str(bins)]
                med, q, top, obs = d["null_median"], d["null_q999"], d["null_max"], d["observed"]
            ax.plot([med, top], [y, y], color="0.75", lw=2)
            ax.plot(med, y, "o", color="tab:blue")
            ax.plot(q, y, "|", color="tab:blue", ms=12, mew=2)
            ax.plot(top, y, "x", color="black")
            ax.axvline(obs, color="tab:red", ls="--", lw=1)
        ax.set_title(f"{bins} bins")
        ax.set_xscale("log")
        ax.set_xlabel("scan maximum of ΔD")
    axes[0].set_yticks(range(len(ALL)), ALL)
    axes[0].invert_yaxis()
    fig.suptitle("Null scan maxima: median (dot), upper quantile (bar; 99.9999% primary, 99.9% others), "
                 "largest (×); observed (red)", fontsize=10)
    fig.tight_layout()
    fig.savefig(OUT / "fig_null_ranges.png", dpi=150)
    plt.close(fig)


def background():
    bands = np.load(OUT / "null_curve_bands.npz")
    lines = etv.load_lines()
    r = etv.Resolution(lines, etv.PRIMARY_BINS)
    obs = etv.observed_canonical(r)[0]
    names = ["frozen_poisson", "nb_h1", "lgcp", "multiplet", "level_2000", "complete_L0.05_s0.3"]
    fig, axes = plt.subplots(len(names), 1, figsize=(10, 13), sharex=True)
    for name, ax in zip(names, axes):
        lo, med, hi = bands[f"{name}_{etv.PRIMARY_BINS}"]
        ax.fill_between(etv.K_GRID, lo, hi, alpha=0.3, color="tab:blue", label="null 95% (pointwise)")
        ax.plot(etv.K_GRID, med, color="tab:blue", lw=1, label="null median")
        ax.plot(obs.k, obs.deltaD, color="black", lw=0.8, label="observed")
        ax.set_yscale("log")
        ax.set_ylim(0.05, 800)
        ax.set_title(name, fontsize=10)
        ax.set_ylabel("ΔD(k)")
    axes[0].legend(fontsize=8, ncol=3)
    axes[-1].set_xlabel("k")
    fig.tight_layout()
    fig.savefig(OUT / "fig_background_fidelity.png", dpi=140)
    plt.close(fig)


def injection():
    rec = pd.read_csv(OUT / "injection_recovery.csv")
    leak = pd.read_csv(OUT / "injection_leakage.csv")
    rec, leak = rec[rec.bins == etv.PRIMARY_BINS], leak[leak.bins == etv.PRIMARY_BINS]
    fig, axes = plt.subplots(2, 2, figsize=(12, 9))
    groups = {"frozen / refit / dispersion": ["frozen_poisson", "resmooth", "nb_h0", "nb_h1", "lgcp"],
              "line structure": ["multiplet", "level_500", "level_1000", "level_2000", "level_4000"]}
    for (title, names), ax in zip(groups.items(), axes[0]):
        for name in names:
            d = rec[rec.null == name]
            ax.plot(d.injected_amplitude, d.power_fixed_k_at_null_q999, "o-", label=name)
        ax.set_title(f"{title}: detection at fixed k (null 99.9%)", fontsize=10)
        ax.set_xlabel("injected amplitude")
        ax.set_ylim(-0.02, 1.02)
        ax.legend(fontsize=8)
    d = rec[rec.null.str.startswith("complete_")]
    for name, g in d.groupby("null", sort=False):
        axes[1, 0].plot(g.injected_amplitude, g.power_fixed_k_at_null_q999, "o-", label=name[9:])
    axes[1, 0].set_title("completeness fields: detection at fixed k", fontsize=10)
    axes[1, 0].set_xlabel("injected amplitude")
    axes[1, 0].set_ylim(-0.02, 1.02)
    axes[1, 0].legend(fontsize=7, ncol=2)
    axes[1, 1].barh(range(len(leak)), leak.leakage_fraction_of_observed)
    axes[1, 1].set_yticks(range(len(leak)), leak.null, fontsize=7)
    axes[1, 1].invert_yaxis()
    axes[1, 1].set_title("coherent harmonic retained by the null (fraction of observed)", fontsize=10)
    fig.tight_layout()
    fig.savefig(OUT / "fig_injection.png", dpi=140)
    plt.close(fig)


def sensitivity():
    t = pd.read_csv(OUT / "sensitivity_baselines.csv")
    fig, axes = plt.subplots(2, 1, figsize=(11, 7), sharex=True)
    names = list(t[t.bins == etv.BINS[0]].baseline)
    for bins, g in t.groupby("bins"):
        x = [names.index(b) for b in g.baseline]
        axes[0].plot(x, g.scan_max, "o", label=f"{bins} bins: scan max")
        axes[0].plot(x, g.deltaD_at_k_ref, "+", color="black")
        axes[1].plot(x, g.k_best, "o")
    axes[0].set_yscale("log")
    axes[0].set_ylabel("ΔD (+ = at k_ref)")
    axes[0].legend(fontsize=8)
    axes[1].axhline(etv.K_REF, color="tab:red", lw=1, ls="--")
    axes[1].set_ylabel("best k")
    axes[1].set_xticks(range(len(names)), names, rotation=60, fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT / "fig_sensitivity_baselines.png", dpi=140)
    plt.close(fig)


if __name__ == "__main__":
    null_ranges()
    background()
    injection()
    sensitivity()
