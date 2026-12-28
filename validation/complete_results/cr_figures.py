"""python cr_figures.py band <gfall.dat> -> results/fe_band.csv;  python cr_figures.py -> figures/fig1_fe.png, fig2_overview.png, fig3_power.png, fig4_molecules.png"""
import csv
import sys
from pathlib import Path

import numpy as np

CR = Path(__file__).resolve().parent
BLUE, ORANGE, GREEN, GRAY, INK = "#257de0", "#f47230", "#00b894", "#9aa1a9", "#30343a"


def band(path):
    import cr_kurucz as Q
    from cr_kurucz import MAIN, Spectrum, gen
    out = {}
    for n, x in (("NIST", Q.nist()), ("Kurucz", Q.kurucz(path))):
        S = Spectrum(n, x)
        S.tune()
        C = S.curve(MAIN, *S.draw("cox", gen(n, 79, 0), 2000))
        out[n] = np.column_stack([S.K, S.curves[MAIN], np.median(C, 0), np.quantile(C, .95, axis=0)])
    with open(CR / "results" / "fe_band.csv", "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["list", "k", "deviance", "clumped_median", "clumped_95"])
        for n, a in out.items():
            w.writerows([n, *(f"{v:.5g}" for v in r)] for r in a)


def style(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color("#c9ced4")
    ax.tick_params(colors=INK, labelsize=9, color="#c9ced4")


def fig1(plt):
    import pandas as pd
    d = pd.read_csv(CR / "results" / "fe_band.csv")
    f, A = plt.subplots(1, 2, figsize=(9.6, 3.7), sharey=False)
    for ax, (n, t) in zip(A, (("NIST", "NIST: 9,862 lines"), ("Kurucz", "Kurucz: 26,351 lines"))):
        q = d[d.list == n]
        ax.fill_between(q.k, 0, q.clumped_95, color="#e4e7eb", lw=0)
        ax.plot(q.k, q.deviance, color=BLUE, lw=1.6)
        i = (q.k - 31.3265).abs().idxmin()
        ax.plot(q.k[i], q.deviance[i], "o", ms=8, color=ORANGE, mec="white", mew=1.5)
        ax.annotate("k = 31.33", (q.k[i], q.deviance[i]), xytext=(8, 6), textcoords="offset points", fontsize=9, color=INK)
        ax.text(21, float(q.clumped_95.iloc[(q.k - 21).abs().argmin()]) * .68, "95% of\nclumped lists", fontsize=8.5, color="#5b636c", ha="center", va="center")
        ax.set_xlim(q.k.min(), 80)
        ax.set_ylim(0, None)
        ax.set_title(t, fontsize=10.5, loc="left", color=INK)
        ax.set_xlabel("k", color=INK)
        style(ax)
    A[0].set_ylabel("improvement of the fit (deviance)", color=INK)
    f.tight_layout()
    f.savefig(CR / "figures" / "fig1_fe.png", dpi=200)


def fig2(plt):
    R = [r for r in csv.DictReader(open(CR / "results.csv")) if r["null_adequate"] == "True"]
    kinds = [("conventional", "Conventional physics"), ("relation", "Relations between scales"), ("WCT against chance", "WCT quantity against chance"), ("WCT against conventional", "WCT against conventional physics"), ("one pair", "One pair of groups"), ("constant", "Fixed constants"), ("pattern", "A frequency beyond clumps")]
    f, ax = plt.subplots(figsize=(9.6, 4.6))
    from scipy.stats import norm
    g = np.random.default_rng(1)
    for i, (k, t) in enumerate(kinds[::-1]):
        q = [r for r in R if r["kind"] == k]
        ax.text(-3.1, i, f"{t} ({len(q)})", ha="right", va="center", fontsize=9.5, color=INK)
        for s, c, z in ((True, GREEN, 3), (False, GRAY, 2)):
            w = [r for r in q if (r["verdict"] == "survives all corrections") == s]
            ax.scatter([np.clip(norm.isf(float(r["p_search"])) if float(r["p_search"]) < 1 else -2.8, -2.8, 6) for r in w], i + g.uniform(-.22, .22, len(w)), s=44, color=c, edgecolor="white", lw=1, zorder=z)
    ax.set_yticks([])
    ax.set_xlim(-3, 5.2)
    ax.set_xlabel("σ of the single statement (searches inside it included); below −2.8 drawn at −2.8", color=INK)
    ax.scatter([], [], s=44, color=GREEN, label="survives the correction for all statements")
    ax.scatter([], [], s=44, color=GRAY, label="does not")
    ax.legend(loc="lower center", bbox_to_anchor=(.35, 1.0), ncol=2, frameon=False, fontsize=9)
    style(ax)
    ax.spines["left"].set_visible(False)
    ax.grid(axis="x", color="#eef0f2", zorder=0)
    f.tight_layout()
    f.savefig(CR / "figures" / "fig2_overview.png", dpi=200, bbox_inches="tight")


def fig3(plt):
    f, ax = plt.subplots(figsize=(7.4, 4.1))
    D = list(csv.DictReader(open(CR / "fe_power.csv")))
    for n, c, t, x, y in (("Kurucz, not in NIST", GREEN, "Kurucz,\nlines not\nin NIST", .004, .84), ("Kurucz, all", BLUE, "Kurucz,\nall lines", .152, .80), ("NIST", ORANGE, "NIST", .345, .75)):
        q = np.array([(float(r["amplitude"]), float(r["power"])) for r in D if r["list"] == n])
        ax.plot(*q.T, color=c, lw=2, marker="o", ms=5, mec="white", mew=.8)
        ax.text(x, y, t, color=INK, fontsize=9, va="center")
    ax.axvline(.25, color=GRAY, lw=1, ls="--")
    ax.text(.256, .12, "amplitude measured in NIST", color=INK, fontsize=9, va="bottom")
    ax.axhline(.05, color=GRAY, lw=.8, ls=":")
    ax.text(.6, .06, "false alarms 5%", color=INK, fontsize=8.5, ha="right", va="bottom")
    ax.set_xlim(-.005, .605), ax.set_ylim(0, 1.03)
    ax.set_xlabel("amplitude A of the wave put into clumped lists", color=INK), ax.set_ylabel("share of lists in which it is found", color=INK)
    ax.set_title("A wave as strong as in NIST would have shown up in Kurucz's list", loc="left", fontsize=11, color=INK)
    style(ax)
    f.tight_layout()
    f.savefig(CR / "figures" / "fig3_power.png", dpi=170)


def fig4(plt):
    import json
    M = json.loads((CR / "results" / "compare.json").read_text())["models"]
    L = [("calculated rotation", "Calculated rotation and vibration", BLUE), ("calculated groups", "Calculated groups, position and width", BLUE), ("earlier molecule", "Earlier molecule with nearest ω/B", BLUE), ("typical", "Typical curve of earlier molecules", BLUE), ("the same groups", "Calculated groups as points", BLUE),
         ("whole-number", "Whole-number ladder 1, 2, 3, …", GRAY), ("one pair", "One pair and a whole number", GRAY), ("k = 2", "k = 2π/ln q", GRAY), ("WCT loop, curvature", "WCT loop, term 2/3", ORANGE)]
    f, A = plt.subplots(1, 2, figsize=(9.8, 4.1), sharey=True)
    y = np.arange(len(L))[::-1]
    for ax, c, t in zip(A, ("agreement", "within_3_percent"), ("Agreement of the whole curve", "Highest peak within 3%")):
        for j, (a, n, col) in zip(y, L):
            v = next(m for q, m in M.items() if q.startswith(a))[c]
            if v is None:
                ax.text(.02, j, "gives no curve", va="center", fontsize=8.5, color=GRAY)
                continue
            ax.barh(j, v, color=col, height=.62)
            ax.text(v + .015, j, f"{v:.2f}" if c == "agreement" else f"{v:.0%}", va="center", fontsize=9, color=INK)
        ax.set_xlim(0, 1.08), ax.set_title(t, loc="left", fontsize=10.5, color=INK)
        ax.set_xticks([0, .5, 1], ["0", "0.5", "1"] if c == "agreement" else ["0", "50%", "100%"])
        style(ax)
        ax.tick_params(axis="y", length=0)
    A[0].set_yticks(y, [n for _, n, _ in L])
    f.tight_layout()
    f.savefig(CR / "figures" / "fig4_molecules.png", dpi=170)


if __name__ == "__main__":
    if sys.argv[1:2] == ["band"]:
        band(sys.argv[2])
    else:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        (CR / "figures").mkdir(exist_ok=True)
        fig1(plt), fig2(plt), fig3(plt), fig4(plt)
