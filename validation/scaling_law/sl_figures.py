"""Charts of this study: python sl_figures.py [name ...]. Run after all analyses. Writes figures/*.png and figures/pdf/*.pdf."""
import json
import sys

import matplotlib.colors as mc
import numpy as np
import pandas as pd

from model import FS, SL
sys.path.insert(0, str(FS))
import fs_figures as f  # noqa: E402
from fs_figures import AQUA, BLUE, BLUES, GRID, INK, MUTED, ORANGE, SOFT, VIOLET, cell, grid, line, nice, plt, title  # noqa: E402

f.base.F = SL / "figures"
save = f.save
J = lambda n: json.loads((SL / n).read_text())
ROMAN = [""] + "I II III IV V VI VII VIII IX X XI XII XIII XIV XV XVI XVII XVIII XIX XX".split()
KG = np.linspace(.5, 80, 2500)


def database():
    return pd.read_csv(SL / "atomic_scaling_database.csv")


# ------------------------------------------------------------------- periodic tables
def periodic(values, norm, name, head, sub, label, ticks, mark=None):
    """One small square for every ion of the element, neutral atom first."""
    D = database()
    fig, ax = plt.subplots(figsize=(12.6, 6.6))
    for z, q in D.groupby("Z"):
        r, c = cell(z)
        q = q.sort_values("charge")
        ax.add_patch(plt.Rectangle((c, -r), .95, .95, fc="white", ec="#cfd6de", lw=.7))
        ax.text(c + .06, -r + .80, q.element.iloc[0], ha="left", va="center", fontsize=8.5, weight="bold")
        ax.text(c + .90, -r + .80, ROMAN[q.charge.iloc[0] + 1] + ("" if len(q) == 1 else "–" + ROMAN[q.charge.iloc[-1] + 1]), ha="right", va="center", fontsize=5, color=MUTED)
        for i, (_, d) in enumerate(q.iterrows()):
            v = values(d)
            x, y = c + .07 + .21 * (i % 4), -r + .465 - .205 * (i // 4)
            ax.add_patch(plt.Rectangle((x, y), .18, .18, fc=BLUES(norm(v)) if np.isfinite(v) else "white", ec=ORANGE if mark is not None and mark(d) else "#aab4bf", lw=1.6 if mark is not None and mark(d) else .4))
    ax.set_xlim(.9, 19.05)
    ax.set_ylim(-9.4, .05)
    ax.set_aspect("equal")
    ax.axis("off")
    b = fig.colorbar(plt.cm.ScalarMappable(norm, BLUES), ax=ax, shrink=.6, pad=.01, label=label)
    b.set_ticks(ticks[0], labels=ticks[1])
    b.ax.minorticks_off()
    if mark is not None:
        ax.legend(handles=[line(ORANGE, "candidates of the survey", marker="s", mfc="none", ls="", mew=1.6, ms=7)], frameon=False, loc="upper center", bbox_to_anchor=(.42, .93), fontsize=9)
    title(fig, head, sub)
    save(fig, name)


def fig1():
    t = [8, 12, 20, 30, 50, 80]
    periodic(lambda d: d.k, mc.LogNorm(8, 80), "fig1_periodic_frequency", "Best recurrence frequency k of all 255 spectra", "One square per ion, neutral atom first, four in a row. The label gives the first and last ionization stage. Light: slow recurrence, dark: fast.", "frequency k (logarithmic)", (t, t))


def fig2():
    t = [1.08, 1.13, 1.2, 1.3, 1.5, 2.0]
    periodic(lambda d: np.log(d.recurrence_ratio), mc.LogNorm(np.log(1.08), np.log(2.2)), "fig2_periodic_ratio", "Recurrence ratio exp(2π/k) of all 255 spectra", "Energy factor after which the pattern repeats. Same data as the frequency map: a slow recurrence means a large ratio.", "recurrence ratio", (np.log(t), t))


def fig3():
    t = [0, 1, 2, 3, 4, 5, 6, 7]
    periodic(lambda d: -np.log10(d.p_cox), mc.Normalize(0, 7.5), "fig3_periodic_significance", "How surprising is the peak? p-value against random clumps of lines", "One test per spectrum, not corrected for 242 tests. After correction only Pt VII and Pt VIII stay below 0.01.", "p-value (Cox background)", (t, ["1", "0.1", "0.01", "0.001", "10⁻⁴", "10⁻⁵", "10⁻⁶", "10⁻⁷"]), lambda d: d.verdict == "CANDIDATE")


# ------------------------------------------------------------------- progressions
def chains(kind, cols, name, head, sub, xlabel, tag):
    P = pd.read_csv(SL / "progressions.csv")
    P = P[P.kind == kind].reset_index(drop=True)
    D = database().set_index("spectrum")
    rows = int(np.ceil(len(P) / cols))
    fig, axs = plt.subplots(rows, cols, figsize=(1.62 * cols, 1.75 * rows), sharey=True, gridspec_kw=dict(hspace=.5, wspace=.1))
    for ax, (_, r) in zip(axs.flat, P.iterrows()):
        s, k = r.spectra.split(), np.array([float(v) for v in r.k.split()])
        t = np.array([np.nan if v == "-" else float(v) for v in r.k_theory.split()])
        x = D.loc[s, "charge" if kind == "element" else "Z"].to_numpy()
        ax.plot(x, k, color=BLUE, lw=1.3, zorder=2)
        st = D.loc[s, "stable"].astype(bool).to_numpy()
        ax.plot(x[st], k[st], "o", color=BLUE, ms=5.5, mec="white", mew=.6, zorder=3)
        ax.plot(x[~st], k[~st], "o", mfc="white", mec=BLUE, ms=5, zorder=3)
        ax.plot(x, t, "D", color=ORANGE, ms=3.8, mec="white", mew=.5, zorder=4)
        ax.set_yscale("log")
        ax.set_ylim(7.5, 88)
        ax.set_yticks([10, 20, 40, 80], ["10", "20", "40", "80"])
        ax.minorticks_off()
        ax.set_xlim(x.min() - .6, x.max() + .6)
        ax.set_xticks(x if len(x) <= 5 else x[:: int(np.ceil(len(x) / 5))])
        if kind == "element":
            ax.set_xticklabels([ROMAN[v + 1] for v in ax.get_xticks().astype(int)])
        else:
            ax.set_xticklabels([D.element[s[list(x).index(v)]] for v in ax.get_xticks()])
        ax.tick_params(labelsize=7.5, length=2)
        ax.set_title(tag(D.loc[s[0]]), fontsize=9.5, loc="left", weight="bold", pad=3)
        grid(ax)
    for ax in axs.flat[len(P):]:
        ax.axis("off")
    fig.supxlabel(xlabel, fontsize=10, y=.055)
    fig.supylabel("best frequency k", fontsize=10, x=.075)
    fig.legend(handles=[line(BLUE, "measured, stable", marker="o", ls="", ms=6), line(BLUE, "measured, depends on settings", marker="o", mfc="white", ls="", ms=6), line(ORANGE, "conventional theory, nothing fitted", marker="D", ls="", ms=5)], frameon=False, ncol=3, loc="upper center", bbox_to_anchor=(.51, .035), fontsize=9.5)
    title(fig, head, sub)
    save(fig, name)


def fig4():
    chains("element", 8, "fig4_elements", "Frequency along the ionization stages of every element with three neighbouring stages", "32 elements. Of the 22 with four or more stages only platinum moves one way at every step. Sulfur falls over seven stages, then jumps back.", "ionization stage", lambda d: d.element)


def fig5():
    chains("isoelectronic", 9, "fig5_isoelectronic", "Frequency along every isoelectronic sequence with three neighbouring members", "36 sequences: the number of electrons stays, the nuclear charge grows. On average k falls slightly; no sequence of five or more is ordered.", "element (growing nuclear charge)", lambda d: f"{d.electrons} electrons")


# ------------------------------------------------------------------- platinum
def fig6():
    M, K = J("platinum/moves.json"), database().set_index("spectrum").k
    names = ["Pt_IV", "Pt_V", "Pt_VI", "Pt_VII", "Pt_VIII"]
    fig = plt.figure(figsize=(12.8, 5.6))
    g = fig.add_gridspec(5, 2, width_ratios=[1.12, 1], wspace=.2, hspace=.18)
    for i, n in enumerate(names):
        ax = fig.add_subplot(g[i, 0])
        z = np.load(SL / "match" / f"{n}.npz")
        for c, col, w in ((z["obs"], BLUE, 1.9), (z["labels"], ORANGE, 1.5)):
            ax.plot(KG, c / np.nanmax(c), color=col, lw=w)
        ax.axvline(float(z["k"]), color=BLUE, lw=.8, ls=(0, (3, 3)))
        ax.set_xlim(10, 80)
        ax.set_ylim(0, 1.1)
        ax.set_yticks([])
        ax.text(79.5, .78, nice(n), ha="right", fontsize=10, weight="bold")
        if i < 4:
            ax.set_xticklabels([])
        if i == 0:
            ax.set_title("Strength of the recurrence, each curve scaled to its maximum", fontsize=10, loc="left")
            ax.legend(handles=[line(BLUE, "measured", lw=2), line(ORANGE, "Hartree–Fock, no line position used", lw=1.6)], frameon=False, fontsize=8.5, loc="upper left", bbox_to_anchor=(.38, 1.04))
        ax.grid(axis="x", color=GRID, lw=.7)
    ax.set_xlabel("frequency k")
    ax = fig.add_subplot(g[:, 1])
    x = np.linspace(.33, 1.7, 200)
    for m, l in ((1, "1st order"), (2, "2nd order"), (3, "3rd order"), (4, "4th order")):
        ax.plot(x, 2 * np.pi * m / x, color=SOFT, lw=1.6, zorder=1)
        ax.text(1.7, 2 * np.pi * m / 1.7, f" {l}", color=MUTED, fontsize=9, va="center")
    for n, v in M.items():
        p = n in names
        ax.plot(v["gap"], K[n], "o" if p else "s", color=BLUE if p else AQUA, ms=9 if p else 7.5, mec="white", zorder=3)
        dx, dy, ha = dict(Re_V=(.02, 1.06, "left"), Re_IV=(.018, 1.0, "left"), Ir_IV=(.02, 1.05, "left"), W_IV=(.02, 1.03, "left"), Pt_VIII=(.015, .93, "left"), Ga_VI=(-.0, 1.08, "center"), Ni_V=(0, .90, "center"), Pt_VII=(.015, 1.05, "left"), Pt_VI=(.015, 1.05, "left"), Pt_V=(.015, 1.05, "left"), Pt_IV=(-.018, .94, "right")).get(n, (.015, 1.04, "left"))
        ax.text(v["gap"] + dx, K[n] * dy, nice(n), fontsize=9, ha=ha, va="center")
    ax.set_yscale("log")
    ax.set_yticks([5, 10, 15, 20, 30, 40], ["5", "10", "15", "20", "30", "40"])
    ax.minorticks_off()
    ax.set_ylim(3.4, 48)
    ax.set_xlim(.33, 1.92)
    ax.set_xlabel("ln(E₂ / E₁), logarithmic distance of the two transition arrays")
    ax.set_title("Measured k against 2πm / ln(E₂/E₁)", fontsize=10, loc="left")
    ax.legend(handles=[line(BLUE, "platinum", marker="o", ls="", ms=8), line(AQUA, "other ions with the same two arrays", marker="s", ls="", ms=7)], frameon=False, fontsize=9, loc="lower left")
    grid(ax, "both")
    title(fig, "Platinum: two groups of lines interfere", "Left: theory gives the curves from the names of the shells alone. Right: the distance of the groups grows with charge, so k falls along one branch.")
    save(fig, "fig6_platinum")


# ------------------------------------------------------------------- laws
KIND = {"atomic structure": (BLUE, "atomic structure, no energy fitted"), "WCT": (ORANGE, "WCT and confinement"), "scale invariance": (VIOLET, "one frequency for all"), "coverage": (VIOLET, None), "empirical": (AQUA, "fitted power laws and neighbours"), "description": (SOFT, "uses measured positions (upper limit, not a prediction)")}


def fig7():
    C = pd.read_csv(SL / "candidates.csv").sort_values("total_element").rename(columns=dict(total_element="total"))
    fig, ax = plt.subplots(figsize=(10.6, 8.2))
    for i, r in enumerate(C.itertuples()):
        col = KIND[r.kind][0]
        ax.plot([0, r.total], [i, i], color=col, lw=2, alpha=.5, solid_capstyle="butt")
        ax.plot(r.total, i, "o", color=col, ms=9, mec="white", zorder=3)
        if r.total > 30 or r.total < -3:
            ax.text(r.total + (2 if r.total > 0 else -2), i, f"{r.total:+.0f}", va="center", ha="left" if r.total > 0 else "right", fontsize=9)
    ax.axvline(0, color=INK, lw=1)
    m = C.null_max.max()
    ax.axvspan(-m, m, color="#eef1f5", zorder=0)
    ax.text(m + .6, -.9, "gray: range that chance reaches", fontsize=8.5, color=MUTED, va="center")
    ax.set_yticks(range(len(C)), C.law, color=INK)
    ax.set_ylim(-1.5, len(C) - .3)
    ax.set_xlabel("held-out gain over “no knowledge”, in nats, all 242 spectra (each element predicted from the others)")
    grid(ax, "x")
    seen = []
    for k, (c, l) in KIND.items():
        if l and (C.kind == k).any():
            seen.append(line(c, l, marker="o", ls="", ms=8))
    ax.legend(handles=seen, frameon=False, loc="lower right", fontsize=9, bbox_to_anchor=(1, .06))
    title(fig, "Which law predicts the best frequency of an unseen element?", "Laws built on calculated transition arrays gain 36 to 74 nats. The best power law gains 14, WCT and confinement laws 0 to 3.")
    save(fig, "fig7_laws")


def fig8():
    A, E = J("agreement.json"), J("posthoc/energy.json")
    B, V = A["by_charge"], J("posthoc/measured.json")["survey"]["measured lines only"]["by_charge"]
    fig, axs = plt.subplots(1, 2, figsize=(12.2, 4.3), gridspec_kw=dict(wspace=.24))
    ax, x = axs[0], np.arange(len(B))
    ax.plot(x, [b["match"] for b in B], "-o", color=BLUE, lw=2, ms=8, mec="white")
    ax.plot(x, [V[b["charge"]]["match"] for b in B], "-o", color=AQUA, lw=2, ms=8, mec="white")
    ax.plot(x, [b["others"] for b in B], "-o", color=SOFT, lw=2, ms=8, mec="white")
    ax.text(6.12, B[-1]["match"], "same ion,\nall lines", fontsize=9, va="center")
    ax.text(6.12, V["9+"]["match"], "same ion, measured\nlines only (4 lists)", fontsize=9, va="center")
    ax.text(6.12, B[-1]["others"], "other ions", fontsize=9, va="center", color=MUTED)
    ax.set_xlim(-.3, 7.75)
    ax.set_ylim(0, .62)
    ax.set_xticks(x, [f"{b['charge']}\n({b['spectra']})" for b in B])
    ax.set_xlabel("charge of the ion (number of spectra)")
    ax.set_title("Mean correlation of measured and calculated curve", fontsize=10, loc="left")
    grid(ax)
    ax = axs[1]
    D = database()
    D = D[D.lines >= 200]
    cls = pd.cut(D.charge, [-1, 0, 1, 2, 3, 5, 8, 40], labels=[b["charge"] for b in B])
    rng = np.random.default_rng(0)
    for i, b in enumerate(B):
        k = D.k[cls == b["charge"]].to_numpy()
        ax.plot(i + rng.uniform(-.17, .17, len(k)), k, "o", color=SOFT, ms=4, mec="white", mew=.4)
    lim = [1 / e["error_68"] for e in E]
    ax.plot(x, lim, "_", color=ORANGE, ms=30, mew=3)
    ax.set_yscale("log")
    ax.set_ylim(5.5, 170)
    ax.set_yticks([10, 20, 40, 80], ["10", "20", "40", "80"])
    ax.minorticks_off()
    ax.set_xticks(x, [b["charge"] for b in B])
    ax.set_xlabel("charge of the ion")
    ax.set_title("k of each list, and the k up to which theory is accurate enough", fontsize=10, loc="left")
    ax.legend(handles=[line(SOFT, "k of the survey lists", marker="o", ls="", ms=6), line(ORANGE, "limit: k × error of ln E = 1", lw=3)], frameon=False, fontsize=9, loc="upper left", bbox_to_anchor=(.0, 1.02), ncol=2)
    grid(ax)
    title(fig, "Calculated spectra reproduce the measured recurrence, best for ions of charge 3 and more", "Conventional atomic theory from the names of the shells; no line position is used. Reason for the rise: relative energy errors shrink with charge.")
    save(fig, "fig8_theory_match")


def fig9():
    """Measured and calculated curves: best, median and worst matches, not a selection of successes."""
    A = pd.read_csv(SL / "agreement.csv").sort_values("match", ascending=False).reset_index(drop=True)
    n = len(A)
    pick = [("best four", [0, 1, 2, 3]), ("around the median", [n // 2 - 2, n // 2 - 1, n // 2, n // 2 + 1]), ("worst four", [n - 4, n - 3, n - 2, n - 1])]
    fig, axs = plt.subplots(3, 4, figsize=(13, 6), sharex=True, gridspec_kw=dict(hspace=.42, wspace=.08))
    for r, (lab, idx) in enumerate(pick):
        for ax, i in zip(axs[r], idx):
            s = A.spectrum[i]
            z = np.load(SL / "match" / f"{s}.npz")
            for c, col, w in ((z["obs"], BLUE, 1.5), (z["labels"], ORANGE, 1.3)):
                ax.plot(KG, c / np.nanmax(c), color=col, lw=w)
            ax.set_yticks([])
            ax.set_xlim(8, 80)
            ax.set_ylim(0, 1.05)
            ax.set_title(f"{nice(s)}, correlation {A.match[i]:.2f}", fontsize=9.5, loc="left")
            ax.grid(axis="x", color=GRID, lw=.7)
        axs[r, 0].set_ylabel(lab, fontsize=10)
    for ax in axs[2]:
        ax.set_xlabel("frequency k")
    fig.legend(handles=[line(BLUE, "measured", lw=2), line(ORANGE, "conventional theory", lw=2)], frameon=False, ncol=2, loc="upper right", bbox_to_anchor=(.905, .955), fontsize=9)
    title(fig, "Measured and calculated curves", f"From the best to the worst of {n} spectra.")
    save(fig, "fig9_examples")


def fig10():
    """Two-array frequency of every d-shell ion."""
    M = pd.read_csv(SL / "dshell_map.csv")
    M = M[M.ratio > 1]
    D = database().set_index("spectrum")
    fig, axs = plt.subplots(1, 3, figsize=(16.2, 4.8), sharey=True, gridspec_kw=dict(wspace=.06))
    nm = mc.LogNorm(1.4, 8)
    for ax, (row, q) in zip(axs, M.groupby("row")):
        for r in q.itertuples():
            ax.add_patch(plt.Rectangle((r.N - .48, r.charge - .48), .96, .96, fc=BLUES(nm(r.ratio)), ec="white", lw=1))
            s = f"{r.element}_{ROMAN[r.charge + 1]}"
            ink = "white" if nm(r.ratio) > .55 else INK
            ax.text(r.N, r.charge + .14, r.element, ha="center", va="center", fontsize=8.5, color=ink)
            ax.text(r.N, r.charge - .2, f"{r.ratio:.2f}", ha="center", va="center", fontsize=7, color=ink)
            if s in D.index and D.lines[s] >= 200:
                ax.add_patch(plt.Rectangle((r.N - .44, r.charge - .44), .88, .88, fill=False, ec=ORANGE, lw=1.6))
        ax.set_xlim(.4, 9.6)
        ax.set_ylim(1.4, 8.6)
        ax.set_xticks(range(1, 10))
        ax.set_xlabel("electrons in the d shell")
        ax.set_title(f"{row}d series", fontsize=10.5, loc="left")
        ax.tick_params(length=0)
    axs[0].set_ylabel("charge of the ion")
    b = fig.colorbar(plt.cm.ScalarMappable(nm, BLUES), ax=axs, pad=.01, label="E(d→p) / E(s→p)")
    b.set_ticks([1.5, 2, 3, 4, 6, 8], labels=["1.5", "2", "3", "4", "6", "8"])
    b.ax.minorticks_off()
    title(fig, "Energy ratio of the two resonance arrays in every d-shell ion, from Hartree–Fock", "For ions with two dominant arrays the measured recurrence ratio λ obeys λ^(m+δ) = this ratio. Orange frames: ions of the survey.")
    save(fig, "fig10_dshell_map")


def fig11():
    O = pd.read_csv(SL / "ordinary.csv")
    fig, ax = plt.subplots(figsize=(7.6, 6.4))
    c = O.verdict == "CANDIDATE"
    x = np.array([.002, 1.2])
    ax.plot(x, x, color=INK, lw=1)
    ax.plot(O.height_theory[~c], O.height[~c], "o", color=SOFT, ms=6, mec="white")
    ax.plot(O.height_theory[c], O.height[c], "o", color=ORANGE, ms=9, mec="white")
    off = dict(Pt_VIII=(1.08, 1.0, "left"), Pt_VII=(1.08, .97, "left"), Pt_VI=(1.08, 1.0, "left"), Hg_II=(.93, 1.08, "right"), Ca_III=(.93, 1.05, "right"), Kr_III=(1.08, .95, "left"))
    for r in O[c].itertuples():
        a, b, h = off.get(r.spectrum, (1.08, 1, "left"))
        ax.text(r.height_theory * a, r.height * b, nice(r.spectrum), fontsize=9.5, ha=h, va="center")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(.0015, 1.3)
    ax.set_ylim(.0015, 1.3)
    ax.set_xlabel("height of the highest peak per line, conventional theory (median of 200 versions)")
    ax.set_ylabel("the same, measured")
    ax.legend(handles=[line(ORANGE, "candidates of the survey", marker="o", ls="", ms=8), line(SOFT, "other spectra", marker="o", ls="", ms=6), line(INK, "equal", lw=1)], frameon=False, loc="upper left", fontsize=9)
    grid(ax, "both")
    title(fig, "Ordinary atomic structure gives peaks as high as the measured ones", "Of the eight candidates, six can be calculated. Zr I and Nb I have too few labelled lines.")
    save(fig, "fig11_heights")


def fig12():
    P, Q = J("prospective.json"), pd.read_csv(SL / "prospective.csv").set_index("spectrum")
    V, W = J("posthoc/measured.json")["tier_b"], pd.read_csv(SL / "posthoc" / "measured.csv")
    W = W[W.set == "tier_b"].set_index("spectrum")
    Q = Q[Q.strict & Q.k.notna()]
    only = V["measured lines only"]
    fig = plt.figure(figsize=(14, 4.7))
    g = fig.add_gridspec(1, 3, width_ratios=[1.25, 1, 1], wspace=.26)
    ax = fig.add_subplot(g[0])
    for i, (v, m) in enumerate(((Q.tier_a_match.dropna(), P["tier_a"]["match"]), (Q.tier_b_match.dropna(), P["tier_b"]["match"]), (W.match_measured.dropna(), only["match"]))):
        ax.plot(i + np.random.default_rng(i).uniform(-.15, .15, len(v)), v, "o", color=SOFT, ms=4.5, mec="white", mew=.4)
        ax.plot([i - .32, i + .32], [m["mean"]] * 2, color=BLUE, lw=3)
        ax.plot([i - .32, i + .32], [m["shuffled"]] * 2, color=ORANGE, lw=3)
        ax.text(i + .35, m["mean"], f"{m['mean']:.2f}", fontsize=9, va="center")
        ax.text(i + .35, m["shuffled"], f"{m['shuffled']:.2f}", fontsize=9, va="center")
    ax.axhline(0, color=INK, lw=.8)
    ax.set_xticks([0, 1, 2], ["A: Z, charge,\nline count", "B: names of\nthe shells", "B, measured\nlines only"], color=INK, fontsize=9)
    ax.set_xlim(-.5, 2.65)
    ax.set_title("Correlation of measured and predicted curve", fontsize=10, loc="left")
    ax.legend(handles=[line(SOFT, "one list", marker="o", ls="", ms=5), line(BLUE, "mean, own prediction", lw=3), line(ORANGE, "mean, shuffled predictions", lw=3)], frameon=False, fontsize=8.5, loc="lower center", bbox_to_anchor=(.5, -.36), ncol=3, columnspacing=1.2)
    grid(ax)
    none = set(W.index[W.measured == 0])
    for j, (t, l) in enumerate((("tier_a", "Tier A"), ("tier_b", "Tier B"))):
        ax = fig.add_subplot(g[j + 1])
        q = Q[Q[f"{t}_k"].notna()]
        ax.plot([8, 80], [8, 80], color=INK, lw=1)
        calc = q.index.isin(none)
        for m, kw in ((calc, dict(mfc="none", mec=BLUE, mew=1.1, ms=5.5, zorder=2)), (~calc, dict(color=BLUE, mec="white", ms=6, zorder=3))):
            ax.plot(q[f"{t}_k"][m], q.k[m], "o", **kw)
        ax.set_xscale("log")
        ax.set_yscale("log")
        for s in (ax.set_xticks, ax.set_yticks):
            s([10, 20, 40, 80], ["10", "20", "40", "80"])
        ax.minorticks_off()
        ax.set_xlabel("predicted best k")
        ax.set_ylabel("best k of the list")
        ax.set_title(f"{l}: {100 * P[t]['best_k']['within_3pct']['share']:.0f}% within 3% (chance {100 * P[t]['best_k']['within_3pct']['shuffled']:.0f}%)", fontsize=10, loc="left")
        if t == "tier_b":
            ax.legend(handles=[line(BLUE, "with measured lines", marker="o", ls="", ms=6), line(BLUE, "calculated lines only", marker="o", ls="", ms=5.5, mfc="none")], frameon=False, fontsize=8.5, loc="lower center", bbox_to_anchor=(.5, -.36), ncol=2)
        grid(ax, "both")
    title(fig, "Predictions frozen before the lists were opened", f"{P['tier_a']['tested']} lists in tier A, {P['tier_b']['tested']} in tier B ({only['match']['spectra']} of them with at least 50 measured lines). No line of these lists had been seen before.")
    save(fig, "fig12_prospective")


if __name__ == "__main__":
    for n in sys.argv[1:] or [f"fig{i}" for i in range(1, 13)]:
        globals()[n]()
        print(n, flush=True)
