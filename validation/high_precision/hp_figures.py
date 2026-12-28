"""Charts: python hp_figures.py (after hp_summary.py)"""
import sys
from pathlib import Path

HP = Path(__file__).resolve().parent
sys.path[:0] = [str(HP.parent / "atomic_signatures")]
import figures as base  # noqa: E402  (before core, which adds another figures.py to the path)
from figures import GRID, INK, MUTED, nice, plt, save, title  # noqa: E402
from hp_engine import *  # noqa: E402,F403
from hp_summary import sigma  # noqa: E402
import pandas as pd  # noqa: E402

base.F = HP / "figures"
BLUE, ORANGE, AQUA, VIOLET = "#257de0", "#f47230", "#00b894", "#6a4ce2"
COL = {"cox": (BLUE, "random clumps (main test)", "o"), "levels": (ORANGE, "energy levels moved", "s"), "poisson": (AQUA, "independent lines (historical)", "D")}
J = lambda f: json.loads((HP / f).read_text())


def spread(ax, items, points=(), dx=6, dy=1, size=8.5, line=None):
    """Name points (x, y, text) without overlaps, rightmost first. A label that would cover another one, a mark (x, low, high) or the horizontal line moves; if it moves far it gets a thin leader line."""
    fig = ax.figure
    fig.canvas.draw()
    r, px = fig.canvas.get_renderer(), fig.dpi / 72
    at = lambda x, y: ax.transData.transform((x, y))
    done = [(at(x, a)[0] - 4 * px, at(x, a)[0] + 4 * px, at(x, a)[1] - 4 * px, at(x, b)[1] + 4 * px) for x, a, b in points]
    if line is not None:
        h = at(1, line)[1]
        done.append((-1e9, 1e9, h - px, h + px))
    for x, y, text in items[::-1]:
        for up in [0, -3, -6, -9, *range(2, 140, 2)]:
            a = ax.annotate(text, (x, y), (dx, dy + up), textcoords="offset points", ha="left", va="bottom", fontsize=size)
            b = a.get_window_extent(r)
            if not any(b.x0 < q[1] + px and q[0] < b.x1 + 2 * px and b.y0 < q[3] and q[2] < b.y1 for q in done):
                done.append((b.x0, b.x1, b.y0, b.y1))
                if up > 6:
                    ax.annotate("", (x, y), (dx + 2, dy + up), textcoords="offset points", arrowprops=dict(arrowstyle="-", color=MUTED, lw=.6, shrinkA=0, shrinkB=4))
                break
            a.remove()


def main():
    S = J("significance.json")
    order = sorted(TARGETS, key=lambda n: S[n]["models"]["cox"]["scan"]["p"])

    # 1 significance per spectrum and model
    fig, axs = plt.subplots(1, 2, figsize=(12.4, 4.9), sharey=True)
    for ax, key, lab in ((axs[0], "scan", "one spectrum, any frequency"), (axs[1], "global_94", "corrected for 94 spectra")):
        for i, n in enumerate(order[::-1]):
            for d, (q, (c, _, m)) in zip((.2, 0, -.2), COL.items()):
                v = S[n]["models"][q]
                s = v[key]["sigma"]
                x = max(-.0, s if s is not None else 0)
                ax.plot(x, i + d, m, color=c if v["adequate"] else "white", mec=c, mew=1.4, ms=8, zorder=3, clip_on=False)
                if v["scan"]["exceedances"] == 0:
                    ax.annotate("", (x + .42, i + d), (x + .12, i + d), arrowprops=dict(arrowstyle="->", color=c, lw=1.2))
        ax.axvline(3, color=MUTED, lw=1, ls=(0, (4, 3)))
        ax.set_xlim(-.15, 6)
        ax.set_yticks(range(len(order)), [nice(n) for n in order[::-1]], color=INK, fontsize=11)
        ax.set_xlabel("one-sided sigma")
        ax.set_title(lab, fontsize=10.5)
        ax.grid(axis="x", color=GRID, lw=.7)
        ax.set_axisbelow(True)
    h = [plt.Line2D([], [], marker=m, lw=0, color=c, ms=8, label=l) for c, l, m in COL.values()] + [plt.Line2D([], [], marker="o", lw=0, color="white", mec=MUTED, ms=8, label="model does not match the data")]
    fig.legend(handles=h, loc="lower center", ncol=4, frameon=False, bbox_to_anchor=(.5, -.07))
    title(fig, "How unusual is each peak? 20 million simulations per point", "Arrow: no simulation reached the data, so this is only a lower limit. Dashed: 3 sigma. Values below zero are drawn at zero.", .97)
    save(fig, "fig1_significance")

    # 2 null distributions
    fig, axs = plt.subplots(2, 3, figsize=(12.6, 6.6))
    for ax, n in zip(axs.flat, order):
        for q, (c, _, _) in COL.items():
            z = np.load(HP / "runs" / f"{n}_{q}.npz")
            sf = z["hist_scan"][::-1].cumsum()[::-1] / z["hist_scan"].sum()
            k = sf > 0
            ax.plot(z["edges"][:-1][k], sf[k], color=c, lw=2)
        ax.axvline(S[n]["observed"], color=INK, lw=1.2)
        ax.set_yscale("log")
        ax.set_ylim(3e-8, 1.5)
        ax.set_xlim(0, S[n]["observed"] * 1.6)
        ax.set_title(f"{nice(n)}, k = {S[n]['k']:.2f}", fontsize=10.5, loc="left")
        ax.grid(color=GRID, lw=.7)
    for ax in axs[1]:
        ax.set_xlabel("height of the tallest peak")
    for ax in axs[:, 0]:
        ax.set_ylabel("share of simulations\nat least this high")
    fig.legend(handles=[plt.Line2D([], [], color=c, lw=2, label=l) for c, l, _ in COL.values()] + [plt.Line2D([], [], color=INK, lw=1.2, label="real data")], loc="lower center", ncol=4, frameon=False, bbox_to_anchor=(.5, -.04))
    fig.tight_layout()
    title(fig, "Tallest peak in 20 million simulated spectra", "The p-value is where a curve crosses the black line.", .99)
    save(fig, "fig2_null_distributions")

    # 3 matched size
    Z = J("compare/size.json")
    fig, axs = plt.subplots(1, 3, figsize=(13.4, 5.2))
    for ax, m in zip(axs, (300, 1000, 1871)):
        q = sorted((v for v in Z["all_at_common_sizes"] if v["n"] == m), key=lambda v: -v["median_peak"])
        r = [v["species"] for v in q].index("Fe_II") + 1
        for i, v in enumerate(q):
            c = ORANGE if v["species"] == "Fe_II" else BLUE if v["species"] in TARGETS else "#b9c3cf"
            ax.plot([i, i], [v["q16"], v["q84"]], color=c, lw=2 if c != "#b9c3cf" else 1.2, alpha=.6)
            ax.plot(i, v["median_peak"], "o", color=c, ms=7 if c != "#b9c3cf" else 4)
        ax.set_title(f"{m:,} lines each: Fe II is number {r} of {len(q)}", fontsize=10.5)
        ax.set_xticks([])
        ax.set_yscale("log")
        ax.set_xlabel("spectra, tallest first")
        ax.grid(axis="y", color=GRID, lw=.7)
        ax.set_ylim(top=ax.get_ylim()[1] * 1.25)
        spread(ax, [(i, v["q84"], nice(v["species"])) for i, v in enumerate(q) if v["species"] in TARGETS], [(i, v["q16"], v["q84"]) for i, v in enumerate(q) if v["species"] in TARGETS], dx=-6, dy=5)
    axs[0].set_ylabel("height of the tallest peak")
    title(fig, "With equal numbers of lines, is Fe II still special?", "Dots: median of 1,000 random cuts. Bars: middle 68%. Orange: Fe II. Blue: the other five targets.", .97)
    save(fig, "fig3_matched_size")

    # 4 leaderboard
    L = pd.read_csv(HP / "leaderboard.csv").sort_values("p_cox").reset_index(drop=True)
    fig, ax = plt.subplots(figsize=(12.6, 5.4))
    for i, v in L.iterrows():
        c = ORANGE if v.spectrum == "Fe_II" else BLUE if v.spectrum in TARGETS else "#8f9bab"
        ax.plot([i + 1, i + 1], [max(v.ci95_lo, 1e-7), v.ci95_hi], color=c, lw=1.6, alpha=.6)
        ax.plot(i + 1, v.p_cox, "o", color=c if v.stable else "white", mec=c, mew=1.3, ms=6.5)
    u = np.arange(1, len(L) + 1)
    ax.plot(u, u / (len(L) + 1), color=MUTED, lw=1.2, ls=(0, (4, 3)))
    ax.axhline(.05 / 94, color=INK, lw=1)
    ax.text(94, .05 / 94 * .93, "the best of 94 must pass this line (5% level)", ha="right", va="bottom", fontsize=9)
    ax.text(1, .4, "dashed: what pure chance would give", fontsize=9, color=MUTED, va="center")
    ax.set_yscale("log")
    ax.set_ylim(1.4, min(L.p_cox.min(), .05 / 94) / 2.2)
    ax.set_xlim(-1, 96)
    ax.set_xticks([1, 20, 40, 60, 80, 94])
    spread(ax, [(i + 1, v.p_cox, nice(v.spectrum)) for i, v in L.iterrows() if i < 10 or v.spectrum in TARGETS], list(zip(u, L.p_cox, L.p_cox)), line=.05 / 94)
    ax.set_xlabel("rank")
    ax.set_ylabel("p-value (random clumps)")
    ax.grid(axis="y", color=GRID, lw=.7)
    title(fig, "All 94 spectra ranked by significance", "Filled: stable peak. Open: peak moves with the binning. Orange: Fe II. Blue: the other five targets.", .92)
    save(fig, "fig4_leaderboard")

    # 5 what carries the wave
    Q = {v["species"]: v for v in J("compare/proxies.json")}
    fig, axs = plt.subplots(2, 6, figsize=(14.6, 6), sharex=True)
    for row, (lab, keys) in zip(axs, (("angular", ["s-p", "p-d", "d-f", "f-g"]), ("radial", ["n* below 2.5", "n* 2.5-3.5", "n* 3.5-4.5", "n* 4.5-5.5", "n* above 5.5"]))):
        for ax, n in zip(row, TARGETS):
            for i, q in enumerate(keys[::-1]):
                v = Q[n][lab].get(q)
                if v:
                    ax.plot([v["share_of_lines"], v["share_of_wave"]], [i, i], color=GRID, lw=3, zorder=1)
                    ax.plot(v["share_of_lines"], i, "o", color="white", mec=MUTED, mew=1.4, ms=7.5)
                    ax.plot(v["share_of_wave"], i, "o", color=BLUE, ms=8)
            ax.set_yticks(range(len(keys)), [k.replace("n* ", "") for k in keys[::-1]] if n == TARGETS[0] else [""] * len(keys), color=INK)
            ax.set_xlim(-.08, 1)
            ax.set_ylim(-.5, len(keys) - .5)
            ax.set_xticks([0, .5, 1], ["0%", "50%", "100%"])
            ax.axvline(0, color=GRID, lw=.8, zorder=0)
            if lab == "angular":
                ax.set_title(nice(n), fontsize=10.5)
    axs[0, 0].set_ylabel("electron jump")
    axs[1, 0].set_ylabel("upper level: effective\nquantum number")
    fig.legend(handles=[plt.Line2D([], [], marker="o", lw=0, color="white", mec=MUTED, label="share of the lines"), plt.Line2D([], [], marker="o", lw=0, color=BLUE, label="share of the wave")], loc="lower center", ncol=2, frameon=False, bbox_to_anchor=(.5, -.05))
    title(fig, "Which transitions carry the wave?", "Blue to the right of the open circle: this kind of line carries more than its share. Jumps involving more than one electron are left out.", .97)
    save(fig, "fig5_carriers")

    # 6 Cu II and Ag II
    P = J("compare/pair.json")
    fig, axs = plt.subplots(1, 2, figsize=(12.6, 4.6), width_ratios=(1.7, 1))
    for n, c in (("Cu_II", BLUE), ("Ag_II", ORANGE)):
        t = Target(n)
        axs[0].plot(KG, t.curve / t.curve.max(), color=c, lw=1.8, label=nice(n))
    axs[0].axvline(P["k_Cu"], color=INK, lw=1, ls=(0, (4, 3)))
    axs[0].set_xlabel("frequency k")
    axs[0].set_ylabel("peak height (tallest = 1)")
    axs[0].legend(frameon=False)
    for i, (key, lab) in enumerate((("all_pairs", f"all {P['all_pairs']['pairs']:,} pairs"), ("same_configuration", f"{P['same_configuration']['pairs']} pairs with the same\nouter electrons"))):
        axs[1].bar(i - .18, P[key]["expected"], .32, color="#b9c3cf")
        axs[1].bar(i + .18, P[key]["close"], .32, color=BLUE)
        for d, v in ((-.18, P[key]["expected"]), (.18, P[key]["close"])):
            axs[1].text(i + d, v + .25, f"{v:.1f}" if d < 0 else str(v), ha="center", fontsize=9)
    axs[1].set_xticks([0, 1], [f"all {P['all_pairs']['pairs']:,} pairs", f"{P['same_configuration']['pairs']} pairs with the\nsame outer electrons"], color=INK)
    axs[1].set_ylabel("pairs as close as Cu II and Ag II")
    axs[1].legend(handles=[plt.Rectangle((0, 0), 1, 1, fc="#b9c3cf", label="expected by chance"), plt.Rectangle((0, 0), 1, 1, fc=BLUE, label="found")], frameon=False)
    for ax in axs:
        ax.grid(axis="y", color=GRID, lw=.7)
        ax.set_axisbelow(True)
    title(fig, "Is the Cu II and Ag II match a coincidence?", "Left: both scans, with Cu II's frequency dashed. Right: how many such matches chance produces.", .97)
    save(fig, "fig6_cu_ag")

    # 7 source and completeness
    C = J("compare/completeness.json")
    labs = ["without weakest 25%", "without weakest 50%", "strongest 25%", "dominant reference", "other references"]
    fig, axs = plt.subplots(1, 6, figsize=(14.6, 3.8), sharey=True)
    for ax, n in zip(axs, TARGETS):
        v = next(q for q in C if q["species"] == n)["sets"]
        for i, q in enumerate(labs[::-1]):
            if q in v:
                w = v[q]
                ax.plot([w["random_lo"], w["random_hi"]], [i, i], color="#b9c3cf", lw=7, solid_capstyle="butt")
                ax.plot(w["at_k"], i, "o", color=BLUE if abs(w["k"] - S[n]["k"]) <= 1 else "white", mec=BLUE, mew=1.4, ms=8)
        ax.set_yticks(range(len(labs)), labs[::-1], color=INK)
        ax.set_title(nice(n), fontsize=10.5)
        ax.set_xlim(left=0)
        ax.set_xlabel("height at k")
    fig.legend(handles=[plt.Line2D([], [], color="#b9c3cf", lw=7, label="as many random lines"), plt.Line2D([], [], marker="o", lw=0, color=BLUE, ms=8, label="this subset, same tallest peak"), plt.Line2D([], [], marker="o", lw=0, color="white", mec=BLUE, ms=8, label="another peak is taller")], loc="lower center", ncol=3, frameon=False, bbox_to_anchor=(.5, -.16))
    title(fig, "Does the wave depend on which lines were catalogued?", "Outside the grey bar: this part of the catalogue differs from a random part of the same size.", 1.0)
    save(fig, "fig7_completeness")


if __name__ == "__main__":
    main()
