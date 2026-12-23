"""Charts from results/ and summary.json: python figures.py"""
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

from core import HERE, K_WCT, wrap
from run import ionization

F = HERE / "figures"
INK, MUTED, GRID = "#191919", "#666666", "#e4e4e4"
CH = {0: ("#257de0", "neutral (I)", "o"), 1: ("#f47230", "one electron removed (II)", "s"), 2: ("#00b894", "two removed (III)", "D")}
BLUES = LinearSegmentedColormap.from_list("b", ["#f3f7fd", "#9cc4f2", "#257de0", "#0d3d78"])
plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "text.color": INK, "xtick.color": MUTED,
                     "ytick.color": MUTED, "axes.spines.top": False, "axes.spines.right": False, "font.family": "DejaVu Sans"})
nice = lambda n: n.replace("_", " ")


def save(fig, name):
    F.mkdir(exist_ok=True)
    fig.savefig(F / f"{name}.png", dpi=170, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def title(fig, head, sub, y=1.0):
    fig.text(0.02, y + .035, head, fontsize=14, weight="bold", ha="left", va="bottom")
    fig.text(0.02, y + .025, sub, fontsize=9.5, color=MUTED, ha="left", va="top")


def main():
    S = json.loads((HERE / "summary.json").read_text())
    R = {p.stem: json.loads(p.read_text()) for p in (HERE / "results").glob("*.json")}
    info, A = ionization(), S["tier_A"]
    col = lambda n: CH[info[n]["charge"]]

    # 1. holdout significance
    o = sorted(A, key=lambda n: S["primary"][n]["p"])[::-1]
    fig, ax = plt.subplots(figsize=(8.2, 7.6))
    for i, n in enumerate(o):
        c, _, m = col(n)
        p = S["primary"][n]["p"]
        ax.plot([1, p], [i, i], color=GRID, lw=2, zorder=1)
        ax.plot(p, i, m, color=c, ms=8, mec="white", mew=1, zorder=3)
        ax.text(1.35, i, f"{100 * R[n]['power_T4']['0.26']['p<0.05']:.0f}%", va="center", ha="right", color=MUTED, fontsize=9)
    ax.set_xscale("log")
    ax.set_xlim(1.0, 7e-5)
    ax.set_yticks(range(len(o)), [nice(n) for n in o], color=INK)
    ax.tick_params(axis="y", pad=46, length=0)
    ax.axvline(.05 / len(A), ymax=.955, color=INK, lw=1)
    ax.axvline(.05, ymax=.955, color=MUTED, lw=1, ls=(0, (4, 3)))
    ax.text(.05 / len(A), len(o) - .3, " needed for the\n smallest of 25", fontsize=8.5, va="bottom", ha="center")
    ax.text(.05, len(o) - .3, "0.05\n(one test)", fontsize=8.5, color=MUTED, va="bottom", ha="center")
    ax.text(1.35, len(o) - .3, "power", fontsize=8.5, color=MUTED, ha="right", va="bottom")
    ax.set_xlabel("p-value of the frozen frequency and phase in withheld blocks (Cox background); stronger evidence to the right")
    for q, (c, l, m) in CH.items():
        ax.plot([], [], m, color=c, ms=8, label=l)
    ax.legend(frameon=False, loc="lower right")
    title(fig, "How well does each spectrum predict its own withheld lines?",
          "Power: chance that p < 0.05 if the spectrum carried a wave as strong as Fe II's (amplitude 0.26).", .97)
    save(fig, "fig1_holdout")

    # 2. phases at two references
    fig, axs = plt.subplots(5, 5, figsize=(12, 12), subplot_kw=dict(projection="polar"))
    for ax, n in zip(axs.flat, A):
        for ref, rad, c in (("mid", 1.0, "#257de0"), ("ionization", .62, "#f47230")):
            q = R[n]["phase"][ref]
            a = np.linspace(q["phi"] + q["ci68"][0], q["phi"] + q["ci68"][1], 60)
            ax.plot(a, np.full(60, rad), color=c, lw=5, alpha=.35, solid_capstyle="butt")
            ax.plot(q["phi"], rad, "o", color=c, ms=7, mec="white", mew=1)
        ax.set_ylim(0, 1.15)
        ax.set_yticks([])
        ax.set_xticks(np.arange(4) * np.pi / 2, ["0°", "90°", "180°", "270°"], fontsize=7)
        ax.tick_params(pad=-2)
        ax.grid(color=GRID)
        ax.spines["polar"].set_color(GRID)
        ax.set_title(f"{nice(n)}   k = {R[n]['k']:.1f}", fontsize=9.5, pad=9)
    fig.subplots_adjust(hspace=.45, wspace=.55)
    h = [plt.Line2D([], [], marker="o", color=c, lw=5, alpha=.8, label=l) for c, l in (("#257de0", "outer: measured from 20,000 cm⁻¹"), ("#f47230", "inner: measured from the ionization energy"))]
    fig.legend(handles=h, loc="lower center", ncol=2, frameon=False, bbox_to_anchor=(.5, .05))
    title(fig, "Phase of each spectrum at its own best frequency", "Dots: fitted phase. Arcs: 68% interval under the clumped background. The same wave has a different phase from each reference.", .93)
    save(fig, "fig2_phases")

    # 3. frequency against atomic number
    fig, ax = plt.subplots(figsize=(9.5, 5.4))
    for a, lab in S["torus"]["family"].items():
        ax.axhline(lab, color="#6a4ce2", lw=1, ls=(0, (4, 3)), zorder=0)
        ax.text(97, lab, {"3/2": "√(3/2)"}.get(a[5:-1], "√(" + a[5:-1] + ")") if a != "sqrt(2/1)" else "√2", color=MUTED, va="center", fontsize=9)
    off = {0: -.5, 1: 0, 2: .5}
    for n in A:
        c, _, m = col(n)
        x = info[n]["Z"] + off[info[n]["charge"]]
        lo, hi = R[n]["ci68"]["k"]
        ax.plot([x, x], [lo, hi], color=c, lw=2, alpha=.5)
        ax.plot(x, R[n]["k"], m, color=c, ms=8, mec="white", mew=1, zorder=3)
    for n, d in (("Fe_II", (-34, 4)), ("Ti_I", (-24, 3)), ("Co_II", (-22, -14))):
        ax.annotate(nice(n), (info[n]["Z"], R[n]["k"]), d, textcoords="offset points", fontsize=9)
    ax.set_xlabel("Atomic number Z")
    ax.set_ylabel("Best frequency k")
    ax.set_xlim(3, 96)
    ax.set_ylim(0, 82)
    ax.grid(axis="y", color=GRID, lw=.7)
    ax.set_axisbelow(True)
    for q, (c, l, m) in CH.items():
        ax.plot([], [], m, color=c, ms=8, label=l)
    ax.legend(frameon=False, loc="upper center", ncol=3, bbox_to_anchor=(.5, -.12))
    title(fig, "Best frequency of each spectrum against atomic number", "Bars: 68% interval if the peak is real. Dashed: the four ratios allowed by the toroidal spectrum N = a² + 2b².", .93)
    save(fig, "fig3_k_vs_Z")

    # 4. removing electrons
    el = {}
    for n in A:
        el.setdefault(n.split("_")[0], []).append(n)
    el = [v for v in el.values() if len(v) > 1]
    fig, axs = plt.subplots(1, 2, figsize=(10.5, 4.8), sharey=True)
    for i, v in enumerate(el[::-1]):
        ks = [R[n]["k"] for n in v]
        axs[0].plot([min(ks), max(ks)], [i, i], color=GRID, lw=3, zorder=1)
        for n in v:
            c, _, m = col(n)
            axs[0].plot(R[n]["ci68"]["k"], [i, i], color=c, lw=5, alpha=.3, solid_capstyle="butt")
            axs[0].plot(R[n]["k"], i, m, color=c, ms=9, mec="white", mew=1, zorder=3)
            axs[1].plot(np.degrees(R[n]["phase"]["ionization"]["phi"]), i, m, color=c, ms=9, mec="white", mew=1, zorder=3)
    axs[0].set_yticks(range(len(el)), [v[0].split("_")[0] for v in el[::-1]], color=INK)
    axs[0].set_xlabel("Best frequency k (band: 68% interval)")
    axs[1].set_xlabel("Phase from own ionization energy (degrees, wraps at ±180)")
    axs[1].set_xlim(-180, 180)
    axs[1].set_xticks(range(-180, 181, 90))
    for a in axs:
        a.grid(axis="x", color=GRID, lw=.7)
        a.set_axisbelow(True)
    h = [plt.Line2D([], [], marker=m, color=c, lw=0, ms=9, label=l) for c, l, m in CH.values()]
    fig.legend(handles=h, loc="lower center", ncol=3, frameon=False, bbox_to_anchor=(.5, -.1))
    title(fig, "What changes when an electron is removed?", "Same element, different charge. Most of these peaks are not individually supported, so the shifts may be noise.", .94)
    save(fig, "fig4_ionization")

    # 5. harmonic matrix
    k = np.array([R[n]["k"] for n in A])
    q = k[:, None] / k
    rat = np.array(sorted({a / b for a in range(1, 5) for b in range(1, 5)}))
    dev = np.abs(q[..., None] / rat - 1).min(-1) * 100
    np.fill_diagonal(dev, np.nan)
    M = np.where(np.tri(len(A), k=-1, dtype=bool), np.minimum(dev, 10), np.nan)
    fig, ax = plt.subplots(figsize=(9, 8))
    im = ax.imshow(M, cmap=BLUES.reversed(), vmin=0, vmax=10)
    name = {(a, b): f"{a}:{b}" for a in range(1, 5) for b in range(1, 5) if np.gcd(a, b) == 1}
    for i in range(len(A)):
        for j in range(i):
            if dev[i, j] < 1:
                a, b = min(name, key=lambda w: abs(q[i, j] / (w[0] / w[1]) - 1))
                ax.text(j, i, name[a, b], ha="center", va="center", color="white", fontsize=8, weight="bold")
    ax.set_xticks(range(len(A)), [nice(n) for n in A], rotation=90, color=INK, fontsize=9)
    ax.set_yticks(range(len(A)), [nice(n) for n in A], color=INK, fontsize=9)
    ax.spines[:].set_visible(False)
    cb = fig.colorbar(im, shrink=.55, pad=.02)
    cb.set_label("Distance from the nearest whole-number ratio (%, capped at 10)")
    cb.outline.set_visible(False)
    H = S["harmonic_pairs"]
    title(fig, "Are the frequencies whole-number multiples of each other?",
          f"Labelled cells match a ratio of integers up to 4 within 1%: {H['matching']} of {H['pairs']} pairs. Clumped noise gives {H['expected']:.0f} on average (p = {H['p']:.2f}).", .92)
    save(fig, "fig5_harmonics")

    # 6. phase stability
    rows = [("120 bins", ["bins 120"]), ("200 bins", ["bins 200"]), ("σ = 4", ["sigma 4"]), ("σ = 9", ["sigma 9"]), ("σ = 12", ["sigma 12"]), ("poly 5", ["polynomial 5"]),
            ("poly 7", ["polynomial 7"]), ("ΔJ −1", ["delta J -1"]), ("ΔJ 0", ["delta J +0"]), ("ΔJ +1", ["delta J +1"])]
    pick = lambda n, pre, i: (lambda v: v[i] if i < len(v) else None)([a for a in R[n]["variants"] if a.startswith(pre)])
    M, lab = [], [r[0] for r in rows] + ["ref. 1", "ref. 2", "config. 1", "config. 2", "config. 3", "config. 4"]
    for n in A:
        keys = [r[1][0] for r in rows] + [pick(n, "reference", i) for i in (0, 1)] + [pick(n, "lower", i) for i in range(4)]
        M.append([abs(np.degrees(R[n]["variants"][a][0])) if a in R[n]["variants"] else np.nan for a in keys])
    M = np.array(M)
    fig, ax = plt.subplots(figsize=(10, 9))
    ax.set_facecolor("#f0f0f0")
    im = ax.imshow(M, cmap=BLUES, vmin=0, vmax=180, aspect="auto")
    for (i, j), v in np.ndenumerate(M):
        ax.text(j, i, "–" if np.isnan(v) else f"{v:.0f}", ha="center", va="center", fontsize=8, color=MUTED if np.isnan(v) else ("white" if v > 85 else INK))
    ax.set_yticks(range(len(A)), [nice(n) for n in A], color=INK)
    ax.set_xticks(range(len(lab)), lab, rotation=45, ha="right", color=INK)
    ax.spines[:].set_visible(False)
    for x in (1.5, 6.5, 9.5, 11.5):
        ax.axvline(x, color="white", lw=4)
    cb = fig.colorbar(im, shrink=.5, pad=.02, ticks=[0, 45, 90, 135, 180])
    cb.set_label("Phase change (degrees)")
    cb.outline.set_visible(False)
    title(fig, "How far does the phase move when the analysis or the lines change?", "Frequency held at each spectrum's best k. A random phase would average 90°. Dash: fewer than 200 lines in the group.", .92)
    save(fig, "fig6_phase_stability")


if __name__ == "__main__":
    main()
