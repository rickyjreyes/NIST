"""Charts of the harmonic selection audit: python figures_audit.py (after harmonics.py and controls.py)"""
import json

import numpy as np

from figures import BLUES, CH, GRID, INK, MUTED, nice, plt, save, title
from core import FIRST17, HERE, etv  # noqa: E402  (after figures: core adds a path with another figures.py)
from harmonics import FAMILIES, KSTAR, draw_null, levels
from run import ionization

BLUE, ORANGE, VIOLET = "#257de0", "#f47230", "#6a4ce2"
SHELLS = "stage I II III IV".split()[1:]


def main():
    H, C = (json.loads((HERE / f).read_text()) for f in ("harmonics.json", "controls.json"))
    R = {p.stem: json.loads(p.read_text()) for p in (HERE / "results").glob("*.json")}
    info, rows, stable = ionization(), H["cle8"]["rows"], set(H["stable"])
    order = sorted(R, key=lambda n: (info[n]["Z"], info[n]["charge"]))
    H124 = H["cle8"]["threshold"]

    # 1. landscape
    fig, axs = plt.subplots(1, 2, figsize=(11, 15), sharey=True, gridspec_kw=dict(width_ratios=[2, 1], wspace=.04))
    for i, n in enumerate(order[::-1]):
        s = n in stable
        c = BLUE if s else MUTED
        axs[0].plot(R[n]["ci68"]["k"], [i, i], color=c, lw=3, alpha=.35, solid_capstyle="butt")
        axs[0].plot(R[n]["k"], i, "o", color=c if s else "white", mec=c, ms=6, mew=1.2, zorder=3)
        axs[1].plot([1, rows[n]["p_free"]], [i, i], color=GRID, lw=1.5, zorder=1)
        axs[1].plot(rows[n]["p_free"], i, "o", color=c if s else "white", mec=c, ms=6, mew=1.2, zorder=3)
    axs[0].axvline(KSTAR, color=VIOLET, lw=1.2, ls=(0, (4, 3)), zorder=0)
    axs[0].text(KSTAR, len(order) + .2, "predicted 30.99", color=INK, ha="center", fontsize=9)
    axs[0].set_yticks(range(len(order)), [nice(n) for n in order[::-1]], fontsize=8, color=INK)
    axs[0].set_ylim(-1, len(order))
    axs[0].set_xlabel("Best frequency k (bar: 68% interval if the peak is real)")
    axs[0].grid(axis="x", color=GRID, lw=.7)
    axs[1].set_xscale("log")
    axs[1].set_xlim(1.2, 2e-4)
    axs[1].axvline(H124, color=INK, lw=1)
    axs[1].text(H124, len(order) + .2, "needed", fontsize=9, ha="center")
    axs[1].set_xlabel("p-value of the peak (Cox); stronger to the right")
    h = [plt.Line2D([], [], marker="o", lw=0, color=BLUE, label="same peak at 120, 160 and 200 bins (31)"),
         plt.Line2D([], [], marker="o", lw=0, color="white", mec=MUTED, label="peak changes with the binning (48)")]
    fig.legend(handles=h, loc="lower center", ncol=2, frameon=False, bbox_to_anchor=(.5, .05))
    title(fig, "Best log-frequency of all 79 spectra", "Ordered by atomic number. No spectrum reaches the corrected significance threshold.", .895)
    save(fig, "audit1_landscape")

    # 2. element by stage
    el = list(dict.fromkeys(n.split("_")[0] for n in order))
    fig, axs = plt.subplots(1, 2, figsize=(8, 9.2))
    half = (len(el) + 1) // 2
    for ax, part in zip(axs, (el[:half], el[half:])):
        M = np.full((half, 4), np.nan)
        for n in order:
            e = n.split("_")[0]
            if e in part:
                M[part.index(e), info[n]["charge"]] = R[n]["k"]
        im = ax.imshow(M, cmap=BLUES, vmin=0, vmax=80, aspect="auto")
        for n in order:
            e = n.split("_")[0]
            if e in part:
                i, j = part.index(e), info[n]["charge"]
                ax.text(j, i, f"{R[n]['k']:.1f}", ha="center", va="center", fontsize=8.5, weight="bold" if n in stable else "normal",
                        color="white" if R[n]["k"] > 36 else INK)
                if n in stable:
                    ax.add_patch(plt.Rectangle((j - .46, i - .43), .92, .86, fill=False, ec=ORANGE, lw=1.8))
        ax.set_yticks(range(len(part)), part, color=INK)
        ax.set_xticks(range(4), SHELLS, color=INK)
        ax.xaxis.tick_top()
        ax.tick_params(length=0)
        ax.spines[:].set_visible(False)
    cb = fig.colorbar(im, ax=axs, orientation="horizontal", shrink=.5, pad=.03, aspect=30)
    cb.set_label("Best frequency k")
    cb.outline.set_visible(False)
    title(fig, "Best frequency by element and ionization stage", "Outlined: same peak at all three binnings. Blank: fewer than 200 usable lines at NIST.", .92)
    save(fig, "audit2_element_stage")

    # 3. harmonic maps over stable frequencies
    st = H["stable"]
    k = np.array([R[n]["k"] for n in st])
    fig, axs = plt.subplots(len(FAMILIES) + 1, 1, figsize=(10, 6.6), sharex=True, gridspec_kw=dict(hspace=.12, height_ratios=[1.6] + [1] * len(FAMILIES)))
    axs[0].plot(k, np.zeros(len(k)), "|", color=BLUE, ms=26, mew=2)
    axs[0].set_ylabel("observed\n(31 stable)", rotation=0, ha="right", va="center", fontsize=9)
    for ax, (f, h) in zip(axs[1:], FAMILIES.items()):
        r = H["harmonic"]["families"][f]
        ax.vlines(levels(h, r["k0"]), 0, 1, color=ORANGE, lw=1)
        ax.set_ylabel(f, rotation=0, ha="right", va="center", fontsize=9)
        ax.text(81, .5, f"k₀ = {r['k0']:.1f}, {r['levels']} levels, p = {r['p']:.2f}", va="center", fontsize=8.5, color=MUTED)
    for ax in axs:
        ax.set_yticks([])
        ax.spines["left"].set_visible(False)
        ax.set_xlim(5, 80)
        ax.axvline(KSTAR, color=VIOLET, lw=1, ls=(0, (4, 3)))
    axs[-1].set_xlabel("Frequency k (dashed: predicted 30.99)")
    title(fig, "Observed frequencies against each harmonic family", "Blue: observed. Orange: levels of the family at its best-fitting k₀ (fitted, not predicted). No family beats clumped noise.", .93)
    save(fig, "audit3_harmonic_map")

    # 4. isoelectronic
    pairs = {}
    for n in order:
        pairs.setdefault(info[n]["Z"] - info[n]["charge"], []).append(n)
    pairs = [(e, v) for e, v in pairs.items() if len(v) > 1]
    fig, ax = plt.subplots(figsize=(9, 7.6))
    for i, (e, v) in enumerate(pairs[::-1]):
        ks = [R[n]["k"] for n in v]
        ax.plot([min(ks), max(ks)], [i, i], color=GRID, lw=3, zorder=1)
        for n in v:
            c, _, m = CH.get(info[n]["charge"], (VIOLET, "", "^"))
            ax.plot(R[n]["ci68"]["k"], [i, i], color=c, lw=5, alpha=.3, solid_capstyle="butt")
            ax.plot(R[n]["k"], i, m, color=c if n in stable else "white", ms=8, mec=c, mew=1.4, zorder=3)
        ax.text(83, i, ", ".join(nice(n) for n in v), va="center", fontsize=8.5, color=MUTED)
    ax.set_yticks(range(len(pairs)), [f"{e} electrons" for e, _ in pairs[::-1]], color=INK, fontsize=9)
    ax.set_xlim(0, 81)
    ax.set_xlabel("Best frequency k (band: 68% interval)")
    ax.grid(axis="x", color=GRID, lw=.7)
    h = [plt.Line2D([], [], marker=m, color=c, lw=0, ms=8, label=l) for c, l, m in CH.values()] + [plt.Line2D([], [], marker="^", color=VIOLET, lw=0, ms=8, label="three removed (IV)")]
    ax.legend(handles=h, loc="upper center", ncol=2, frameon=False, bbox_to_anchor=(.5, -.1))
    title(fig, "Do atoms with the same number of electrons share a frequency?", "Filled: stable peak. Open: peak changes with the binning. Matching electrons do not give matching frequencies.", .91)
    save(fig, "audit4_isoelectronic")

    # 5. prediction and deviations
    fig, ax = plt.subplots(figsize=(8.6, 8.4))
    s = sorted(st, key=lambda n: rows[n]["k"])
    for i, n in enumerate(s):
        c = ORANGE if n in FIRST17 else BLUE
        ax.plot([rows[n]["k"] - 2 * rows[n]["sigma_k"], rows[n]["k"] + 2 * rows[n]["sigma_k"]], [i, i], color=c, lw=3, alpha=.35, solid_capstyle="butt")
        ax.plot(rows[n]["k"], i, "o", color=c, ms=7, mec="white", mew=1)
        ax.text(90, i, f"{rows[n]['p_free']:.2g}", va="center", ha="right", fontsize=8.5, color=MUTED)
    ax.text(90, len(s) - .2, "p of peak", ha="right", fontsize=8.5, color=MUTED)
    ax.axvline(KSTAR, color=VIOLET, lw=1.3, ls=(0, (4, 3)), zorder=0)
    ax.set_yticks(range(len(s)), [nice(n) for n in s], color=INK, fontsize=9)
    ax.set_xlim(5, 91)
    ax.set_xlabel("Best frequency k, ±2σ (dashed: predicted 30.99 = 4π / ln(3/2))")
    ax.grid(axis="x", color=GRID, lw=.7)
    h = [plt.Line2D([], [], marker="o", lw=0, color=BLUE, label="newly scanned"), plt.Line2D([], [], marker="o", lw=0, color=ORANGE, label="scanned before (cannot confirm)")]
    ax.legend(handles=h, loc="upper center", ncol=2, frameon=False, bbox_to_anchor=(.5, -.08))
    title(fig, "The frozen prediction against every stable spectrum", "Two new spectra, Hf II and Re I, agree within 2σ, but neither peak is significant, so neither counts.", .91)
    save(fig, "audit5_prediction")

    # 6. clustering against null
    N = draw_null(st, etv.rng_for(980, 0), 10000)
    b = np.linspace(5, 80, 16)
    hn = np.stack([np.histogram(v, b)[0] for v in N])
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.4), gridspec_kw=dict(wspace=.25))
    mid = (b[1:] + b[:-1]) / 2
    axs[0].bar(mid, np.histogram(k, b)[0], width=4.6, color=BLUE, label="31 stable spectra")
    axs[0].step(b, np.r_[hn.mean(0), hn.mean(0)[-1]], where="post", color=INK, lw=1.5, label="clumped noise, average")
    axs[0].step(b, np.r_[np.quantile(hn, .95, 0), np.quantile(hn, .95, 0)[-1]], where="post", color=MUTED, lw=1, ls=(0, (4, 3)), label="clumped noise, 95%")
    axs[0].set_xlabel("Best frequency k")
    axs[0].set_ylabel("Number of spectra")
    axs[0].set_ylim(0, 9.5)
    axs[0].legend(frameon=False, fontsize=8.5, loc="upper right")
    q = C["new"]["curve"]
    axs[1].plot(q["k"], q["fisher_p"], color=BLUE, lw=1.2)
    axs[1].set_yscale("log")
    axs[1].invert_yaxis()
    axs[1].axvline(KSTAR, color=VIOLET, lw=1.2, ls=(0, (4, 3)))
    axs[1].set_xlabel("Frequency k (dashed: predicted 30.99)")
    axs[1].set_ylabel("Combined p, 62 new spectra")
    title(fig, "Is anything clustered near the predicted frequency?", "Left: stable frequencies. Right (post hoc): joint evidence at each fixed k. At the predicted k alone p = 0.006; for the tallest peak at any k, p = 0.15.", .95)
    save(fig, "audit6_clustering")

    # 7. corrections
    led = H["ledger"]
    U = {n: json.loads((HERE / "audit" / f"{n}.json").read_text()) for n in R}
    fig, axs = plt.subplots(1, 2, figsize=(11, 5.4), gridspec_kw=dict(wspace=.3))
    led = sorted(led, key=lambda r: r["corrected_cox_p"])[::-1]
    for i, r in enumerate(led):
        a, c = r["published_cox_p"], r["corrected_cox_p"]
        axs[0].plot([a, c], [i, i], color=GRID, lw=2, zorder=1)
        axs[0].plot(a, i, "o", color="white", mec=MUTED, mew=1.4, ms=7)
        axs[0].plot(c, i, "o", color=BLUE, ms=6)
    axs[0].set_yticks(range(len(led)), [nice(r["spectrum"]) for r in led], color=INK, fontsize=9)
    axs[0].set_xlabel("p-value of the best peak (Cox, 160 bins)")
    axs[0].set_xlim(0, 1)
    axs[0].legend(handles=[plt.Line2D([], [], marker="o", lw=0, color="white", mec=MUTED, label="published (single precision)"), plt.Line2D([], [], marker="o", lw=0, color=BLUE, label="this run (double precision)")],
                  frameon=False, fontsize=8.5, loc="upper center", ncol=2, bbox_to_anchor=(.5, -.13))
    bad = sorted(((max(b["float32_nonfinite"] for b in U[n]["bins"]), n) for n in U))
    bad = [x for x in bad if x[0] >= .02]
    axs[1].barh(range(len(bad)), [100 * x[0] for x in bad], color=BLUE, height=.6)
    axs[1].set_yticks(range(len(bad)), [nice(x[1]) for x in bad], color=INK, fontsize=9)
    axs[1].set_xlabel("Simulations that fail in single precision (%, worst binning)")
    axs[1].set_xlim(0, 100)
    title(fig, "What the precision error changed", "Left: the 17 published spectra; only W II moves visibly. Right: all spectra where at least 2% of simulations fail. None fail in double precision at these settings.", .95)
    save(fig, "audit7_corrections")


if __name__ == "__main__":
    main()
