"""Charts of the survey: python fs_figures.py (after fs_summary.py, fs_properties.py and fs_prospective.py)"""
import json
import sys
from pathlib import Path

FS = Path(__file__).resolve().parent
sys.path[:0] = [str(FS.parent / "atomic_signatures")]
import figures as base  # noqa: E402  (before core, which adds another figures.py to the path)
from figures import BLUES, GRID, INK, MUTED, nice, plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import norm  # noqa: E402

from fs_engine import K_STAR  # noqa: E402
from fs_prospective import load, pc, z_of  # noqa: E402

base.F = FS / "figures"
BLUE, ORANGE, AQUA, VIOLET, SOFT = "#257de0", "#f47230", "#00b894", "#6a4ce2", "#b9c3cf"
J = lambda f: json.loads((FS / f).read_text())
line = lambda c, l, **k: plt.Line2D([], [], color=c, label=l, **k)


def save(fig, name):
    """PNG for reading on screen, PDF for print."""
    base.F.mkdir(exist_ok=True)
    fig.savefig(base.F / f"{name}.png", dpi=170, bbox_inches="tight", facecolor="white")
    (base.F / "pdf").mkdir(exist_ok=True)
    fig.savefig(base.F / "pdf" / f"{name}.pdf", bbox_inches="tight", facecolor="white", dpi=300, metadata=dict(CreationDate=None))
    plt.close(fig)


def title(fig, head, sub, *_):
    """Heading and subtitle, a fixed distance above the highest axes and flush with the leftmost label."""
    fig.canvas.draw()
    b = [ax.get_tightbbox(fig.canvas.get_renderer()) for ax in fig.axes]
    x, y, u = min(v.x0 for v in b) / fig.bbox.width, max(v.y1 for v in b) / fig.bbox.height, 1 / fig.get_figheight()
    fig.text(x, y + .44 * u, head, fontsize=14, weight="bold", ha="left", va="bottom")
    fig.text(x, y + .36 * u, sub, fontsize=9.5, color=MUTED, ha="left", va="top")


def grid(ax, axis="y"):
    ax.grid(axis=axis, color=GRID, lw=.7)
    ax.set_axisbelow(True)


def significance(T):
    fig, ax = plt.subplots(figsize=(11.5, 5.6))
    tw = np.sort([w["p_scan"] for d in T if d["tw"] and d["lines"] >= 200 for w in d["tw"]["twins"]])
    R = pd.read_csv(FS / "ranking.csv").query("lines >= 200").sort_values("p_cox")  # with the runs of up to 20,000,000
    p = R.p_cox.to_numpy()
    q = np.sort([(d["nulls"]["poisson"]["scan"] + 1) / (d["nulls"]["poisson"]["trials"] + 1) for d in T if d["lines"] >= 200])
    for v, c, w in ((q, AQUA, 1.8), (tw, SOFT, 5), (p, BLUE, 2.4)):
        ax.plot((np.arange(len(v)) + .5) / len(v), v, color=c, lw=w)
    ax.plot([.5 / len(p), 1], [.5 / len(p), 1], color=MUTED, lw=1, ls=(0, (4, 3)))
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(.4 / len(p), 1)
    ax.set_ylim(2e-8, 1.3)
    for i, n in enumerate(R.spectrum[:4]):
        ax.plot((i + .5) / len(p), p[i], "o", color=BLUE, ms=6, mec="white", mew=1)
        ax.annotate(nice(n), ((i + .5) / len(p), p[i]), (8, -13 if n == "Pt_VII" else -4), textcoords="offset points", color=INK, fontsize=9)
    ax.set_xlabel("share of spectra with a smaller p-value")
    ax.set_ylabel("p-value of the highest peak")
    grid(ax)
    ax.legend(handles=[line(BLUE, "real spectra, against random clumps", lw=2.4), line(SOFT, "simulated spectra without a wave, same procedure", lw=5), line(AQUA, "real spectra, against independent lines (historical test)", lw=1.8), line(MUTED, "pure chance", lw=1, ls=(0, (4, 3)))], frameon=False, loc="lower right")
    title(fig, f"All {len(p)} spectra: are there more strong peaks than clumping gives?", "If the blue line followed the thick grey one, clumping would explain everything.\nThe number of simulations sets the smallest possible value: grey 0.0005, green 0.00005. Pt VIII: none of 20 million.", .93)
    save(fig, "fig1_significance")


def response(T):
    T = sorted((d for d in T if d["lines"] >= 200), key=lambda d: (d["Z"], d["charge"]))
    ks = np.arange(8, 80, .2)
    M = np.full((len(T), len(ks)), np.nan)
    for i, d in enumerate(T):
        c = np.load(FS / "curves" / f"{d['spectrum']}.npz")
        M[i] = np.where(ks >= d["k_min"], np.interp(ks, c["k"], c["d160"]) / d["peak"], np.nan)
    fig, ax = plt.subplots(figsize=(12, 8.6))
    im = ax.imshow(np.clip(M, 0, 1), aspect="auto", cmap=BLUES, extent=(ks[0], ks[-1], len(T), 0), interpolation="nearest")
    ax.axvline(K_STAR, color=ORANGE, lw=1.6)
    ax.annotate("k* = 30.99", (K_STAR, 0), (4, 4), textcoords="offset points", color=INK, fontsize=9)
    z = np.array([d["Z"] for d in T])
    e = [(int(np.argmax(z == v)), d) for v, d in ((v, next(x for x in T if x["Z"] == v)["spectrum"].split("_")[0]) for v in np.unique(z))]
    lab, last = [], -99
    for i, s in e:
        if i - last >= 7:
            lab.append((i, s))
            last = i
    ax.set_yticks([i + .5 for i, _ in lab], [s for _, s in lab], fontsize=8.5)
    ax.set_xlabel("frequency k")
    fig.colorbar(im, ax=ax, shrink=.5, label="peak height (highest = 1)", pad=.015)
    title(fig, "Frequency response of every spectrum", f"One row per spectrum ({len(T)}), ordered by element and charge. A shared frequency would be a dark vertical line.", .95)
    save(fig, "fig2_response")


def coherence(T):
    fig, axs = plt.subplots(1, 2, figsize=(12.8, 5.2), width_ratios=(1.35, 1))
    for d in T:
        v = d["coherence"]
        if v and d["spectrum"] not in ("Fe_II", "Th_I"):
            axs[0].plot([c["n"] for c in v], [c["agreement"] for c in v], color=SOFT, lw=.8, alpha=.6, zorder=1)
    for n, c, w in (("Fe_II", ORANGE, 2.6), ("Th_I", VIOLET, 2.6)):
        v = next(d for d in T if d["spectrum"] == n)["coherence"]
        axs[0].plot([q["n"] for q in v], [q["agreement"] for q in v], "o-", color=c, lw=w, ms=6, zorder=3)
        axs[0].annotate(nice(n), (v[-1]["n"], v[-1]["agreement"]), (7, -3), textcoords="offset points", fontsize=10, color=INK)
    axs[0].set_xscale("log")
    axs[0].set_xticks([200, 500, 1000, 2000, 5000], ["200", "500", "1,000", "2,000", "5,000"])
    axs[0].minorticks_off()
    axs[0].set_xlim(180, 9500)
    axs[0].set_ylim(-.02, 1.03)
    axs[0].set_xlabel("lines in each half")
    axs[0].set_ylabel("share of pairs with the same frequency")
    axs[0].set_title("two separate random halves of one spectrum", fontsize=10.5)
    x = [(d["coherence_reference"]["clumped_mean"], d["coherence_reference"]["agreement"], d["spectrum"]) for d in T if d["coherence_reference"]["clumped_mean"] is not None and d["lines"] >= 200]
    axs[1].scatter([a for a, *_ in x], [b for _, b, _ in x], s=20, color=BLUE, alpha=.55, lw=0)
    axs[1].plot([0, 1], [0, 1], color=MUTED, lw=1, ls=(0, (4, 3)))
    for a, b, n in x:
        if n in ("Fe_II", "Th_I"):
            axs[1].scatter([a], [b], s=60, color=ORANGE if n == "Fe_II" else VIOLET, zorder=4, edgecolor="white")
            axs[1].annotate(nice(n), (a, b), (9, 12), textcoords="offset points", fontsize=10, bbox=dict(fc="white", ec="none", alpha=.75, pad=1))
    axs[1].set_xlim(0, 1)
    axs[1].set_ylim(-.02, 1.03)
    axs[1].set_xlabel("same test on clumped spectra without a wave")
    axs[1].set_ylabel("real spectrum")
    axs[1].set_title("above the line: more coherent than clumping gives", fontsize=10.5)
    for ax in axs:
        grid(ax)
    title(fig, "Which spectra keep the same frequency when split?", "Grey: every other spectrum. Halves of one catalogue share its clumps, so agreement alone proves nothing.", .97)
    save(fig, "fig3_coherence")


def interference(T):
    Q = [d for d in T if d["amplitude_interference"] and d["lines"] >= 200]
    fig, ax = plt.subplots(figsize=(8.6, 7.2))
    for u, c, l in ((False, SOFT, "scanned before, used to find the rule"), (True, BLUE, "never scanned, prediction frozen first")):
        v = [d for d in Q if d["unseen"] == u]
        ax.scatter([d["amplitude_interference"] for d in v], [d["amplitude"] for d in v], s=34, color=c, alpha=.8, lw=0, label=f"{l} ({len(v)})", zorder=2 + u)
    a = np.array([.03, 3])
    ax.plot(a, a, color=INK, lw=1.2)
    ax.fill_between(a, a / 1.5, a * 1.5, color=GRID, alpha=.5, lw=0, zorder=0)
    for d in Q:
        if d["spectrum"] in ("Fe_II", "Co_II", "Th_II", "Ti_I", "H_I"):
            ax.annotate(nice(d["spectrum"]), (d["amplitude_interference"], d["amplitude"]), (6, 4), textcoords="offset points", fontsize=9.5)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(.05, 1.6)
    ax.set_ylim(.05, 2.6)
    for f, t in ((ax.set_xticks, 0), (ax.set_yticks, 0)):
        f([.05, .1, .2, .5, 1], ["0.05", "0.1", "0.2", "0.5", "1"])
    ax.minorticks_off()
    ax.set_xlabel("amplitude predicted by random addition of transition arrays")
    ax.set_ylabel("amplitude found by the scan")
    grid(ax, "both")
    ax.legend(frameon=False, loc="lower right")
    title(fig, "How strong is the wave? Predicted with no fitted number", "Line: exact agreement. Band: within a factor of 1.5.", .93)
    save(fig, "fig4_interference")


def predictions(T):
    fig, axs = plt.subplots(1, 3, figsize=(14, 4.6), width_ratios=(1.5, 1, 1))
    U = [d for d in T if d["unseen"] and d["lines"] >= 200 and d["k_min"] <= K_STAR]
    ks, Y = np.arange(10, 70.1, .5), []
    for d in U:
        c = np.load(FS / "curves" / f"{d['spectrum']}.npz")
        Y.append(np.where(ks >= d["k_min"], z_of(np.interp(ks, c["k_coarse"], c["p_cox"])), np.nan))
    m = pd.DataFrame(Y).groupby(np.array([d["electrons"] for d in U])).mean().mean().to_numpy()
    axs[0].plot(ks, m, color=BLUE, lw=2)
    axs[0].axvline(K_STAR, color=ORANGE, lw=1.6)
    axs[0].annotate("k* = 30.99", (K_STAR, m.max()), (5, -4), textcoords="offset points", fontsize=9.5)
    axs[0].axhline(0, color=MUTED, lw=.8)
    axs[0].set_xlabel("frequency k")
    axs[0].set_ylabel("mean score of unseen spectra (sigma)")
    axs[0].set_title("P1: one frequency for all atoms?", fontsize=10.5)
    pairs = [("P2: does each atom's own note\ncontinue beyond 50,000 per cm?", [d["beyond"]["p"] for d in T if d["beyond"]], [w for d in T if d["beyond"] for w in d["tw"]["beyond"]]),
             ("P3: higher peaks than clumping\nin unseen spectra?", [pc(d) for d in U], [w["p_scan"] for d in U for w in d["tw"]["twins"]])]
    for ax, (t, a, b) in zip(axs[1:], pairs):
        e = np.linspace(0, 1, 11)
        ax.stairs(np.histogram(b, e)[0] / len(b), e, fill=True, color=SOFT, alpha=.7)
        ax.stairs(np.histogram(a, e)[0] / len(a), e, color=BLUE, lw=2.4)
        ax.axhline(.1, color=MUTED, lw=1, ls=(0, (4, 3)))
        ax.set_xlabel("p-value")
        ax.set_ylabel("share of spectra")
        ax.set_title(t, fontsize=10.5)
        ax.set_ylim(0, 1.28 * ax.dataLim.y1)
    axs[1].legend(handles=[line(BLUE, "real", lw=2.4), line(SOFT, "simulated, no wave", lw=6)], frameon=False, fontsize=9)
    for ax in axs:
        grid(ax)
    title(fig, "The frozen predictions", "A real effect would lift the blue line at the left edge of the two histograms.", 1.03)
    save(fig, "fig5_predictions")


ROWS = {1: (1, 1), 2: (1, 18)}


def cell(z):
    if z in ROWS:
        return ROWS[z]
    if z <= 10:
        return 2, z - 2 if z <= 4 else z + 8
    if z <= 18:
        return 3, z - 10 if z <= 12 else z
    if z <= 36:
        return 4, z - 18
    if z <= 54:
        return 5, z - 36
    for a, r in ((55, 6), (87, 7)):
        if z < a + 32:
            i = z - a
            return (r, i + 1) if i < 2 else (r + 2.3, i + 2) if i < 16 else (r, i - 13 + 1)


def periodic(T):
    import matplotlib.colors as mc
    fig, axs = plt.subplots(3, 1, figsize=(11.5, 17), gridspec_kw=dict(hspace=.06))
    top = {}
    for d in sorted(T, key=lambda d: d["lines"]):
        if d["lines"] >= 200:
            top[d["Z"]] = d
    rom = lambda s: s.split("_")[1]
    spec = (("Best frequency k", lambda d: d["k"], 8, 80, "{:.0f}"), ("Amplitude A", lambda d: d["amplitude"], 0, .8, "{:.2f}"), ("Coherence: halves of 200 lines with the same frequency", lambda d: d["coherence"][0]["agreement"] if d["coherence"] else None, 0, 1, "{:.0%}"))
    for ax, (t, f, lo, hi, fmt) in zip(axs, spec):
        n = mc.Normalize(lo, hi)
        for z, d in top.items():
            r, c = cell(z)
            v = f(d)
            col = BLUES(n(v)) if v is not None else "white"
            ink = "white" if v is not None and n(v) > .55 else INK
            ax.add_patch(plt.Rectangle((c, -r), .94, .94, fc=col, ec=GRID, lw=.8))
            ax.text(c + .47, -r + .68, d["spectrum"].split("_")[0], ha="center", va="center", fontsize=9.5, color=ink, weight="bold")
            ax.text(c + .47, -r + .43, rom(d["spectrum"]), ha="center", va="center", fontsize=6.5, color=ink)
            ax.text(c + .47, -r + .18, fmt.format(v) if v is not None else "-", ha="center", va="center", fontsize=8, color=ink)
        ax.set_xlim(.9, 19.1)
        ax.set_ylim(-9.4, .1)
        ax.set_aspect("equal")
        ax.axis("off")
        ax.set_title(t, fontsize=11.5, loc="left")
    title(fig, "Periodic table of the survey", "Each element shows its spectrum with the most usable lines. Darker: larger. Frequencies fall on average with atomic number, but jump between neighbours.", .92)
    save(fig, "fig6_periodic")


def ions(T):
    import matplotlib.colors as mc
    Q = [d for d in T if d["lines"] >= 200]
    fig, axs = plt.subplots(2, 1, figsize=(14.5, 9), sharex=True)
    for ax, (f, lo, hi, l) in zip(axs, ((lambda d: d["k"], 8, 80, "best frequency k"), (lambda d: d["amplitude"], 0, .8, "amplitude A"))):
        s = ax.scatter([d["Z"] for d in Q], [d["charge"] + 1 for d in Q], c=[f(d) for d in Q], cmap=BLUES, norm=mc.Normalize(lo, hi), marker="s", s=46, edgecolor=GRID, lw=.6)
        ax.set_ylabel("ionization stage")
        ax.set_yticks([1, 2, 3, 4, 6, 8, 10, 12, 15, 18], ["I", "II", "III", "IV", "VI", "VIII", "X", "XII", "XV", "XVIII"])
        fig.colorbar(s, ax=ax, label=l, pad=.01)
        grid(ax, "both")
    axs[1].set_xlabel("atomic number Z")
    title(fig, "Every element and ionization stage", "Along a column: one element. Along a rising diagonal: the same number of electrons.", .95)
    save(fig, "fig7_ions")


def correlations():
    C = pd.read_csv(FS / "correlations.csv")
    M, S = (C.pivot(index="property", columns="outcome", values=v) for v in ("rho", "p_holm"))
    from fs_properties import CAT, OUT, PHYS
    rows = [r for r in PHYS + CAT if r in M.index]
    M, S = M.loc[rows, OUT], S.loc[rows, OUT]
    import matplotlib.colors as mc
    cm = mc.LinearSegmentedColormap.from_list("d", [ORANGE, "#f3f3f3", BLUE])
    fig, ax = plt.subplots(figsize=(7.4, 10.5))
    im = ax.imshow(M, cmap=cm, vmin=-.8, vmax=.8, aspect="auto")
    for i in range(len(rows)):
        for j in range(len(OUT)):
            if np.isfinite(M.iat[i, j]):
                ax.text(j, i, f"{M.iat[i, j]:+.2f}" + ("*" if S.iat[i, j] < .01 else ""), ha="center", va="center", fontsize=9, color="white" if abs(M.iat[i, j]) > .5 else INK, weight="bold" if S.iat[i, j] < .01 else "normal")
    ax.axhline(sum(r in PHYS for r in rows) - .5, color=INK, lw=1.2)
    ax.set_xticks(range(len(OUT)), ["frequency k\n(stable only)", "amplitude", "coherence", "evidence"])
    ax.set_yticks(range(len(rows)), [r.replace("_", " ") for r in rows], color=INK)
    ax.tick_params(length=0)
    fig.colorbar(im, ax=ax, shrink=.4, label="rank correlation", pad=.03)
    title(fig, "What goes with frequency, strength and coherence?", "* p below 0.01 after correction for all tests. Below the line: properties of the catalogue, not of the atom.", .94)
    save(fig, "fig8_correlations")


def calibration():
    C = J("calibration.json")
    lab = {"three dispersions, absolute (earlier studies)": "earlier studies (PR 12, 14, 15)", "three dispersions, log": "same, log scale", "own peak removed on both sides, log": "each catalogue's own peak removed", "own peak removed, plus power in four bands": "plus noise power in bands (used here)", "own peak removed, averaged over settings": "averaged over all settings", "own peak removed, plus power in four bands, averaged over settings": "averaged, with bands (cautious p)"}
    fig, axs = plt.subplots(1, 2, figsize=(12.4, 4.2), sharey=True)
    for ax, key, nom in ((axs[0], "at_05", .05), (axs[1], "at_01", .01)):
        for i, w in enumerate(reversed(C)):
            v = [q[key] for q in C[w].values()]
            c = ORANGE if "earlier" in w else BLUE if w.endswith("four bands") else SOFT
            ax.plot([min(v), max(v)], [i, i], color=c, lw=5, alpha=.45, solid_capstyle="round")
            ax.plot(v, [i] * 3, "o", color=c, ms=8, mec="white")
        ax.axvline(nom, color=INK, lw=1.2, ls=(0, (4, 3)))
        ax.set_xlim(-.004 * nom / .05, None)
        ax.set_xlabel(f"false alarms when {nom:.0%} is promised")
        ax.xaxis.set_major_formatter(lambda x, _: f"{x:.0%}")
        ax.set_yticks(range(len(C)), [lab[w] for w in reversed(C)], color=INK)
        grid(ax, "x")
    title(fig, "The clumping test of the earlier studies was too lenient", "Simulated spectra without any wave, three line densities. Dashed: what an honest test gives.", 1.0)
    save(fig, "fig9_calibration")


def isoelectronic(T):
    Q = sorted((d for d in T if d["lines"] >= 200 and d["charge"] >= 3), key=lambda d: (d["electrons"], d["Z"]))
    ks = np.arange(20, 78.1, .25)
    X = []
    for d in Q:
        c = np.load(FS / "curves" / f"{d['spectrum']}.npz")
        X.append(np.interp(ks, c["k"], np.log1p(np.maximum(c["d160"], 0))))
    C = np.corrcoef(X)
    import matplotlib.colors as mc
    fig, ax = plt.subplots(figsize=(10, 9))
    im = ax.imshow(C, cmap=mc.LinearSegmentedColormap.from_list("d", [ORANGE, "#f3f3f3", BLUE]), vmin=-1, vmax=1)
    e = np.array([d["electrons"] for d in Q])
    last = -9
    ticks = []
    for v in np.unique(e):
        i = np.flatnonzero(e == v)
        ax.add_patch(plt.Rectangle((i[0] - .5, i[0] - .5), len(i), len(i), fill=False, ec=INK, lw=1))
        if i.mean() - last > 2.2:
            ticks.append((i.mean(), v))
            last = i.mean()
    ax.set_xticks([t for t, _ in ticks], [v for _, v in ticks], fontsize=8)
    ax.set_yticks([t for t, _ in ticks], [v for _, v in ticks], fontsize=8)
    ax.set_xlabel("number of electrons")
    ax.set_ylabel("number of electrons")
    ax.tick_params(length=0)
    fig.colorbar(im, ax=ax, shrink=.6, label="similarity of the frequency curves")
    title(fig, "Do ions with the same electrons sing alike?", "Boxes: isoelectronic sequences, charge 3 and more. Blue boxes would mean yes.", .93)
    save(fig, "fig10_isoelectronic")


def platinum(T):
    from fs_bumps import groups
    from fs_data import lines
    names = ["Pt_IV", "Pt_V", "Pt_VI", "Pt_VII", "Pt_VIII"]
    D, B = {d["spectrum"]: d for d in T}, {r["spectrum"]: r for r in J("bumps.json")}
    fig, axs = plt.subplots(5, 1, figsize=(9.6, 9.6), sharex=True, gridspec_kw=dict(hspace=.32))
    e = np.linspace(np.log(4e4), np.log(3.8e5), 76)
    for ax, n in zip(axs, names):
        L, d = lines(n)[0], D[n]
        low = np.array([".6s>" in g for g in groups(L)])
        l = np.log(L["wavenumber_cm"].to_numpy())
        a, b = np.histogram(l[low], e)[0], np.histogram(l[~low], e)[0]
        ax.stairs(a, e, fill=True, color=AQUA, alpha=.75)
        ax.stairs(a + b, e, baseline=a, fill=True, color=BLUE, alpha=.75)
        c = (2 * np.pi * np.arange(-5, 60) - d["phase"]) / d["k"]
        ax.vlines(c[(c > l[0]) & (c < l[-1])], 0, (a + b).max() * 1.12, color=ORANGE, lw=1.6)
        ax.set_ylim(0, (a + b).max() * 1.12)
        ax.set_ylabel("lines", fontsize=9)
        ax.set_title(f"{nice(n)}:  k = {d['k']:.1f},  three to four smooth bumps give this k in {B[n]['double']['same_k']:.0%} of simulations", fontsize=9.5, loc="left")
        grid(ax)
    axs[-1].set_xticks(np.log([5e4, 1e5, 2e5, 3e5]), ["50,000", "100,000", "200,000", "300,000"])
    axs[-1].set_xlabel("wavenumber (1/cm, logarithmic)")
    axs[0].legend(handles=[line(AQUA, "6s to 6p", lw=6), line(BLUE, "5d to 6p", lw=6), line(ORANGE, "crests of the fitted wave", lw=1.6)], frameon=False, fontsize=9, loc="center right")
    title(fig, "The strongest signals of the survey are ordinary platinum shells", "Each spectrum has only two groups of lines; the first is double. The wave marks their spacing, over fewer than five cycles.")
    save(fig, "fig11_platinum")


def main():
    T = load()
    todo = dict(significance=lambda: significance(T), response=lambda: response(T), coherence=lambda: coherence(T), interference=lambda: interference(T), predictions=lambda: predictions(T), periodic=lambda: periodic(T), ions=lambda: ions(T), correlations=correlations, calibration=calibration, isoelectronic=lambda: isoelectronic(T), platinum=lambda: platinum(T))
    for n in sys.argv[1:] or todo:
        todo[n]()


if __name__ == "__main__":
    main()
