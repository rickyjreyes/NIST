"""Charts of this study: python ct_figures.py [name ...]. Run after all analyses. Writes figures/*.png and figures/pdf/*.pdf."""
import json
import sys

import numpy as np
import pandas as pd

from compare import Lists  # first: the next lines put folders with another compare.py on the path
from geometry import C, CT, SL, Orbit, potentials

sys.path.insert(0, str(SL.parent / "full_survey"))
import fs_figures as f  # noqa: E402
from fs_figures import AQUA, BLUE, BLUES, GRID, INK, MUTED, ORANGE, SOFT, VIOLET, grid, line, nice, plt, title  # noqa: E402

import energies as E  # noqa: E402
from arrays import GEOMETRY, MOMENTUM, PRIMARY  # noqa: E402

f.base.F = CT / "figures"
save = f.save
J = lambda n: json.loads((CT / "results" / f"{n}.json").read_text())
SIZE, HF, DENSITY = "size of the orbit", "HF total energy", "density ground rest"
KG = np.linspace(.5, 80, 2500)
L = "spdfg"
UNUSED = CT / "results" / "unused.json"
CURVES = {"orbit": "classical orbit", "loop": "current loops", "ring": "circle of radius ⟨r⟩", "density": "circle of curvature ⟨1/r⟩"}
NAMES = {PRIMARY: "geometry, primary version", SIZE: "size of the orbit", HF: "Hartree–Fock", "measured": "measured mean energies", "HF eigenvalue": "Hartree–Fock eigenvalue", "energy of the orbit": "energy of the orbit",
         "hydrogen formula": "hydrogen formula", "Slater's rules": "Slater's rules", MOMENTUM: "momentum of the orbit"}
SETS = {"survey": (BLUE, "survey, 200 lines and more"), "later": (ORANGE, "lists of 60 to 199 lines"), "unused": (AQUA, "unopened lists, frozen test")}


def fig1():
    X = J("exact")
    S, H = X["shape"], X["hydrogen"]
    fig, axs = plt.subplots(1, 2, figsize=(12.4, 4.6), gridspec_kw=dict(wspace=.22))
    ax, e = axs[0], np.array(S["eccentricity"])
    for w, lab, y in (("1", "weight 1", 1.03), ("0.25", "weight 1/4, spin ½", .43)):
        ax.plot(e, S["other_weights"][w], color=SOFT, lw=2)
        ax.text(.02, y, lab, fontsize=9, color=MUTED, va="bottom")
    ax.plot(e, S["gap_times_a"], color=BLUE, lw=2.6)
    ax.text(.02, .74, "weight 2/3, the manuscript", fontsize=9.5, va="bottom")
    ax.axhline(np.pi / 2, color=INK, lw=.8, ls=(0, (4, 3)))
    ax.text(.02, np.pi / 2 + .015, "needle: π/2", fontsize=9, va="bottom")
    for n, l in ((1, 0), (2, 0), (2, 1), (3, 0), (3, 2), (4, 3)):
        q = np.sqrt(1 - (l + .5) ** 2 / n ** 2)
        y = np.interp(q, e, S["gap_times_a"])
        ax.plot(q, y, "o", color=ORANGE, ms=8, mec="white", zorder=4)
        ax.text(q - .012, y + .03, f"{n}{L[l]}", fontsize=9.5, ha="right")
    ax.set_xlim(0, 1.01)
    ax.set_ylim(.4, 1.68)
    ax.set_xlabel("eccentricity of the ellipse; all ellipses have the same energy")
    ax.set_title("Gap √λ₀ times the semi-axis a", fontsize=10.5, loc="left")
    grid(ax)
    ax = axs[1]
    n = np.arange(1, 5)
    v = H["levels"][PRIMARY]
    ax.plot(n, 1 / n ** 2, "_", color=INK, ms=54, mew=2)
    for l in range(4):
        m = np.arange(l + 1, 5)
        ax.plot(m + (l - 1.5) * .17, [v[f"{i}{L[l]}"] / v["1s"] for i in m], "o", color=ORANGE, ms=8, mec="white")
        for i in m:
            ax.text(i + (l - 1.5) * .17 + .055, v[f"{i}{L[l]}"] / v["1s"] * 1.05, L[l], fontsize=9, ha="left", va="bottom")
    ax.set_yscale("log")
    ax.set_yticks([.05, .1, .2, .5, 1], ["0.05", "0.1", "0.2", "0.5", "1"])
    ax.minorticks_off()
    ax.set_ylim(.036, 1.5)
    ax.set_xlim(.45, 4.6)
    ax.set_xticks(n)
    ax.set_xlabel("principal quantum number n")
    ax.set_title("Levels of hydrogen relative to 1s", fontsize=10.5, loc="left")
    ax.legend(handles=[line(INK, "exact, the same for all l", lw=2), line(ORANGE, "gap on the orbit, one dot for each l", marker="o", ls="", ms=8)], frameon=False, fontsize=9, loc="upper right")
    grid(ax)
    title(fig, "Levels of equal energy get different geometric gaps", "Left: the lowest eigenvalue depends on the shape of the orbit, the energy does not. Right: the consequence for hydrogen.")
    save(fig, "fig1_shape")


def fig2():
    """Orbits of three electrons in Pt VIII with their curvature, and the potential and ground state along each."""
    from matplotlib.collections import LineCollection
    from matplotlib.colors import LogNorm
    from scipy.linalg import eigh_tridiagonal
    from terms import solve_all
    want = [("[Xe]4f14.5d3", 5, 2), ("[Xe]4f14.5d2.6s1", 6, 0), ("[Xe]4f14.5d2.6p1", 6, 1)]
    A = solve_all(78, [c for c, _, _ in want], strict=False)
    fig, axs = plt.subplots(2, 3, figsize=(13, 7), gridspec_kw=dict(height_ratios=[2.2, 1], hspace=.1, wspace=.12), layout=None)
    norm = LogNorm(.02, 100)
    for i, (c, n, l) in enumerate(want):
        a = A[c]
        j = [s[:2] for s in a.sh].index((n, l))
        o = Orbit(potentials(a)[j], n, l, nodes=2000)
        s = np.cumsum(o.ds) - o.ds / 2
        pr = np.sqrt(np.maximum(o.p ** 2 - (o.L / o.r) ** 2, 1e-12))
        dphi = o.L / o.r ** 2 / pr * (o.ds * pr / o.p)
        phi = np.cumsum(dphi) - dphi / 2
        half = dphi.sum()
        R = np.concatenate([o.r, o.r[::-1]])
        F = np.concatenate([phi, 2 * half - phi[::-1]])
        K = np.concatenate([o.kappa, o.kappa[::-1]])
        rr, ff, kk = np.tile(R, 7), np.concatenate([F + 2 * half * m for m in range(7)]), np.tile(K, 7)
        P = np.c_[rr * np.cos(ff), rr * np.sin(ff)]
        ax = axs[0, i]
        q = LineCollection(np.stack([P[:-1], P[1:]], 1), cmap=BLUES, norm=norm, lw=1.6)
        q.set_array(kk[:-1])
        ax.add_collection(q)
        ax.plot(0, 0, "o", color=ORANGE, ms=5)
        m = 3.05
        ax.set_xlim(-m, m)
        ax.set_ylim(-m, m)
        ax.set_aspect("equal")
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(False)
        if not i:
            ax.plot([-2.9, -1.9], [-2.85, -2.85], color=INK, lw=2)
            ax.text(-2.4, -2.78, "1 bohr", fontsize=9, ha="center", va="bottom")
        ax.set_title(f"{n}{L[l]} electron\n√λ₀ = {np.sqrt(o.ground()):.2f} per bohr, a = {o.a:.2f} bohr", fontsize=10, loc="left")
        ax = axs[1, i]
        V = 2 / 3 * o.kappa ** 2
        h = o.ds
        g = 2 / (h[1:] + h[:-1])
        w, u = eigh_tridiagonal((np.r_[g, 0] + np.r_[0, g]) / h + V, -g / np.sqrt(h[1:] * h[:-1]), select="i", select_range=(0, 0))
        u = np.abs(u[:, 0]) / np.sqrt(h)
        x = np.concatenate([s, 2 * o.half - s[::-1]]) / o.half - 1
        ax.plot(x, np.concatenate([V, V[::-1]]), color=BLUE, lw=2)
        ax.set_yscale("log")
        ax.set_ylim(.05, 3e4)
        ax.axhline(o.ground(), color=INK, lw=1, ls=(0, (4, 3)))
        y = np.concatenate([u, u[::-1]]) / u.max()
        ax.plot(x, .05 * 10 ** (1.6 * y), color=ORANGE, lw=2)
        if not i:
            ax.set_ylabel("per bohr²")
            ax.text(0, o.ground() * 1.4, "λ₀", fontsize=10, ha="center", va="bottom")
        else:
            ax.set_yticklabels([])
        ax.set_xticks([-1, 0, 1], ["closest", "farthest", "closest"])
        ax.minorticks_off()
        grid(ax)
    b = fig.colorbar(plt.cm.ScalarMappable(norm, BLUES), ax=axs, pad=.015, shrink=.5, anchor=(0, 1), label="curvature κ (per bohr)")
    b.set_ticks([.03, .1, .3, 1, 3, 10, 30, 100], labels=["0.03", "0.1", "0.3", "1", "3", "10", "30", "100"])
    b.ax.minorticks_off()
    axs[1, 2].legend(handles=[line(BLUE, "(2/3) κ² along the orbit", lw=2), line(ORANGE, "lowest mode (arbitrary scale)", lw=2)], frameon=False, fontsize=9, loc="upper center")
    title(fig, "Orbits of the electrons of Pt VIII and the operator on them", "Seven radial periods in the field of the Hartree–Fock ion. The potential is highest at the turning points; the lowest mode sits between them.")
    save(fig, "fig2_orbits")


def fig3():
    A, I = J("absolute"), pd.read_csv(CT / "ions.csv")
    fig, axs = plt.subplots(1, 2, figsize=(12.4, 4.6), sharex=True, gridspec_kw=dict(wspace=.2))
    q = I.charge + 1
    x = np.array([1, 92])
    d = A["versions"][PRIMARY]
    r = I.ionization_energy / I["ionization " + PRIMARY]
    ax = axs[0]
    ax.plot(q * np.random.default_rng(0).uniform(.97, 1.03, len(q)), r, "o", color=BLUE, ms=3, alpha=.35, mew=0)
    ax.plot(x, np.exp(d["intercept"]) * x ** d["slope"] if "intercept" in d else np.exp(np.median(np.log(r) - d["slope"] * np.log(q))) * x ** d["slope"], color=INK, lw=1.4)
    ax.axhline(1, color=ORANGE, lw=2)
    ax.text(1.05, 1.12, "geometry right", fontsize=9.5, va="bottom")
    ax.text(6, .0045, f"slope {d['slope']:.2f}", fontsize=9.5)
    ax.set_ylim(.0009, 2)
    ax.set_title("Measured ionization energy / (ħc √λ₀)", fontsize=10.5, loc="left")
    ax = axs[1]
    r = I.ionization_energy / (q / 2 * np.sqrt(I.lam3) * 27.211386)
    ax.plot(q * np.random.default_rng(0).uniform(.97, 1.03, len(q)), r, "o", color=BLUE, ms=3, alpha=.35, mew=0)
    ax.axhline(1, color=ORANGE, lw=2)
    ax.set_ylim(.0009, 2)
    ax.set_title("The same with the strength of the force put in: gap × (charge + 1) α/2", fontsize=10.5, loc="left")
    for ax in axs:
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_yticks([.001, .01, .1, 1], ["0.001", "0.01", "0.1", "1"])
        ax.set_xticks([1, 3, 10, 30, 92], ["1", "3", "10", "30", "92"])
        ax.minorticks_off()
        ax.set_xlabel("charge seen by the outer electron (charge of the ion + 1)")
        grid(ax)
    title(fig, "The geometry misses the strength of the force", f"One dot for each of {len(I):,} ions, hydrogen to uranium. The orbit knows the size of the ion, and one power of the charge is missing in the energy.")
    save(fig, "fig3_absolute")


def groups():
    """Rows of the chart of the versions: label -> versions"""
    g = {f"geometry: {CURVES[c]}": [v for v in E.VERSIONS if v.startswith(c)] for c in ("orbit", "density", "ring", "loop")}
    return {"Hartree–Fock": [HF], "energy of the orbit": ["energy of the orbit"], "size of the orbit": [SIZE], **g}


def results(kind):
    """{set: {version: numbers}} of the energies or the curves, with the frozen test if it is there"""
    U = json.loads(UNUSED.read_text()) if UNUSED.exists() else None
    if kind == "order":
        R = {t: J("energies")[t]["versions"] for t in ("survey", "later")}
        return R | ({"unused": U["versions"]} if U else {})
    R = {t: {v: x["match"] for v, x in d.items()} for t, d in J("compare_within").items()}
    return R | ({"unused": {v: x["match"] for v, x in U["curves"].items()}} if U else {})


def fig4():
    R, G = results("order"), groups()
    fig, ax = plt.subplots(figsize=(10.4, 5.4))
    for i, (lab, vs) in enumerate(G.items()):
        for j, t in enumerate(R):
            y = -i + .24 * (1 - j)
            o = [R[t][v]["order"] for v in vs]
            ax.plot(o, [y] * len(o), "o", color=SETS[t][0], ms=6.5, mec="white", mew=.6, alpha=.95)
            if PRIMARY in vs:
                ax.plot(R[t][PRIMARY]["order"], y, "o", ms=11, mfc="none", mec=INK, mew=1.3)
    ax.axvline(.5, color=INK, lw=1)
    ax.text(.502, .62, "chance", fontsize=9)
    ax.set_yticks([-i for i in range(len(G))], list(G), color=INK)
    ax.set_ylim(-len(G) + .4, .95)
    ax.set_xlim(.4, 1.01)
    ax.set_xticks([.4, .5, .6, .7, .8, .9, 1], ["40%", "50%", "60%", "70%", "80%", "90%", "100%"])
    ax.set_xlabel("pairs of transition arrays in the right order of energy (mean over ions)")
    ax.tick_params(axis="y", length=0)
    ax.legend(handles=[line(SETS[t][0], SETS[t][1], marker="o", ls="", ms=7) for t in R] + [line(INK, "primary version", marker="o", mfc="none", ls="", ms=10)], frameon=False, fontsize=9, loc="upper center", bbox_to_anchor=(.42, -.13), ncol=4, columnspacing=1.2)
    grid(ax, "x")
    title(fig, "Geometry sorts the energies, but every version does worse than atomic theory", "Each dot is one of the eight versions of a curve: two modes, two maps to energy, two ways to count electrons.")
    save(fig, "fig4_order")


def fig5():
    K = pd.read_csv(CT / "results" / "k_each.csv.gz")
    S = pd.read_csv(CT / "spectra.csv")
    fig, axs = plt.subplots(1, 4, figsize=(15.2, 4.5), sharey=True, gridspec_kw=dict(wspace=.07))
    x = np.array([5, 200])
    for ax, (c, D, lab) in zip(axs, (("k_R1", S, "R1: two modes of one orbit"), (f"R4 {PRIMARY}", K, "R4: arrays, geometric energies"), (f"R4 {HF}", K, "R4: arrays, Hartree–Fock"), ("R4 measured", K, "R4: arrays, measured mean energies"))):
        k = (D.k if c == "k_R1" else D.observed).to_numpy(float)
        p = D[c].to_numpy(float)
        ok = np.isfinite(p)
        near = np.abs(np.log(p / k)) < .1
        ax.fill_between(x, x * np.exp(-.1), x * np.exp(.1), color=GRID, lw=0)
        ax.plot(np.clip(p[ok & ~near], 5, 190), k[ok & ~near], "o", color=SOFT, ms=4.5, mec="white", mew=.4)
        ax.plot(p[near], k[near], "o", color=BLUE, ms=5, mec="white", mew=.4)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(4.7, 200)
        ax.set_ylim(6, 90)
        ax.set_xticks([5, 10, 20, 40, 80, 160], ["5", "10", "20", "40", "80", "160"])
        ax.set_yticks([10, 20, 40, 80], ["10", "20", "40", "80"])
        ax.minorticks_off()
        ax.set_xlabel("k predicted")
        ax.set_title(f"{lab}\n{100 * near[ok].mean():.0f}% within 10%, {ok.sum()} lists", fontsize=10, loc="left")
        grid(ax, "both")
    axs[0].set_ylabel("k measured")
    title(fig, "Frequencies from geometry do not meet the measured ones", "Gray band: within 10%. About 1 list in 10 lies there by chance. Points beyond the scale are drawn at the edge.")
    save(fig, "fig5_k")


def fig6():
    R = results("match")
    rows = [("measured", "measured mean energies"), (HF, "Hartree–Fock"), (SIZE, "size of the orbit"), (DENSITY, "geometry, curvature ⟨1/r⟩"), ("orbit wave rest all", "geometry, wave on the orbit"), (PRIMARY, "geometry, primary version")]
    fig, axs = plt.subplots(1, len(R), figsize=(4.9 * len(R), 3.9), sharey=True, gridspec_kw=dict(wspace=.06))
    for ax, t in zip(np.atleast_1d(axs), R):
        for i, (v, lab) in enumerate(rows):
            if v not in R[t]:
                continue
            q = R[t][v]
            ax.plot([q["exchanged"] - 2 * q["sd"], q["exchanged"] + 2 * q["sd"]], [-i, -i], color=SOFT, lw=9, solid_capstyle="butt")
            ax.plot(q["own"], -i, "o", color=BLUE, ms=9, mec="white")
            ax.text(max(q["own"], q["exchanged"] + 2 * q["sd"]) + .02, -i, "p < 0.002" if q["p"] < .002 else f"p = {q['p']:.2f}" if q["p"] >= .01 else f"p = {q['p']:.3f}", fontsize=9, va="center")
        ax.set_yticks([-i for i in range(len(rows))], [r[1] for r in rows], color=INK)
        ax.tick_params(axis="y", length=0)
        ax.set_xlim(0, .8)
        ax.set_xticks([0, .2, .4, .6])
        ax.set_ylim(-len(rows) + .5, .5)
        ax.set_title(SETS[t][1], fontsize=10.5, loc="left")
        ax.set_xlabel("correlation of measured and predicted curve")
        grid(ax, "x")
    fig.legend(handles=[line(BLUE, "energies where they belong", marker="o", ls="", ms=8), line(SOFT, "energies exchanged between the arrays (95%)", lw=8)], frameon=False, fontsize=9, loc="upper center", bbox_to_anchor=(.5, -.06), ncol=2)
    title(fig, "Which calculated energies carry the pattern?", "Line numbers and widths alone already give the gray range. A theory that knows the energies lies to the right of it.")
    save(fig, "fig6_exchange")


def fig7():
    R, K = J("energies")["together"]["versions"], pd.read_csv(CT / "results" / "k_each.csv.gz")
    c = E.CLASSES[1]
    fig, ax = plt.subplots(figsize=(8.8, 5))
    x = np.arange(len(c))
    lo, hi = 1 / np.percentile(K.observed, [90, 10])
    ax.fill_between([-.3, len(c) + .6], lo, hi, color=GRID, lw=0)
    ax.text(-.25, lo * 1.06, "accuracy that a prediction of k needs: 1/k", fontsize=9.5, va="bottom")
    for v, col in ((PRIMARY, ORANGE), (DENSITY, AQUA), (SIZE, VIOLET), (HF, BLUE)):
        y = [R[v]["error_by_charge"].get(q, np.nan) for q in c]
        ax.plot(x, y, "-o", color=col, lw=2, ms=8, mec="white")
        ax.text(len(c) - .85, y[-1] * {DENSITY: 1.07, SIZE: .93}.get(v, 1), {PRIMARY: "geometry,\nprimary version", DENSITY: "geometry, ⟨1/r⟩", SIZE: "size of the orbit", HF: "Hartree–Fock"}[v], fontsize=9.5, va="center")
    ax.set_yscale("log")
    ax.set_yticks([.01, .03, .1, .3, 1], ["0.01", "0.03", "0.1", "0.3", "1"])
    ax.minorticks_off()
    ax.set_ylim(.006, 1.2)
    ax.set_xlim(-.3, len(c) + .6)
    ax.set_xticks(x, c)
    ax.set_xlabel("charge of the ion")
    ax.set_ylabel("typical error of ln(E₂/E₁)")
    grid(ax)
    title(fig, "The geometry is more than ten times too inexact to predict k", "Median error of the energy ratio of two arrays. Gray: 1/k for the middle 80% of the measured k.")
    save(fig, "fig7_accuracy")


def fig8():
    R = pd.read_csv(CT / "results" / "sequences.csv")
    z = R[(R.jump_low == 0) & (R.jump_high >= 1) & (R.ions >= 4)]
    fig, axs = plt.subplots(1, 3, figsize=(13, 4.5), sharey=True, gridspec_kw=dict(wspace=.07))
    m = np.array([-.2, 1.6])
    for ax, (c, lab) in zip(axs, (("Hartree-Fock", "Hartree–Fock"), ("size", "size of the orbit"), ("geometry", "geometry, primary version"))):
        ax.plot(m, m, color=INK, lw=1)
        ax.plot(z[c], z.measured, "o", color=BLUE, ms=3, alpha=.25, mew=0)
        ax.set_xlim(*m)
        ax.set_ylim(*m)
        ax.set_xlabel("growth calculated")
        ax.set_title(f"{lab}, correlation {np.corrcoef(z[c], z.measured)[0, 1]:.2f}", fontsize=10.5, loc="left")
        grid(ax, "both")
    axs[0].set_ylabel("growth measured")
    title(fig, "How the ratio of two energies grows with the charge of the ion", f"d ln(E₂/E₁) / d ln(charge + 1) along isoelectronic sequences, for {len(z):,} pairs of an array with and an array without change of the principal quantum number.")
    save(fig, "fig8_sequences")


def fig9():
    """Measured curves, geometry and Hartree-Fock: best, median and worst matches of the geometry, not a selection of successes."""
    A = pd.read_csv(CT / "results" / "match_each.csv.gz").sort_values(PRIMARY, ascending=False, ignore_index=True)
    n = len(A)
    pick = [("best four", [0, 1, 2, 3]), ("around the median", [n // 2 - 2, n // 2 - 1, n // 2, n // 2 + 1]), ("worst four", [n - 4, n - 3, n - 2, n - 1])]
    D = {t: Lists.read(t) for t in ("survey", "later")}
    fig, axs = plt.subplots(3, 4, figsize=(13.4, 6.4), sharex=True, gridspec_kw=dict(hspace=.42, wspace=.08))
    for r, (lab, idx) in enumerate(pick):
        for ax, i in zip(axs[r], idx):
            s, d = A.spectrum[i], D[A.set[i]]
            o = d.D[d.names.index(s)]
            ax.fill_between(KG, 0, o / np.nanmax(o), color="#d6e5f8", lw=0)
            ax.plot(KG, o / np.nanmax(o), color=BLUE, lw=1.3)
            for v, col in ((HF, SOFT), (PRIMARY, ORANGE)):
                c = np.abs(d.amplitude(s, v)) ** 2
                ax.plot(KG, c / c[KG > 6].max(), color=col, lw=1.7)
            ax.set_yticks([])
            ax.set_xlim(6, 80)
            ax.set_ylim(0, 1.05)
            ax.set_title(f"{nice(s)}, correlation {A[PRIMARY][i]:.2f}", fontsize=9.5, loc="left")
            ax.grid(axis="x", color=GRID, lw=.7)
        axs[r, 0].set_ylabel(lab, fontsize=10)
    for ax in axs[2]:
        ax.set_xlabel("frequency k")
    fig.legend(handles=[line(BLUE, "measured", lw=2), line(ORANGE, "geometry, primary version", lw=2), line(SOFT, "Hartree–Fock", lw=2)], frameon=False, ncol=3, loc="upper right", bbox_to_anchor=(.905, .955), fontsize=9)
    title(fig, "Measured and calculated curves", f"From the best to the worst match of the geometry among {n} lists.")
    save(fig, "fig9_examples")


def fig10():
    A = J("assumptions")
    lab = {"torsion from spin-orbit coupling": "torsion from spin–orbit coupling added", "exchange averaged over 10% in r": "exchange averaged over 10% of r", "exchange averaged over 35% in r": "exchange averaged over 35% of r", "relativistic orbit": "relativistic orbit",
           "energy from Hartree-Fock, not quantized": "energy from Hartree–Fock", "weight of kappa^2 0.50": "weight 1/2 instead of 2/3", "weight of kappa^2 0.33": "weight 1/3", "weight of kappa^2 0.25": "weight 1/4", "weight of kappa^2 1.00": "weight 1",
           "spin 1/2: weight 1/4, sign change after one period": "spin ½ locked to the frame", "old quantum theory: L = l + 1, radial action n - l - 1": "orbits of the old quantum theory"}
    q = sorted(A["assumptions"], key=lambda k: A["assumptions"][k]["two_arrays"]["median_change"])
    fig, ax = plt.subplots(figsize=(9.6, 6))
    for i, k in enumerate(q):
        for c, col, dy in (("two_arrays", BLUE, .17), ("two_orbitals", ORANGE, -.17)):
            v = 100 * (np.exp(A["assumptions"][k][c]["median_change"]) - 1)
            ax.plot([0, v], [i + dy] * 2, color=col, lw=5, solid_capstyle="butt")
            ax.text(v + 1, i + dy, f"{v:.0f}%" if v >= 1 else "under 1%", fontsize=8.5, va="center")
    ax.axvline(3, color=INK, lw=1, ls=(0, (4, 3)))
    ax.text(3.6, len(q) - .38, "3%, the resolution of the scan", fontsize=9, va="center")
    ax.set_yticks(range(len(q)), [lab[k] for k in q], color=INK)
    ax.set_ylim(-.6, len(q) - .1)
    ax.tick_params(axis="y", length=0)
    ax.set_xlabel("typical change of the predicted k")
    ax.legend(handles=[line(BLUE, "k from two arrays (R3)", lw=5), line(ORANGE, "k from two orbitals (R2)", lw=5)], frameon=False, fontsize=9, loc="lower right")
    grid(ax, "x")
    title(fig, "The predicted k depends on choices that the theory leaves open", f"One assumption changed at a time, median over {A['lists']} spectra of the survey.")
    save(fig, "fig10_assumptions")


def fig11():
    U = json.loads(UNUSED.read_text())
    lab = {"E1": "order of arrays: geometry vs chance", "E2": "order of arrays: geometry vs orbit size", "E3": "energies: Hartree–Fock with geometry vs without", "E4": "energies: Hartree–Fock and size, with geometry vs without",
           "E5": "curve: geometry vs exchanged energies", "E6": "k within 10%: geometry vs exchanged energies", "E7": "order of arrays: best version vs orbit size", "E8": "energies: Hartree–Fock with best version vs without",
           "E9": "energies: Hartree–Fock and size, with best version vs without", "E10": "log gain for k: Hartree–Fock with best version vs without", "E11": "curve: best version vs exchanged energies", "E12": "k within 10%: best version vs exchanged energies",
           "E13": "curve: best version vs orbit size", "E14": "curve: wave on the orbit vs exchanged energies", "E15": "k within 10%: two modes of one orbit (R1) vs exchanged ions", "E16": "k within 10%: two orbitals (R2) vs exchanged ions",
           "C1": "order of arrays: Hartree–Fock vs orbit size", "C2": "curve: Hartree–Fock vs exchanged energies", "C3": "k within 10%: Hartree–Fock vs exchanged energies", "C4": "curve: measured energies vs exchanged energies", "C5": "curve: orbit size vs exchanged energies",
           "C6": "energies: Hartree–Fock with orbit size vs without", "C7": "energies: orbit size with geometry vs without", "C8": "log gain for k: Hartree–Fock vs other lists"}
    rows = [(k.split()[0], v) for k, v in {**U["endpoints"], **U["controls"]}.items()]
    fig, ax = plt.subplots(figsize=(11, 9.6))
    for i, (k, v) in enumerate(rows):
        y = -i - (.7 if k[0] == "C" else 0)
        ok = v["passed"] if "passed" in v else v["p"] < .05
        ax.plot([v["reference"], v["value"]], [y, y], color=SOFT, lw=3, zorder=1)
        ax.plot(v["reference"], y, "o", ms=9, mfc="white", mec=MUTED, mew=1.6, zorder=2)
        ax.plot(v["value"], y, "o", ms=9, color=BLUE if ok else ORANGE, mec="white", zorder=3)
        p = v.get("p_corrected", v["p"])
        ax.text(1.04, y, ("passed" if ok else "failed") + (", p < 0.001" if p < .001 else f", p = {p:.3f}" if p < .0995 else f", p = {p:.2f}"), fontsize=9.5, va="center")
    ax.set_yticks([-i - (.7 if k[0] == "C" else 0) for i, (k, _) in enumerate(rows)], [f"{k}  {lab[k]}" for k, _ in rows], color=INK, fontsize=9.5)
    ax.set_xlim(-.01, 1.02)
    ax.set_xlabel("share in the right order, share of variance explained, correlation or share of hits (E10 and C8: log gain per list)")
    ax.tick_params(axis="y", length=0)
    ax.legend(handles=[line(BLUE, "result, passed", marker="o", ls="", ms=8), line(ORANGE, "result, failed", marker="o", ls="", ms=8), line(MUTED, "what it had to beat", marker="o", mfc="white", mew=1.6, ls="", ms=8)], frameon=False, fontsize=9, loc="upper center", bbox_to_anchor=(.45, -.09), ncol=3)
    grid(ax, "x")
    n = U["lists"]
    title(fig, "The frozen test on lists that nobody had opened", f"{n['with_two_arrays']} lists with {n['arrays']:,} transition arrays; curves of {n['scanned']} lists. E: endpoints of the geometry. C: controls with conventional theory.")
    save(fig, "fig11_frozen")


def fig12():
    """Distribution of the error of k, own against exchanged predictions."""
    S, g = pd.read_csv(CT / "spectra.csv"), np.random.default_rng(0)
    fig, axs = plt.subplots(1, 4, figsize=(15.2, 4.2), sharey=True, gridspec_kw=dict(wspace=.07))
    t = np.geomspace(.01, 3, 200)
    for ax, (c, lab) in zip(axs, (("k_R1", "R1: two modes of one orbit"), ("k_R2", "R2: two orbitals"), ("k_R4", "R4: arrays, geometric energies"), ("k_HF", "R4: arrays, Hartree–Fock"))):
        d = S[np.isfinite(S[c])]
        e = np.log(d[c] / d.k).to_numpy()
        z = np.array([(np.abs(np.log(g.permutation(d[c].to_numpy()) / d.k.to_numpy()))[None] < t[:, None]).mean(1) for _ in range(1000)])
        lo, hi = np.percentile(z, [2.5, 97.5], 0)
        ax.fill_between(t, 100 * lo, 100 * hi, color=SOFT, lw=0)
        ax.plot(t, 100 * (np.abs(e)[None] < t[:, None]).mean(1), color=BLUE, lw=2.2)
        ax.set_xscale("log")
        ax.set_xlim(.01, 3)
        ax.set_ylim(0, 100)
        ax.set_xticks([.01, .03, .1, .3, 1], ["1%", "3%", "10%", "30%", "×2.7"])
        ax.set_yticks([0, 25, 50, 75, 100], ["0%", "25%", "50%", "75%", "100%"])
        ax.minorticks_off()
        ax.set_xlabel("error of k up to")
        ax.set_title(f"{lab}\nmedian factor {np.exp(np.median(np.abs(e))):.2f}, {len(d)} lists", fontsize=10, loc="left")
        grid(ax, "both")
    axs[0].set_ylabel("share of the lists")
    axs[0].legend(handles=[line(BLUE, "prediction for this ion", lw=2.2), line(SOFT, "predictions exchanged\nbetween the ions (95%)", lw=8)], frameon=False, fontsize=9, loc="upper left")
    title(fig, "Errors of the predicted frequencies", "Cumulative share of lists. A rule that knows something about an ion lies above the gray band, most of all on the left.")
    save(fig, "fig12_errors")


def fig13():
    """Every spectrum, by element."""
    S = pd.read_csv(CT / "spectra.csv")
    el = S.drop_duplicates("Z").set_index("Z").element
    fig, axs = plt.subplots(3, 1, figsize=(14, 8.4), sharex=True, sharey=True, gridspec_kw=dict(hspace=.24))
    for ax, (c, lab) in zip(axs, (("k_R1", "R1: two modes of the outermost orbit, nothing from the list"), ("k_R4", "R4: arrays with geometric energies"), ("k_HF", "R4: arrays with Hartree–Fock energies"))):
        d = S[np.isfinite(S[c])]
        r = (d[c] / d.k).to_numpy()
        x = d.Z.to_numpy() + (d.charge.to_numpy() % 8 - 3.5) * .09
        near = np.abs(np.log(r)) < .1
        ax.axhspan(np.exp(-.1), np.exp(.1), color=GRID, lw=0)
        ax.plot(x[~near], np.clip(r[~near], .09, 11), "o", color=SOFT, ms=4.5, mec="white", mew=.4)
        ax.plot(x[near], r[near], "o", color=BLUE, ms=5.5, mec="white", mew=.4)
        ax.set_yscale("log")
        ax.set_ylim(.08, 12.5)
        ax.set_yticks([.1, .3, 1, 3, 10], ["0.1", "0.3", "1", "3", "10"])
        ax.minorticks_off()
        ax.set_title(f"{lab}: {near.sum()} of {len(d)} within 10%", fontsize=10.5, loc="left")
        grid(ax)
    t = [1, 6, 11, 18, 22, 26, 30, 36, 40, 44, 50, 54, 58, 64, 70, 74, 78, 82, 90, 95]
    axs[-1].set_xticks([z for z in t if z in el.index], [el[z] for z in t if z in el.index])
    axs[-1].set_xlim(0, el.index.max() + 1)
    axs[-1].set_xlabel("element, in the order of nuclear charge")
    axs[1].set_ylabel("k predicted / k measured")
    title(fig, "Predicted over measured frequency for every spectrum", "One dot per ion; ions of one element are drawn side by side. Gray band: within 10%.")
    save(fig, "fig13_elements")


SHORT = {"neutral": "0", "charge 1": "1", "charge 2 and 3": "2–3", "charge 4 to 8": "4–8", "charge 9 and more": "9+"}


def fig14():
    """Order of the arrays by charge of the ion: where the primary version does well and where it fails."""
    A, B = J("neutral")["order"], J("after")["unopened"]["by_charge"]
    fig, axs = plt.subplots(1, 3, figsize=(14.6, 4.7), sharey=True, gridspec_kw=dict(wspace=.06))
    names = {HF: ("Hartree–Fock", BLUE), "energy of the orbit": ("energy of the orbit", MUTED), SIZE: ("size of the orbit", VIOLET), PRIMARY: ("geometry, primary version", ORANGE)}
    for ax, t, head in zip(axs, ("survey", "later", "new"), ("survey, 200 lines and more", "lists of 60 to 199 lines", "frozen test, 1 to 59 lines")):
        q = {k: x[t] for k, x in A.items()} if t != "new" else {k: x for k, x in B.items() if k != "all"}
        x = [list(SHORT).index(k) for k in q]
        for v, (lab, col) in names.items():
            y = [d["order"][v] for d in q.values()]
            many = [d["lists"] >= 5 for d in q.values()]
            f = [(a, b) for a, b, m in zip(x, y, many) if m]
            ax.plot(*zip(*f), "-o", color=col, lw=2, ms=8, mec="white", label=lab)
        ax.axhline(.5, color=INK, lw=1)
        n = {k: d["lists"] for k, d in q.items()}
        ax.set_xticks(range(len(SHORT)), [f"{s}\n{n.get(k, 1 if k == 'neutral' else 0)}" for k, s in SHORT.items()])
        ax.set_xlim(-.4, len(SHORT) - .6)
        ax.set_title(head, fontsize=10.5, loc="left")
        ax.set_xlabel("charge of the ion, number of lists")
        ax.set_ylim(.35, 1.01)
        grid(ax, "y")
    axs[0].text(0, .51, "chance", fontsize=9)
    axs[2].text(-.3, .68, "groups with fewer\nthan 5 lists\nnot drawn", fontsize=9, color=MUTED)
    axs[0].set_yticks([.4, .5, .6, .7, .8, .9, 1], ["40%", "50%", "60%", "70%", "80%", "90%", "100%"])
    axs[0].set_ylabel("pairs of arrays in the right order")
    fig.legend(*axs[0].get_legend_handles_labels(), frameon=False, fontsize=9.5, loc="upper center", bbox_to_anchor=(.5, -.05), ncol=4)
    title(fig, "The curvature operator sorts neutral atoms well and highly charged ions badly", "The primary version, fixed before any comparison. The division by charge was made after the fact.")
    save(fig, "fig14_charge")


def fig15():
    """Part C: order of the arrays in every neutral atom, and which atoms carry the gain of the geometry."""
    R = J("levels")
    D = pd.DataFrame(R["each"])
    D["el"] = D.atom.str.split("_").str[0]
    fig, axs = plt.subplots(1, 2, figsize=(12.6, 5), gridspec_kw=dict(wspace=.22, width_ratios=[1, 1.35]))
    ax = axs[0]
    ax.plot([0, 1], [0, 1], color=INK, lw=1)
    up = D.geometry > D["size"]
    ax.scatter(D["size"][~up], D.geometry[~up], s=20 + D.arrays[~up] / 1.6, color=SOFT, edgecolor="white", lw=.8, zorder=2)
    ax.scatter(D["size"][up], D.geometry[up], s=20 + D.arrays[up] / 1.6, color=BLUE, edgecolor="white", lw=.8, zorder=3)
    for n, dx, dy in (("Ce", .025, -.01), ("Nb", .025, -.01), ("Th", .025, -.01), ("Zr", .025, -.01), ("Cd", -.02, -.05), ("La", .025, -.01)):
        q = D[D.el == n].iloc[0]
        ax.text(q["size"] + dx, q.geometry + dy, n, fontsize=9)
    ax.text(.025, .99, "Er, Ta", fontsize=9)
    ax.set_xlim(-.04, 1.04)
    ax.set_ylim(-.04, 1.04)
    t = [0, .25, .5, .75, 1]
    ax.set_xticks(t, [f"{100 * v:.0f}%" for v in t])
    ax.set_yticks(t, [f"{100 * v:.0f}%" for v in t])
    ax.set_xlabel("pairs in the right order: size of the orbit")
    ax.set_ylabel("pairs in the right order: geometry")
    ax.set_title(f"geometry ahead in {int(up.sum())} atoms, size in {int((D.geometry < D['size']).sum())}, equal in {int((D.geometry == D['size']).sum())}", fontsize=10.5, loc="left")
    grid(ax, "both")
    ax = axs[1]
    d = D.sort_values("gain_N4", ascending=False).reset_index(drop=True)
    y = 1000 * d.gain_N4
    big = d.el.isin(["Co", "Pt", "Ni"])
    ax.bar(d.index[~big], y[~big], width=.7, color=MUTED)
    ax.bar(d.index[big], y[big], width=.7, color=ORANGE)
    for i in d.index[big]:
        ax.text(i + .6, y[i] - .06, {"Co": "Co", "Pt": "Pt", "Ni": "Ni"}[d.el[i]], fontsize=10, va="center")
    ax.axhline(0, color=INK, lw=1)
    ax.set_xticks([])
    ax.set_xlabel(f"{len(d)} neutral atoms, sorted")
    ax.set_ylabel("share in the gain of explained variance (thousandths)")
    ax.set_title(f"three atoms carry {100 * y[big].sum() / y.sum():.0f}% of the gain of N4", fontsize=10.5, loc="left")
    grid(ax, "y")
    title(fig, "The test on energy levels of neutral atoms", f"{R['atoms']} atoms, {R['arrays']:,} arrays with configurations that occur in no line list used before. Area of a dot: number of arrays.")
    save(fig, "fig15_levels")


ALL = {k: v for k, v in globals().items() if k[:3] == "fig" and k[3:].isdigit()}
if __name__ == "__main__":
    for k in sys.argv[1:] or ALL:
        if k == "fig11" and not UNUSED.exists():
            continue
        ALL[k]()
        print(k, flush=True)
