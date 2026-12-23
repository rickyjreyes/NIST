"""Charts: python figures_configuration.py (after laws, phases, structure, blind, followup, ranks)"""
import sys
from pathlib import Path

sys.path[:0] = [str(Path(__file__).resolve().parent.parent / "atomic_signatures")]
import figures as base  # noqa: E402  (before core, which adds another figures.py to the path)
from figures import CH, GRID, INK, MUTED, nice, plt, save, title  # noqa: E402
from laws import *  # noqa: E402,F403

base.F = HERE / "figures"
BLUE, ORANGE, AQUA, VIOLET = "#257de0", "#f47230", "#00b894", "#6a4ce2"
CH = {**CH, 3: (VIOLET, "three removed (IV)", "^")}


def charge_legend(fig_or_ax, **k):
    h = [plt.Line2D([], [], marker=m, color=c, lw=0, ms=8, label=l) for c, l, m in CH.values()]
    fig_or_ax.legend(handles=h, frameon=False, **k)


def main():
    J = lambda f: json.loads((HERE / f).read_text())
    T, laws, B, ph, fu = table(), J("laws.json"), J("blind_result.json"), J("phases.json"), J("followup.json")
    info = ionization()
    R = {n: json.loads((SIG / "results" / f"{n}.json").read_text()) for n in T.index}
    stable = {n: json.loads((SIG / "audit" / f"{n}.json").read_text())["stable"] for n in T.index}
    k, ci = {n: R[n]["k"] for n in T.index}, {n: R[n]["ci68"]["k"] for n in T.index}
    X = {n: describe(n, info) for n in B["eligible"]}
    for n, v in B["targets"].items():
        k[n], stable[n], ci[n] = v["k"], v["stable"], (v["k"] - v["sigma_k"], v["k"] + v["sigma_k"])
    X |= {n: T.loc[n].to_dict() for n in T.index}
    D = [n for n in k if X[n]["d_row"] > 0]
    L1 = json.loads((HERE / "predictions" / "blind_targets.json").read_text())["laws"]["L1"]

    def point(ax, x, n, label=False, dx=(6, 3)):
        c, _, m = CH[X[n]["charge"]]
        ax.plot([x, x], ci[n], color=c, lw=2, alpha=.4, zorder=2)
        ax.plot(x, k[n], m, color=c if stable[n] else "white", mec=c, mew=1.3, ms=8, zorder=3)
        if label:
            ax.annotate(nice(n), (x, k[n]), dx, textcoords="offset points", fontsize=8.5)

    # 1 d occupancy
    fig, axs = plt.subplots(1, 3, figsize=(13, 5), sharey=True)
    for ax, r, lab in zip(axs, (3, 4, 5), ("3d row (Sc to Zn)", "4d row (Y to Cd)", "5d row (La, Hf to Hg)")):
        w = [n for n in D if X[n]["d_row"] == r]
        seen = {}
        for n in sorted(w, key=lambda n: k[n]):
            i = seen.setdefault(X[n]["n_d"], 0)
            seen[X[n]["n_d"]] += 1
            point(ax, X[n]["n_d"] + .16 * (i % 3 - 1), n, n in TRIO + ["Cu_II", "Ag_II", "Co_I"])
        ax.plot([0, 10], [L1["intercept"], L1["intercept"] + 10 * L1["slope"]], color=INK, lw=1.2, ls=(0, (4, 3)), zorder=1)
        ax.set_title(lab, fontsize=10.5)
        ax.set_xlabel("d electrons in the ground state")
        ax.set_xticks(range(0, 11, 2))
        ax.grid(axis="y", color=GRID, lw=.7)
        ax.set_axisbelow(True)
    axs[0].set_ylabel("Best frequency k")
    charge_legend(fig, loc="lower center", ncol=4, bbox_to_anchor=(.5, -.09))
    title(fig, "Does the frequency fall as the d shell fills?", "Dashed: the line through Ti I, Fe II and Co II. Filled: stable peak. Open: peak moves with the binning. Without those three, no straight line is supported (p = 0.91).", .97)
    save(fig, "fig1_d_occupancy")

    # 2 Z and stage
    fig, ax = plt.subplots(figsize=(10, 5.2))
    for n in k:
        point(ax, X[n]["Z"] + {0: -.3, 1: 0, 2: .3, 3: .45}[X[n]["charge"]], n)
    ax.set_xlabel("Atomic number Z")
    ax.set_ylabel("Best frequency k")
    ax.grid(axis="y", color=GRID, lw=.7)
    charge_legend(ax, loc="upper center", ncol=4, bbox_to_anchor=(.5, -.12))
    title(fig, "Frequency against atomic number and charge, all 94 spectra", "Filled: stable peak. Open: peak moves with the binning. No trend with Z or charge survives correction.", .93)
    save(fig, "fig2_Z_and_stage")

    # 3 periodic table
    pos = {}
    rows = {1: ["H"] + [None] * 16 + ["He"], 2: ["Li", "Be"] + [None] * 10 + "B C N O F Ne".split(), 3: ["Na", "Mg"] + [None] * 10 + "Al Si P S Cl Ar".split(),
            4: "K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr".split(), 5: "Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe".split(),
            6: "Cs Ba La Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn".split(), 7.5: [None] * 3 + "Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu".split(), 8.5: [None] * 3 + "Th Pa U".split()}
    for r, q in rows.items():
        for c, e in enumerate(q):
            if e:
                pos[e] = (c, r)
    pf = {n: R[n]["cox"]["p"]["maxD"] for n in T.index} | {n: v["p_free"] for n, v in B["targets"].items()} | {"Co_I": fu["Co_I"]["p_free_100k"]}
    fig, ax = plt.subplots(figsize=(13, 7.4))
    for e, (c, r) in pos.items():
        w = sorted((n for n in k if n.split("_")[0] == e), key=lambda n: X[n]["charge"])
        best = min((pf[n] for n in w), default=1)
        shade = 0 if not w else 1 + (best < .05) + (best < .005)
        ax.add_patch(plt.Rectangle((c, r), .94, .94, fc=["#f6f6f6", "#e6f0fc", "#9cc4f2", "#257de0"][shade], ec="white"))
        ink = "white" if shade == 3 else INK if w else "#aaaaaa"
        ax.text(c + .06, r + .24, e, fontsize=10, weight="bold", color=ink)
        for i, n in enumerate(w[:3]):
            ax.text(c + .06, r + .45 + .2 * i, f"{n.split('_')[1]} {k[n]:.1f}{'' if stable[n] else ' ~'}", fontsize=7.3, color=ink)
    ax.set_xlim(0, 18)
    ax.set_ylim(9.5, .8)
    ax.axis("off")
    h = [plt.Rectangle((0, 0), 1, 1, fc=c, label=l) for c, l in (("#f6f6f6", "not scanned"), ("#e6f0fc", "p above 0.05"), ("#9cc4f2", "p below 0.05"), ("#257de0", "p below 0.005"))]
    ax.legend(handles=h, loc="upper center", ncol=4, frameon=False, bbox_to_anchor=(.5, .02))
    title(fig, "Best frequency of every scanned element", "Each entry: charge stage and k. ~ marks a peak that moves with the binning. Shade: smallest p of the element, before correction for 94 spectra.", .9)
    save(fig, "fig3_periodic_table")

    # 4 hole symmetry
    fig, ax = plt.subplots(figsize=(8.6, 5.2))
    for m in range(6):
        for side, c, off in ((m, BLUE, -.14), (10 - m, ORANGE, .14)):
            if m == 5 and side == 5 and c == ORANGE:
                continue
            for n in (n for n in D if X[n]["n_d"] == side):
                ax.plot([m + off] * 2, ci[n], color=c, lw=2, alpha=.4)
                ax.plot(m + off, k[n], "o", color=c if stable[n] else "white", mec=c, mew=1.3, ms=7.5)
    ax.set_xticks(range(6), [f"d{m} and d{10 - m}" if m < 5 else "d5" for m in range(6)])
    ax.set_ylabel("Best frequency k")
    ax.grid(axis="y", color=GRID, lw=.7)
    h = [plt.Line2D([], [], marker="o", lw=0, color=c, label=l) for c, l in ((BLUE, "up to half full (electrons)"), (ORANGE, "more than half full (holes)"))]
    ax.legend(handles=h, loc="upper center", ncol=2, frameon=False, bbox_to_anchor=(.5, -.09))
    r = next(r for r in laws["linear"] if r["set"] == "d-block" and r["property"] == "hole_symmetry")
    title(fig, "Do n electrons and n holes give the same frequency?", f"Filled: stable peak. If they did, the two colours would match in each column. No sign of that (p = {r['p_config']:.2f}).", .93)
    save(fig, "fig4_hole_symmetry")

    # 5 isoelectronic
    seq = {}
    for n in k:
        seq.setdefault(X[n]["electrons"], []).append(n)
    seq = [(e, sorted(v, key=lambda n: X[n]["Z"])) for e, v in sorted(seq.items()) if len(v) > 1]
    fig, ax = plt.subplots(figsize=(9.6, 8.4))
    for i, (e, v) in enumerate(seq[::-1]):
        q = [k[n] / k[v[0]] for n in v]
        ax.plot([min(q), max(q)], [i, i], color=GRID, lw=3, zorder=1)
        for n, a in zip(v, q):
            c, _, m = CH[X[n]["charge"]]
            ax.plot(a, i, m, color=c if stable[n] else "white", mec=c, mew=1.3, ms=8, zorder=3)
        ax.text(9.4, i, ", ".join(map(nice, v)), fontsize=8.5, color=MUTED, va="center")
    for a, l in ((.5, "1:2"), (2 / 3, "2:3"), (1, "1:1"), (1.5, "3:2"), (2, "2:1"), (3, "3:1")):
        ax.axvline(a, color=VIOLET, lw=.9, ls=(0, (4, 3)), zorder=0)
        ax.text(a, len(seq) - .3, l, ha="center", fontsize=8.5, color=INK)
    ax.set_xscale("log")
    ax.set_xlim(.015, 8.5)
    ax.set_xticks([.02, .05, .1, .2, .5, 1, 2, 5], ["0.02", "0.05", "0.1", "0.2", "0.5", "1", "2", "5"])
    ax.minorticks_off()
    ax.set_yticks(range(len(seq)), [f"{e} electrons" for e, _ in seq[::-1]], color=INK, fontsize=9)
    ax.set_xlabel("Frequency relative to the lightest member")
    charge_legend(ax, loc="upper center", ncol=4, bbox_to_anchor=(.5, -.08))
    title(fig, "Are frequencies in harmonic ratio when the electron count is the same?", f"Dashed: simple ratios. Filled: stable peak. Pairs lie no closer to these ratios than shuffled spectra do (p = {J('ranks.json')['isoelectronic_ratios']['all 94']['p']:.2f}).", .91)
    save(fig, "fig5_isoelectronic")

    # 6 harmonic map
    H = {h["set"]: h for h in laws["harmonic"]}
    fig, axs = plt.subplots(1, 2, figsize=(12, 5))
    for ax, s, q in ((axs[0], "d-block", T[T.d_row > 0]), (axs[1], "all", T)):
        b = H[s]["best"]
        h, k0 = harmonic_laws(q)[b], H[s]["laws"][b]["k0"]
        for n, x in zip(q.index, h):
            if np.isfinite(x):
                point(ax, x, n)
        u = np.linspace(np.nanmin(h), np.nanmax(h), 50)
        ax.plot(u, np.where(k0 * u <= 80, k0 * u, np.nan), color=INK, lw=1.2, ls=(0, (4, 3)))
        ax.set_ylim(0, 82)
        ax.set_xlabel(f"h = n / j = ({b.replace(' / 1', '')})")
        ax.set_title(f"{'d-block' if s != 'all' else 'All 79'}: best of {len(H[s]['laws'])} laws, p = {H[s]['p_config']:.2f}", fontsize=10.5)
        ax.grid(axis="y", color=GRID, lw=.7)
    axs[0].set_ylabel("Best frequency k")
    charge_legend(fig, loc="lower center", ncol=4, bbox_to_anchor=(.5, -.1))
    title(fig, "Can the configuration supply n and j of the harmonic map?", "Dashed: k = k₀ n/j at the fitted k₀. n and j read from quantum numbers. The original map assigns particle masses; its use here is an added assumption.", .97)
    save(fig, "fig6_harmonic_map")

    # 7 predictions
    P = json.loads((HERE / "predictions" / "blind_targets.json").read_text())["targets"]
    ns = B["eligible"][::-1]
    fig, ax = plt.subplots(figsize=(8.8, 6.4))
    for i, n in enumerate(ns):
        s = B["targets"][n]["sigma_k"]
        ax.plot([k[n] - 2 * s, k[n] + 2 * s], [i, i], color=BLUE, lw=4, alpha=.35, solid_capstyle="butt")
        ax.plot(k[n], i, "o", color=BLUE if stable[n] else "white", mec=BLUE, mew=1.3, ms=8)
        ax.plot(P[n]["L1"], i, "D", color=ORANGE, ms=7, mec="white")
    ax.set_yticks(range(len(ns)), [nice(n) for n in ns], color=INK)
    ax.set_xlabel("Frequency k (blue bar: ±2σ)")
    ax.set_xlim(5, 84)
    ax.grid(axis="x", color=GRID, lw=.7)
    h = [plt.Line2D([], [], marker="D", lw=0, color=ORANGE, label="predicted from d electrons"), plt.Line2D([], [], marker="o", lw=0, color=BLUE, label="observed, stable"), plt.Line2D([], [], marker="o", lw=0, color="white", mec=BLUE, label="observed, moves with binning")]
    ax.legend(handles=h, loc="upper center", ncol=3, frameon=False, bbox_to_anchor=(.5, -.1))
    title(fig, "Blind test: 15 spectra not analysed before", f"Predictions were committed before the lists were downloaded. No prediction falls within 2σ (p = {B['laws']['L1']['p']:.2f}).", .92)
    save(fig, "fig7_blind_test")

    # 8 phases
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.8))
    w = [n for n in T.index if T.d_row[n] > 0]
    for ax, ref, lab in ((axs[0], "mid", "measured from 20,000 cm⁻¹"), (axs[1], "ionization", "measured from own ionization energy")):
        for n in w:
            c, _, m = CH[X[n]["charge"]]
            q = R[n]["phase"][ref]
            y = np.degrees(q["phi"])
            ax.plot([X[n]["n_d"]] * 2, [max(-180, y + np.degrees(q["ci68"][0])), min(180, y + np.degrees(q["ci68"][1]))], color=c, lw=2, alpha=.3)
            ax.plot(X[n]["n_d"], y, m, color=c if stable[n] else "white", mec=c, mew=1.3, ms=8)
        ax.set_ylim(-185, 185)
        ax.set_yticks(range(-180, 181, 90))
        ax.set_xticks(range(0, 11, 2))
        ax.set_xlabel("d electrons in the ground state")
        ax.set_title(lab, fontsize=10.5)
        ax.grid(axis="y", color=GRID, lw=.7)
    axs[0].set_ylabel("Phase (degrees, wraps at ±180)")
    charge_legend(fig, loc="lower center", ncol=4, bbox_to_anchor=(.5, -.1))
    title(fig, "Does the configuration set the phase?", f"Filled: stable peak. No common starting point aligns the d-block phases (p = {ph['origin']['d-block']['p']:.2f}).", .97)
    save(fig, "fig8_phase")

    # 9 performance
    L = {r["property"]: r for r in laws["linear"] if r["set"] == "d-block" and r["n"] == 35}
    names = {"n_d": "d electrons", "hole_symmetry": "electron-hole symmetry", "L": "orbital L", "S": "spin S", "J": "total J", "Z": "atomic number", "charge": "charge", "electrons": "electron count", "ionization_energy": "ionization energy",
             "Z_eff": "screened nuclear charge", "spin_orbit_scale": "spin-orbit scale", "lines": "number of lines", "median_ln_x": "middle of coverage", "spread_ln_x": "width of coverage"}
    q = [(names[p], r["leave_element_out"], AQUA if p in CONTROLS else BLUE) for p, r in L.items() if p in names] + [("WCT harmonic map n/j", H["d-block"]["leave_element_out"], ORANGE)]
    q.sort(key=lambda a: a[1]["score"] - a[1]["expected"])
    fig, ax = plt.subplots(figsize=(8.8, 5.8))
    ax.barh(range(len(q)), [a[1]["score"] - a[1]["expected"] for a in q], color=[a[2] for a in q], height=.62)
    for i, a in enumerate(q):
        v = a[1]["score"] - a[1]["expected"]
        ax.text(max(v, 0) + .5, i, f"p = {a[1]['p']:.2f}", va="center", fontsize=8.5, color=MUTED)
    ax.set_yticks(range(len(q)), [a[0] for a in q], color=INK)
    ax.axvline(0, color=MUTED, lw=1)
    ax.set_xlabel("Score on elements left out of the fit, minus the score of clumped noise")
    ax.margins(x=.12)
    h = [plt.Rectangle((0, 0), 1, 1, fc=c, label=l) for c, l in ((ORANGE, "WCT harmonic map"), (BLUE, "standard atomic property"), (AQUA, "catalogue coverage (control)"))]
    ax.legend(handles=h, loc="upper center", ncol=3, frameon=False, bbox_to_anchor=(.5, -.12))
    title(fig, "Which law predicts elements it has not seen?", f"35 d-block spectra. p values are not corrected for the {len(q)} laws shown; most of the gain comes from a shared frequency near 31.", .93)
    save(fig, "fig9_model_comparison")


if __name__ == "__main__":
    main()
