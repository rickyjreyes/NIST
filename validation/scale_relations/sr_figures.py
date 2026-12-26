"""Charts of this study: python sr_figures.py [name ...]. Writes figures/*.png and figures/pdf/*.pdf"""
import json
import sys

import sr_atoms as A  # sets the paths
import sr_molecules as M
from sr_atoms import KG, PC, RES, SR, V, np, pd
from pc_lists import FS

sys.path.append(str(FS))
import fs_figures as f  # noqa: E402
from fs_figures import AQUA, BLUE, INK, MUTED, ORANGE, grid, plt, title  # noqa: E402

f.base.F = SR / "figures"
save = f.save
J = lambda n: json.loads((RES / f"{n}.json").read_text())
name = lambda s: s.replace("_", " ")
unit = lambda y: y / np.nanmax(y)
mol = lambda a, b: f"{a}₂" if a == b else f"{b}{a}" if b in "HD" and a in ("F", "Cl", "Br", "I") else f"{a}{b}"


def table():
    return pd.read_csv(SR / "molecules.csv", keep_default_na=False).astype({c: float for c in ("ratio", "ratio_calculated", "k", "k_one", "k_direct", "omega", "B")})


def governing():
    """The same molecules against their energy scale and against the ratio"""
    D, z = table(), np.load(SR / "molecules.npz")
    C = z["curves"].astype(float)
    C = C / np.nanmax(C, 1, keepdims=True)
    fig, axs = plt.subplots(1, 2, figsize=(12.4, 5.2), gridspec_kw=dict(wspace=.12), sharey=True)
    K = np.linspace(4, 60, 700)
    for ax, x, t in ((axs[0], D.omega.to_numpy(), "ordered by the energy scale ω"), (axs[1], D.ratio.to_numpy(), "ordered by the ratio ω/B")):
        o = np.argsort(x)
        I = np.array([np.interp(K, KG, C[i], left=np.nan) for i in o]).T
        ax.imshow(np.clip(I, 0, 1), origin="lower", aspect="auto", extent=(0, len(D), K[0], K[-1]), cmap="Blues", vmin=0, vmax=1, interpolation="nearest")
        p = np.unique(np.linspace(0, len(D) - 1, 6).astype(int))
        ax.set_xticks(p + .5, [f"{x[o][i]:,.0f}" for i in p])
        ax.set_xlabel(("ω, cm⁻¹" if ax is axs[0] else "ω/B") + f"   ({len(D)} molecules, one column each)")
        ax.set_title(t, loc="left", fontsize=11)
    axs[0].set_ylabel("k")
    title(fig, "The ratio ω/B orders the recurrence scales, the size of the energies does not", "Curves from measured constants. Dark: strong recurrence at this k. Same molecules in both panels, only their order differs.", 1.02)
    save(fig, "fig1_governing")


def transport():
    """Atoms: what predicts the curve of the next ion"""
    a, p, q = J("atoms"), J("peaks"), J("fair")
    fig, axs = plt.subplots(1, 3, figsize=(12.6, 4.1), gridspec_kw=dict(wspace=.42, width_ratios=(1.1, 1, 1)))
    ax = axs[0]
    n = ["small", "medium", "large"]
    for c, col, t, dx in (("match_copy", ORANGE, "unchanged", -.2), ("match_transport", BLUE, "groups moved", .2)):
        y = [a[f"{s} change of the ratios"][c] for s in n]
        ax.bar(np.arange(3) + dx, y, .37, color=col, label=t)
        for i, v in enumerate(y):
            ax.text(i + dx, v + .012, f"{v:.2f}", ha="center", fontsize=9)
    ax.set_xticks(range(3), [f"{s}\n({a[f'{s} change of the ratios']['change']:.2f})" for s in n])
    ax.set_xlabel("change of the energy ratios from ion to ion")
    ax.set_ylabel("match with the measured curve")
    ax.set_ylim(0, .85)
    ax.legend(frameon=False, fontsize=9.5, loc="upper right")
    ax.set_title("Whole curves", loc="left", fontsize=10.5)
    ax = axs[1]
    d = p["calculated"]
    v = [("predicted\nplace", d["height_followed"], BLUE), ("old place", d["height_same_k"], ORANGE), ("mirrored\nplace", d["height_mirror"], MUTED)]
    ax.bar(range(3), [x[1] for x in v], .55, color=[x[2] for x in v])
    for i, x in enumerate(v):
        ax.text(i, x[1] + .008, f"{x[1]:.2f}", ha="center", fontsize=9.5)
    ax.set_xticks(range(3), [x[0] for x in v])
    ax.set_ylim(0, .6)
    ax.set_ylabel("height of the next ion's curve")
    ax.set_title("One peak followed", loc="left", fontsize=10.5)
    ax = axs[2]
    P = pd.read_csv(SR / "pairs.csv")
    P = P[(P.s_calculated > 0) & (P.s_calculated.between(.6, 1.6))]
    ax.plot([.75, 1.33], [.75, 1.33], color=INK, lw=1.2, ls=(0, (4, 3)))
    ax.scatter(P.s_calculated, P.s_curve, s=20, color=BLUE, alpha=.45, lw=0)
    ax.set_xlim(.6, 1.6)
    ax.set_ylim(.72, 1.36)
    ax.set_xlabel("one stretch factor, calculated")
    ax.set_ylabel("best stretch of the measured curve")
    ax.set_title(f"One factor for all: fails (r = {a['calculated']['correlation']:.2f})", loc="left", fontsize=10.5)
    for ax in axs:
        grid(ax)
    title(fig, "Atoms: the relation predicts how a recurrence changes, but not as one factor for the whole curve", f"{a['pairs']} pairs of ions with equal numbers of electrons. Changes of the group energies from Hartree–Fock theory, nothing fitted.", 1.05)
    save(fig, "fig2_atoms")


def endpoints():
    """All frozen tests on molecules"""
    e = J("molecules")["endpoints"]
    rows = [("M1  deuteride from the hydride\nand the masses, curve", "M1 isotope curve", "match", "match_same", "hydride unchanged"), ("M2  the same, k within 3%", "M2 isotope k within 3%", "share", "share_same", "hydride unchanged"),
            ("M3  from first principles, curve", "M3 direct curve", "value", "chance", "exchanged"), ("M4  from first principles,\nk within 3%", "M4 direct k within 3%", "value", "chance", "exchanged"),
            ("M5  from ω/B alone, curve", "M5 one number, curve", "value", "chance", "exchanged"), ("M6  from ω/B alone, k within 3%", "M6 one number, k within 3%", "value", "chance", "exchanged"),
            ("M7  molecule with nearest ω/B,\ncurve", "M7 nearest in omega/B against nearest in omega", "match_ratio", "match_scale", "nearest in energy"), ("M8  neighbour moved, curve", "M8 neighbour against direct", "match", "match_direct", "first principles")]
    fig, ax = plt.subplots(figsize=(10.6, 5.4))
    y = np.arange(len(rows))[::-1]
    for i, (t, k, a, b, c) in zip(y, rows):
        u, v, p = e[k][a], e[k][b], e[k]["p_corrected"]
        ax.plot([v, u], [i, i], color="#c9ced6", lw=3, zorder=1)
        ax.plot(v, i, "o", ms=10, color=ORANGE, mec="white", mew=1.5, zorder=2)
        ax.plot(u, i, "o", ms=11, color=BLUE, mec="white", mew=1.5, zorder=3)
        ax.text(1.04, i, f"{u:.2f} against {v:.2f} ({c}),  " + (f"p = {p:.1g}" if p < .05 else f"p = {p:.2f}: failed"), va="center", fontsize=9.5)
    ax.set_yticks(y, [r[0] for r in rows])
    ax.set_xlim(0, 1)
    ax.set_xlabel("match of curves, or share of molecules")
    ax.plot([], [], "o", ms=10, color=BLUE, label="prediction")
    ax.plot([], [], "o", ms=10, color=ORANGE, label="comparison")
    ax.legend(frameon=False, ncol=2, loc="lower left", bbox_to_anchor=(0, 1.0), fontsize=9.5)
    grid(ax)
    title(fig, "Molecules: frozen predictions and what they were compared with", f"{J('molecules')['molecules']} molecules, {J('molecules')['isotope_pairs']} pairs of hydride and deuteride. p corrected for eight tests.", 1.06)
    save(fig, "fig3_molecules")


def examples():
    """One dilation-breaking pair and one of equal ratio at different energy"""
    D, z, I = table(), np.load(SR / "molecules.npz"), pd.read_csv(SR / "isotopes.csv")
    C, key = z["curves"].astype(float), list(z["molecule"])
    fig, axs = plt.subplots(1, 2, figsize=(12.6, 4.2), gridspec_kw=dict(wspace=.2))
    ax = axs[0]
    g = I.sort_values("match_same").iloc[len(I) // 2]
    h, d = g.hydride, "D-H" if g.hydride == "H-H" else g.hydride[:-1] + "D"
    i, j = key.index(h), key.index(d)
    c = M.scan(M.levels(*M.isotope(D.loc[i, M.C5].to_numpy(float), tuple(h.split("-")), tuple(d.split("-")))))[1]
    ax.plot(KG, unit(C[i]), color=ORANGE, lw=1.6, label=f"{mol(*h.split('-'))}, measured")
    ax.plot(KG, unit(C[j]), color=INK, lw=2.4, label=f"{mol(*d.split('-'))}, measured")
    ax.plot(KG, unit(c.astype(float)), color=BLUE, lw=1.6, ls=(0, (3, 2)), label=f"{mol(*d.split('-'))}, from {mol(*h.split('-'))} and the masses")
    ax.set_title("Same bond, other mass: ω/B changes, k changes", loc="left", fontsize=10.5)
    ax = axs[1]
    fam = ["-".join("H" if q == "D" else q for q in s) for s in zip(D.a, D.b)]
    x, w = np.log(D.ratio.to_numpy()), np.log(D.omega.to_numpy())
    best = max(((abs(w[a] - w[b]), a, b) for a in range(len(D)) for b in range(a) if fam[a] != fam[b] and abs(x[a] - x[b]) < .02), default=None)
    _, a, b = best
    a, b = (a, b) if w[a] > w[b] else (b, a)
    for q, col, lw in ((a, INK, 2.4), (b, BLUE, 1.6)):
        ax.plot(KG, unit(C[q]), color=col, lw=lw, label=f"{mol(D.a[q], D.b[q])}: ω = {D.omega[q]:,.0f} cm⁻¹, ω/B = {D.ratio[q]:,.0f}")
    ax.set_title(f"Energies differ by a factor {np.exp(abs(w[a] - w[b])):.1f}, ratio equal", loc="left", fontsize=10.5)
    for ax in axs:
        ax.set_xlim(3, 60)
        ax.set_ylim(-.05, 1.45)
        ax.set_xlabel("k")
        ax.set_ylabel("strength of the recurrence")
        ax.legend(frameon=False, fontsize=9.5, loc="upper right")
        grid(ax)
    title(fig, "What moves a recurrence and what does not", "Left: the pair in the middle of the ten when ordered by the size of the change. Right: the pair with the largest difference in energy among those with ω/B equal to 2%.", 1.05)
    save(fig, "fig4_examples")


if __name__ == "__main__":
    todo = sys.argv[1:] or ["governing", "transport", "endpoints", "examples"]
    for t in todo:
        globals()[t]()
