"""Charts of this study: python pc_figures.py [name ...]. Run after all analyses. Writes figures/*.png and figures/pdf/*.pdf."""
import json
import sys

from pc_closure import moments, scans
from pc_groups import conf, group_curve, pair_rule
from pc_lists import FS, PC, np, pd
from pc_measure import CACHE, KG, kmin

sys.path.append(str(FS))
import fs_figures as f  # noqa: E402
from fs_figures import AQUA, BLUE, BLUES, GRID, INK, MUTED, ORANGE, SOFT, VIOLET, cell, grid, line, plt, title  # noqa: E402

f.base.F = PC / "figures"
save = f.save
J = lambda n: json.loads((PC / "results" / f"{n}.json").read_text())
name = lambda s: s.replace("_", " ")


def short(group):
    """4s-4p for 3d6.4s1>3d6.4p1"""
    x, y = ({s[:2]: s[2] for s in conf(c)} for c in group.split(">"))
    d = {s: y.get(s, 0) - x.get(s, 0) for s in {*x, *y}}
    lo, hi = min(d, key=d.get), max(d, key=d.get)
    return "–".join(f"{n}{'spdfghik'[l]}" for n, l in (lo, hi))


def relation():
    """Two groups give the relation of the manuscript; many groups add up"""
    T, D = scans()
    A = pd.read_csv(PC / "groups.csv.gz")
    T = T.reset_index().set_index("spectrum")
    fig, axs = plt.subplots(3, 2, figsize=(12.4, 8.4), gridspec_kw=dict(hspace=.5, wspace=.28, width_ratios=(1, 1.45)))
    for (ax, bx), n in zip(axs, ("Mo_XVI", "Pt_VI", "Fe_II")):
        d = A[A.spectrum == n].reset_index(drop=True)
        m, s, w = moments(d, "ln_measured")
        k, order, q, a, b, _ = pair_rule(m, s, w, T.R[n])
        x = np.linspace(m[np.argsort(-w)[:12]].min() - .5, m[np.argsort(-w)[:12]].max() + .5, 900)
        g = w[:, None] * np.exp(-(x - m[:, None]) ** 2 / 2 / np.maximum(s, .01)[:, None] ** 2) / np.maximum(s, .01)[:, None]
        ax.fill_between(np.exp(x) / 1e3, g.sum(0), color=SOFT, lw=0)
        for i, c in ((a, BLUE), (b, ORANGE)):
            ax.fill_between(np.exp(x) / 1e3, g[i], color=c, lw=0, alpha=.85)
        ax.set_xscale("log")
        ax.set_yticks([])
        ax.set_xlabel("photon energy, 1000 cm⁻¹")
        t = [v for v in (2, 5, 10, 20, 50, 100, 200, 500) if np.exp(x[0]) / 1e3 < v < np.exp(x[-1]) / 1e3]
        ax.set_xticks(t, [str(v) for v in t])
        ax.minorticks_off()
        names = [short(z) for z in d.array[np.isfinite(d.ln_measured)]]
        ax.set_title(f"{name(n)}: {len(m)} groups, {(w[a] + w[b]) / w.sum():.0%} of the lines in two of them", fontsize=10.5, loc="left")
        top = g[[a, b]].max()
        for i, c in ((a, BLUE), (b, ORANGE)):
            ax.annotate(names[i], (np.exp(m[i]) / 1e3, g[i].max()), xytext=(0, 3), textcoords="offset points", ha="center", fontsize=9.5, weight="bold")
        ax.set_ylim(0, max(g.sum(0).max(), top) * 1.18)
        y = D[int(T["index"][n])]
        bx.plot(KG, y / np.nanmax(y), color=INK, lw=1.7)
        c = np.where(KG >= kmin(T.R[n]), group_curve(m, s, w), np.nan)
        bx.plot(KG, c / np.nanmax(c), color=AQUA, lw=2)
        for i in range(1, 9):
            v = 2 * np.pi * i / q
            if kmin(T.R[n]) <= v <= 80:
                bx.axvline(v, color=VIOLET, lw=2.4 if i == order else 1, ls="-" if i == order else (0, (4, 3)), zorder=0)
                bx.text(v, 1.05, f"n={i}", fontsize=8.5, ha="center", color=INK if i == order else MUTED)
        bx.set_xlim(0, 80)
        bx.set_ylim(0, 1.03)
        bx.set_yticks([0, .5, 1])
        bx.set_ylabel("D(k), highest = 1")
        grid(bx)
        if n == "Fe_II":
            bx.set_xlabel("frequency k")
    axs[0, 1].legend(handles=[line(INK, "measured spectrum"), line(AQUA, "all groups together", lw=2), line(VIOLET, "one ratio: k = 2πn / ln(E₂/E₁), rule's choice of n solid")], frameon=False, fontsize=9, loc="lower right", bbox_to_anchor=(1.01, 1.16), ncols=3)
    title(fig, "One ratio and one integer: a hit, a near miss and a miss", "Left: groups of lines, drawn with measured centres and widths; blue and orange are the pair chosen by the rule. Right: scan of the spectrum.")
    save(fig, "fig1_relation")


RULE = {"pair rule, k within 3%": "one ratio, one integer", "group rule, k within 3%": "all groups together"}
ENERGY = (("measured", "measured group energies (no prediction)"), ("Hartree-Fock with neighbour", "Hartree–Fock, neighbour-corrected"), ("Hartree-Fock", "Hartree–Fock"), ("Slater's rules", "Slater's rules"), ("size of the orbit", "size of the orbit"), ("hydrogen formula", "hydrogen formula"))


def rates():
    R = J("closure")["rules"]
    fig, axs = plt.subplots(1, 3, figsize=(13, 4.2), sharey=True, gridspec_kw=dict(wspace=.1))
    for ax, (key, t, top) in zip(axs, (("pair rule, k within 3%", "One ratio, one integer:\nk within 3%", .299), ("group rule, k within 3%", "All groups together:\nk within 3%", .299), ("group rule, curve", "All groups together:\ncorrelation of the whole curve", .56))):
        for i, (e, lab) in enumerate(ENERGY):
            v = R[e][key]
            y = -i
            ax.plot([v["chance"], v["value"]], [y, y], color=SOFT, lw=3, solid_capstyle="round", zorder=1)
            ax.plot(v["chance"], y, "o", ms=8, mfc="white", mec=MUTED, mew=1.6, zorder=2)
            ax.plot(v["value"], y, "o", ms=10, color=BLUE if v["p"] < .001 else ORANGE, mec="white", zorder=3)
            ax.text(v["value"] + top * .035, y, f"{v['value']:.2f}" if "curve" in key else f"{v['value']:.1%}", fontsize=9.5, va="center")
        ax.set_xlim(0, top)
        ax.set_xticks(np.arange(0, top, .1))
        if "curve" not in key:
            ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda x, _: f"{x:.0%}"))
        ax.set_title(t, fontsize=10.5, loc="left")
        grid(ax, "x")
        ax.set_yticks([-i for i in range(len(ENERGY))], [lab for _, lab in ENERGY])
        ax.set_ylim(-len(ENERGY) + .4, .6)
        ax.tick_params(axis="y", length=0)
    fig.legend(handles=[line(BLUE, "own groups, p < 0.001", marker="o", ls="", ms=9), line(ORANGE, "own groups, p ≥ 0.001", marker="o", ls="", ms=9), plt.Line2D([], [], marker="o", ls="", ms=8, mfc="white", mec=MUTED, mew=1.6, label="groups of another ion")], frameon=False, fontsize=9.5, ncols=3, loc="upper left", bbox_to_anchor=(.12, .0))
    title(fig, "A single ratio is not enough, even with measured energies", f"{J('closure')['lists']} spectra with named groups, all examined before. Chance: groups of an ion from another isoelectronic sequence, same rule.")
    save(fig, "fig2_rates")


def periodic():
    import matplotlib.colors as mc
    T = pd.read_csv(PC / "ions.csv")
    E = pd.read_csv(PC / "elements.csv", keep_default_na=False)
    fig, axs = plt.subplots(3, 1, figsize=(11.5, 17), gridspec_kw=dict(hspace=.06))
    G = T.groupby("element")
    spec = (("Median frequency k of all ions of the element", G.k.median(), 15, 70, "{:.0f}"), ("Share of its spectra with a frequency that does not depend on the binning", G.steady.mean(), 0, 1, "{:.0%}"), ("Mean correlation of the calculated with the measured curve (all groups, corrected energies)", G.curve_calculated.mean(), 0, .9, "{:.2f}"))
    for ax, (t, v, lo, hi, fmt) in zip(axs, spec):
        n = mc.Normalize(lo, hi)
        for z, e, c_ in zip(E.Z, E.element, E.scanned):
            r, c = cell(int(z))
            x = v.get(e, np.nan)
            ok = np.isfinite(x)
            ink = "white" if ok and n(x) > .5 else INK
            ax.add_patch(plt.Rectangle((c, -r), .94, .94, fc=BLUES(np.clip(n(x), 0, 1)) if ok else "white", ec=GRID, lw=.8))
            ax.text(c + .47, -r + .68, e, ha="center", va="center", fontsize=9.5, color=ink, weight="bold")
            ax.text(c + .47, -r + .43, f"{c_} list{'s' * (int(c_) != 1)}" if int(c_) else "", ha="center", va="center", fontsize=6.5, color=ink)
            ax.text(c + .47, -r + .18, fmt.format(x) if ok else "–", ha="center", va="center", fontsize=8, color=ink)
        ax.set_xlim(.9, 19.1)
        ax.set_ylim(-9.4, .1)
        ax.set_aspect("equal")
        ax.axis("off")
        ax.set_title(t, fontsize=11.5, loc="left")
    title(fig, "Every element with a usable spectrum", f"{len(T)} spectra of {T.element.nunique()} elements. Darker: larger. Small print: number of scanned lists; – : none, or no named groups.")
    save(fig, "fig3_periodic")


def sequences():
    T = pd.read_csv(PC / "ions.csv")
    S = [e for e in T.groupby("electrons").size().sort_values(ascending=False).index if e not in (0,)][:9]
    S = sorted(S)
    fig, axs = plt.subplots(3, 3, figsize=(12.4, 9), sharey=True, gridspec_kw=dict(hspace=.42, wspace=.08))
    el = {1: "hydrogen", 2: "helium", 3: "lithium", 4: "beryllium", 5: "boron", 6: "carbon", 7: "nitrogen", 8: "oxygen", 9: "fluorine", 10: "neon", 11: "sodium", 12: "magnesium", 13: "aluminium", 14: "silicon", 15: "phosphorus", 16: "sulfur", 17: "chlorine", 18: "argon", 19: "potassium", 20: "calcium", 28: "nickel", 29: "copper", 30: "zinc"}
    for ax, e in zip(axs.flat, S):
        d = T[T.electrons == e].sort_values("Z")
        ax.plot(d.Z, d.k_groups_calculated, "_", color=AQUA, ms=9, mew=2.2, zorder=3)
        for s, fc in ((False, "white"), (True, BLUE)):
            q = d[d.steady == s]
            ax.plot(q.Z, q.k, "o", ms=6.5, mfc=fc, mec=BLUE, mew=1.4)
        ax.set_ylim(0, 84)
        ax.set_title(f"{el.get(e, e)} sequence, {e} electron{'s' * (e > 1)}", fontsize=10.5, loc="left")
        grid(ax)
    for ax in axs[:, 0]:
        ax.set_ylabel("frequency k")
    for ax in axs[-1]:
        ax.set_xlabel("atomic number Z")
    fig.legend(handles=[line(BLUE, "measured, steady", marker="o", ls="", ms=7), plt.Line2D([], [], marker="o", ls="", ms=7, mfc="white", mec=BLUE, mew=1.4, label="measured, depends on the binning"), line(AQUA, "calculated from all groups", marker="_", ls="", ms=9, mew=2.2)], frameon=False, fontsize=9.5, ncols=3, loc="upper left", bbox_to_anchor=(.12, .06))
    title(fig, "Isoelectronic sequences: level stretches, broken by jumps between competing peaks", "The nine sequences with most scanned spectra. Level stretches are clearest with one, two and three electrons.")
    save(fig, "fig4_sequences")


def matrices():
    from pc_pairs import similarities
    T, _ = scans()
    Q = dict(np.load(CACHE / "structures.npz"))
    from agreement import matrix
    o = np.lexsort((T.charge, T.electrons))
    S = similarities(Q)
    R = J("pairs")
    M = matrix(Q["curve"], Q["curve"])
    fig, axs = plt.subplots(1, 3, figsize=(14.6, 5.2), gridspec_kw=dict(wspace=.16))
    for ax, (t, m) in zip(axs, (("Curves on the same frequency axis", M), ("Curves rescaled to their own fundamental,\nfundamental left out", S["scaled curve"]), ("Harmonics 2 to 4: size and phase", S["harmonics"]))):
        im = ax.imshow(np.nan_to_num(m[np.ix_(o, o)]), cmap=f.base.plt.matplotlib.colors.LinearSegmentedColormap.from_list("d", ["#c2571c", "#f6f4f1", "#1c5cab"]), vmin=-1, vmax=1, interpolation="antialiased")
        e = T.electrons.to_numpy()[o]
        at = [int(np.searchsorted(e, v)) for v in (1, 5, 10, 20, 30, 50, 80)]
        ax.set_xticks(at, ["1", "5", "10", "20", "30", "50", "80"])
        ax.set_yticks(at, ["1", "5", "10", "20", "30", "50", "80"])
        ax.set_title(t, fontsize=10.5, loc="left")
        ax.set_xlabel("spectra in order of electron number")
        for s in ax.spines.values():
            s.set_visible(False)
    axs[0].set_ylabel("electron number")
    c = fig.colorbar(im, ax=axs, shrink=.75, pad=.015)
    c.set_label("similarity")
    c.outline.set_visible(False)
    title(fig, f"All {R['pairs']:,} pairs of spectra", "Blocks along the diagonal are isoelectronic sequences. The large block in the harmonics: ions with three electrons, whose lists hold a few sharp groups.")
    save(fig, "fig5_pairs")


def overlays():
    """Densities against cycles of the own wave, fundamental removed"""
    F = pd.read_csv(PC / "families.csv")
    col = "family, scaled density"
    n = F[col].value_counts()
    top = n.index[:4]
    e = F.electrons[F[col].isin(top)]
    li, tot = int((e == 3).sum()), len(e)
    fig, axs = plt.subplots(2, 2, figsize=(12.4, 7), gridspec_kw=dict(hspace=.42, wspace=.14))
    for ax, c in zip(axs.flat, top):
        d = F[F[col] == c]
        P, first = [], None
        for s in d.spectrum:
            z = np.load(CACHE / f"{s}.npz")["profile"]
            z = z / np.sqrt((z ** 2).sum())
            if first is None:
                first = np.zeros(4096)
                first[1024:1024 + min(len(z), 2048)] = z[:2048]
                P.append(first)
                continue
            mean = np.mean(P, 0)
            x = np.array([(mean[i:i + min(len(z), 2048)] * z[:2048]).sum() for i in range(0, 2048, 16)])
            q = np.zeros(4096)
            i = int(x.argmax()) * 16
            q[i:i + min(len(z), 2048)] = z[:2048]
            P.append(q)
        P = np.array(P)
        m = P.mean(0)
        on = np.flatnonzero((np.abs(P) > 0).mean(0) > .3)
        a, b = on[0], min(on[-1], on[0] + 16 * 10)
        u = np.arange(4096) / 16
        for p in P[:14]:
            ax.plot(u[a:b] - u[a], p[a:b], color=SOFT, lw=.8)
        ax.plot(u[a:b] - u[a], m[a:b], color=BLUE, lw=2.2)
        ax.set_title(f"{len(d)} spectra: " + ", ".join(name(s) for s in d.spectrum[:6]) + ("…" if len(d) > 6 else ""), fontsize=9.5, loc="left")
        ax.set_yticks([])
        grid(ax, "x")
    for ax in axs[-1]:
        ax.set_xlabel("cycles of the own wave")
    fig.legend(handles=[line(SOFT, "single spectra (at most 14 drawn)"), line(BLUE, "mean of the whole family", lw=2.2)], frameon=False, fontsize=9.5, ncols=2, loc="upper left", bbox_to_anchor=(.12, .05))
    title(fig, "The largest families share a few spikes, not a common wave", f"{li} of these {tot} lists belong to ions with three electrons. Line density without its background and its fundamental, on the scale of the own wave.")
    save(fig, "fig6_overlays")


def harmonics():
    S = pd.read_csv(PC / "spectra.csv")
    N = [dict(np.load(p)) for p in sorted(CACHE.glob("null_cox_*.npz"))]
    H = np.concatenate([n["harmonics"] for n in N])
    fig, axs = plt.subplots(2, 3, figsize=(12.4, 6.4), gridspec_kw=dict(hspace=.5, wspace=.2))
    for i, m in enumerate((2, 3, 4)):
        for ax, v, h, bins, lab in ((axs[0, i], S[f"r{m}"], np.abs(H[:, i]), np.linspace(0, 1.6, 33), f"amplitude of harmonic {m} / fundamental"), (axs[1, i], S[f"psi{m}"], np.angle(H[:, i]), np.linspace(-np.pi, np.pi, 25), f"phase ψ{m} = φ{m} − {m}φ1")):
            ax.hist(np.clip(v, bins[0], bins[-1]), bins, density=True, color=SOFT)
            y, e = np.histogram(np.clip(h, bins[0], bins[-1]), bins, density=True)
            ax.stairs(y, e, color=ORANGE, lw=2)
            ax.set_yticks([])
            ax.set_xlabel(lab)
        axs[1, i].set_xticks([-np.pi, 0, np.pi], ["−π", "0", "π"])
    fig.legend(handles=[plt.Rectangle((0, 0), 1, 1, fc=SOFT, label=f"{len(S)} spectra"), line(ORANGE, f"clumped lines without a wave, {len(N)} catalogues", lw=2)], frameon=False, fontsize=9.5, ncols=2, loc="upper left", bbox_to_anchor=(.12, .02))
    title(fig, "Harmonics: the spectra do not share one form", "Top: relative amplitudes. Bottom: phases that do not depend on the energy scale.")
    save(fig, "fig7_harmonics")


def complete():
    C = pd.read_csv(PC / "complete.csv")
    S = pd.read_csv(PC / "spectra.csv").set_index("spectrum").steady
    C = C[C.spectrum.map(S)]
    fig, axs = plt.subplots(1, 3, figsize=(13, 4.6), sharey=True, gridspec_kw=dict(wspace=.08))
    for ax, (t, lab) in zip(axs, (("half", "a random half of the lines"), ("stronger", "the stronger half of the lines"), ("all allowed", "all lines that the levels allow"))):
        d = C[np.isfinite(C[f"k {t}"])]
        h = np.abs(np.log(d[f"k {t}"] / d.k)) < .03
        ax.plot([0, 80], [0, 80], color=MUTED, lw=1, ls=(0, (4, 3)))
        ax.plot(d.k[~h], d[f"k {t}"][~h], "o", ms=5, mfc="white", mec=ORANGE, mew=1.2)
        ax.plot(d.k[h], d[f"k {t}"][h], "o", ms=5.5, color=BLUE, mec="white", mew=.6)
        ax.set_title(f"{lab}\n{h.mean():.0%} of {len(d)} keep their frequency", fontsize=10.5, loc="left")
        ax.set_xlabel("k of the NIST list")
        ax.set_xlim(0, 82)
        ax.set_ylim(0, 82)
        q = d[d.spectrum == "Fe_II"]
        if len(q):
            ax.annotate("Fe II", (q.k.iloc[0], q[f"k {t}"].iloc[0]), xytext=(7, -11), textcoords="offset points", fontsize=9.5, weight="bold")
        grid(ax, "both")
    axs[0].set_ylabel("k of the changed list")
    fig.legend(handles=[line(BLUE, "same k within 3%", marker="o", ls="", ms=7), plt.Line2D([], [], marker="o", ls="", ms=6, mfc="white", mec=ORANGE, mew=1.3, label="another k")], frameon=False, fontsize=9.5, ncols=2, loc="upper left", bbox_to_anchor=(.12, .0))
    title(fig, "Which lines are listed decides the frequency", "Spectra whose frequency does not depend on the binning.")
    save(fig, "fig8_catalogue")


def blind():
    B, T = J("blind"), pd.read_csv(PC / "levels" / "blind.csv")
    T = T[T["calculated levels too"].astype(str) == "False"]
    o = B["measured levels"]
    fig, axs = plt.subplots(1, 2, figsize=(12.6, 5.4), gridspec_kw=dict(wspace=.78, width_ratios=(1.1, 1)))
    ax = axs[0]
    c = "k, lines mixed"
    h = np.abs(np.log(T[c] / T.k)) < .03
    ax.plot([0, 80], [0, 80], color=MUTED, lw=1, ls=(0, (4, 3)))
    ax.plot(T[c][~h], T.k[~h], "o", ms=6, mfc="white", mec=ORANGE, mew=1.3)
    ax.plot(T[c][h], T.k[h], "o", ms=6.5, color=BLUE, mec="white", mew=.6)
    ax.set_xlim(0, 82)
    ax.set_ylim(0, 82)
    ax.set_xlabel("k predicted before the energies were read")
    ax.set_ylabel("k measured")
    ax.set_title(f"{h.sum()} of {len(T)} ions within 3% (blue)", fontsize=10.5, loc="left")
    grid(ax, "both")
    ax = axs[1]
    R = (("lines mixed", "all calculated lines"), ("lines single", "the same, configurations unmixed"), ("groups mixed", "all groups, closed form"), ("pairs mixed", "one ratio, one integer"), ("copy", "copy of the nearest known ion"))
    for i, (r, lab) in enumerate(R):
        v = o[r]["k within 3%"]
        ax.plot([v["chance"], v["value"]], [-i, -i], color=SOFT, lw=3, solid_capstyle="round")
        ax.plot(v["chance"], -i, "o", ms=8, mfc="white", mec=MUTED, mew=1.6)
        ax.plot(v["value"], -i, "o", ms=10, color=AQUA if r == "copy" else BLUE, mec="white", zorder=3)
        ax.text(max(v["value"], v["chance"]) + .02, -i, f"{v['value']:.0%}", va="center", fontsize=9.5)
    ax.set_yticks([-i for i in range(len(R))], [a for _, a in R])
    ax.tick_params(axis="y", length=0)
    ax.set_ylim(-len(R) + .4, .6)
    ax.set_xlim(0, max(.4, max(o[r]["k within 3%"]["value"] for r, _ in R) + .08))
    ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda x, _: f"{x:.0%}"))
    ax.set_xlabel("ions with k within 3%")
    ax.set_title("Open circles: predictions of another sequence", fontsize=10.5, loc="left")
    grid(ax, "x")
    title(fig, "Blind test on ions whose frequency nobody had scanned", f"{o['ions']} ions of {o['sequences']} isoelectronic sequences; complete line lists from measured levels.")
    save(fig, "fig9_blind")


ALL = dict(relation=relation, rates=rates, periodic=periodic, sequences=sequences, matrices=matrices, overlays=overlays, harmonics=harmonics, complete=complete, blind=blind)
if __name__ == "__main__":
    for n in sys.argv[1:] or ALL:
        ALL[n]()
        print(n, flush=True)
