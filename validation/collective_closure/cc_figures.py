"""Charts of this study: python cc_figures.py [name ...]. Run after all analyses. Writes figures/*.png and figures/pdf/*.pdf."""
import json
import sys

import cc_blind as C
import cc_gw as W
import cc_loops as O
import cc_population as P
from cc_law import CC, KG, NEAR, PC, RES, np, pd
from pc_lists import FS

sys.path.append(str(FS))
import fs_figures as f  # noqa: E402
from fs_figures import AQUA, BLUE, INK, MUTED, ORANGE, SOFT, VIOLET, grid, plt, title  # noqa: E402

f.base.F = CC / "figures"
save = f.save
J = lambda n: json.loads((RES / f"{n}.json").read_text())
name = lambda s: s.replace("_", " ")
unit = lambda y: y / np.nanmax(y)


def shares():
    """Most lists need several groups, and the groups are not better aligned than exchanged ones"""
    D, s = pd.read_csv(CC / "shares.csv"), J("shares")
    D = D[(D.groups >= 3) & (D.unnamed < .5) & D.pair_share.notna()]
    fig, axs = plt.subplots(1, 3, figsize=(12.4, 4.1), gridspec_kw=dict(wspace=.55, width_ratios=(1.15, 1, .85)))
    ax = axs[0]
    b = np.arange(1, 12)
    for c, col, t, dx in (("half", BLUE, "half of the peak", -.2), ("nine", ORANGE, "90% of the peak", .2)):
        h = np.array([(D[c].clip(upper=11) == v).mean() for v in b])
        ax.bar(b + dx, h * 100, .36, color=col, label=t)
    ax.set_xticks(b, [str(v) for v in b[:-1]] + ["11+"], fontsize=9)
    ax.set_xlabel("number of transition groups that make")
    ax.set_ylabel("% of lists")
    ax.legend(frameon=False, fontsize=9.5)
    ax.set_title("How many groups make the peak", loc="left", fontsize=10.5)
    ax = axs[1]
    h = np.histogram(D["rank"], np.arange(0, 1.01, .1))[0] / len(D) * 100
    ax.bar(np.arange(.05, 1, .1), h, .09, color=BLUE)
    ax.axhline(10, color=INK, lw=1.4, ls=(0, (4, 3)))
    ax.text(1.0, 10.4, "chance", fontsize=9, color=INK, ha="right", weight="bold")
    ax.set_xlabel("share of exchanged versions with a higher peak")
    ax.set_ylabel("% of lists")
    ax.set_title("Peak height against exchanged centres", loc="left", fontsize=10.5)
    ax = axs[2]
    v = [("strongest pair\ngives k", s["pair_hit_same"], s["pair_hit_null"]), ("one group makes\nhalf the peak", s["one_group_makes_half"], np.nan), ("k survives loss\nof any group", s["survives_any_group"], np.nan)]
    y = np.arange(3)[::-1]
    ax.barh(y, [a[1] * 100 for a in v], .5, color=BLUE)
    for i, a in zip(y, v):
        ax.text(a[1] * 100 - 1.5 if a[1] > .3 else a[1] * 100 + 1.5, i, f"{a[1]:.0%}", va="center", ha="right" if a[1] > .3 else "left", fontsize=9.5, color="white" if a[1] > .3 else INK)
    ax.plot([v[0][2] * 100] * 2, [y[0] - .36, y[0] + .36], color=INK, lw=2)
    ax.text(v[0][2] * 100, y[0] + .42, f"exchanged {v[0][2]:.0%}", ha="center", fontsize=9)
    ax.set_yticks(y, [a[0] for a in v])
    ax.set_xlim(0, 85)
    ax.set_ylim(-.5, 2.7)
    ax.set_xlabel("% of lists")
    ax.set_title("Is one pair or one group enough?", loc="left", fontsize=10.5)
    for ax in axs:
        grid(ax)
    title(fig, "The atomic recurrence is made by several groups together", f"{s['with_groups']} NIST lists with at least three named transition groups.", 1.04)
    save(fig, "fig1_shares")


def steps():
    """Centres are not enough"""
    s, d = J("steps")["steps"], J("rule")
    n = list(s)
    lab = ["centres\nonly", "+ widths", "shape in\n2 parts", "4 parts", "8 parts", "all lines"]
    fig, axs = plt.subplots(1, 2, figsize=(12.4, 4.2), gridspec_kw=dict(wspace=.25))
    for ax, a, b, t in ((axs[0], "same_k_as_all_lines", "k_of_the_measured_list", "k within 3%, % of lists"), (axs[1], "curve_as_all_lines", "curve_of_the_measured_list", "correlation of the curves")):
        g = 100 if "k_" in a else 1
        for c, col, u in ((a, BLUE, "of the full calculation"), (b, ORANGE, "of the measured list")):
            y = [s[v][c] * g for v in n]
            ax.plot(range(6), y, color=col, lw=2, marker="o", ms=7, mec="white", mew=1.5, label=u)
            for i in (0, 1, 5):
                ax.annotate(f"{y[i]:.0f}" if g == 100 else f"{y[i]:.2f}", (i, y[i]), xytext=(0, 9 if col == BLUE else -16), textcoords="offset points", ha="center", fontsize=9)
        ax.set_xticks(range(6), lab)
        ax.set_ylim(0, 1.12 * g)
        ax.set_ylabel(t)
        grid(ax)
        ax.legend(frameon=False, fontsize=9.5, loc="upper left")
    title(fig, "What the collective law needs to know about a group", "546 ions, Hartree–Fock without fit. More detail brings the calculation closer to itself, but the measured list soon stops gaining: energy errors limit it.", 1.03)
    save(fig, "fig2_steps")


def loops():
    """One loop as the source of a list"""
    s, c = J("loops"), J("loops_clusters")
    s, c = s.get("templates", s), c.get("templates", c)
    fig, axs = plt.subplots(1, 2, figsize=(12.4, 4.6), gridspec_kw=dict(wspace=.62, width_ratios=(1.25, 1)))
    ax = axs[0]
    E = O.modes(O.KNOTS["circle"])
    t = O.template(E, "modes, even", 4.)[0]
    X = pd.read_csv(PC / "spectra.csv")
    from pc_closure import scans
    D = scans()[1].astype(float)
    D[D < 0] = np.nan  # 0.05% of the points, see cc_recheck.py
    from pc_measure import kmin
    low = np.array([kmin(r) for r in X.length])  # k starts at three cycles, so short lists have no low k
    m = np.where((low[:, None] <= KG).mean(0) > .8, np.nanmean(D / np.nanmax(D, 1, keepdims=True), 0), np.nan)
    ax.plot(KG, unit(t), color=BLUE, lw=1.8, label="one circular loop")
    ax.plot(KG, unit(m), color=ORANGE, lw=2, label=f"mean of {len(X)} measured lists")
    ax.set_xlim(5, 80)
    ax.set_ylim(0, 1.22)
    ax.set_xlabel("frequency k")
    ax.set_ylabel("power, highest = 1")
    ax.legend(frameon=False, fontsize=9.5, ncol=2, loc="upper left")
    grid(ax)
    ax = axs[1]
    n = [v for v in s if isinstance(s[v], dict) and "specific" in s[v]]
    y = np.arange(len(n))[::-1]
    for i, v in zip(y, n):
        ax.plot([s[v]["specific_null"], s[v]["specific"]], [i, i], color=SOFT, lw=3, zorder=1)
    ax.scatter([s[v]["specific_null"] for v in n], y, s=52, color=MUTED, label="null catalogues, mean", zorder=3)
    ax.scatter([s[v]["specific"] for v in n], y, s=60, color=BLUE, label="measured lists", zorder=4)
    for i, v in zip(y, n):
        ax.text(.0325, i, f"p {s[v]['specific_p']:.3f}", fontsize=8.5, va="center", color=INK)
    ax.set_yticks(y, n, fontsize=9)
    ax.set_xlim(-.016, .042)
    ax.axvline(0, color=INK, lw=1)
    ax.set_xlabel("part of the match that needs the right k axis")
    ax.legend(frameon=False, fontsize=9, loc="lower center", bbox_to_anchor=(.5, 1.0), ncol=2)
    grid(ax)
    title(fig, "The spectrum of one loop does not describe atomic lists", "The operator predicts this curve without any free number. p values are single; corrected for 27 numbers none is below 0.13.", 1.08)
    save(fig, "fig3_loops")


def masses():
    z = np.load(CC / "models.npz")
    E = pd.read_csv(W.DATA / "events.csv")
    l = np.log(E.M_chirp.to_numpy())
    M = [("frozen wave", BLUE), ("two peaks and broken power law", ORANGE), ("ladder, r = 1.9032", AQUA)]
    fig, axs = plt.subplots(1, 2, figsize=(12.4, 4.6), gridspec_kw=dict(wspace=.22))
    ax = axs[0]
    b = np.arange(np.log(4), np.log(130), .12)
    q = l[E["set"].to_numpy() != "training"]
    q = q[q > P.CUT]
    ax.hist(np.exp(q), np.exp(b), weights=np.full(len(q), 1 / len(q) / .12), color=SOFT, label="171 later events")
    ok = P.LG > P.CUT
    for t, c in M:
        p = np.interp(P.LG, P.LG, z[t])
        ax.plot(np.exp(P.LG[ok]), p[ok] / np.trapezoid(p[ok], P.LG[ok]), color=c, lw=2, label=t + (" (repeated mergers)" if "ladder" in t else ""))
    ax.set_xscale("log")
    ax.set_xlim(4, 110)
    ax.set_xticks([5, 10, 20, 50, 100], ["5", "10", "20", "50", "100"])
    ax.minorticks_off()
    ax.set_ylim(0, 1.75)
    ax.set_xlabel("chirp mass, solar masses")
    ax.set_ylabel("events per unit of ln(mass), normalised")
    ax.legend(frameon=False, fontsize=9, loc="upper left")
    grid(ax)
    ax = axs[1]
    k = np.arange(5, 40, .05)
    q = l[l > P.CUT]
    ax.plot(k, 2 * np.abs(P.power(q, None, k)), color=INK, lw=2.4, label="all events")
    for t, c in M:
        ax.plot(k, 2 * np.abs(P.power(P.LG[ok], z[t][ok], k)), color=c, lw=1.9)
    ax.set_ylim(0, .55)
    ax.legend(frameon=False, fontsize=9.5)
    ax.axvline(9.7, color=MUTED, lw=1, ls=(0, (4, 3)))
    ax.text(9.9, .53, "9.7", fontsize=9, va="top")
    ax.set_xlabel("frequency k")
    ax.set_ylabel("amplitude after the background")
    ax.set_xlim(5, 40)
    grid(ax)
    title(fig, "Black hole masses: the wave and ordinary peaks look alike", "All models were fitted to the first 173 events only.", 1.0)
    save(fig, "fig4_masses")


def ladder():
    s = J("ladder")
    r = s["r"]
    fig, axs = plt.subplots(1, 2, figsize=(12.4, 4.3), gridspec_kw=dict(wspace=.25, width_ratios=(1.25, 1)))
    ax = axs[0]
    x = np.linspace(-.3, 2.35, 1500)
    pos = s["equal_mass_positions"]
    for g, c, t in ((["1+1", "2+2", "3+3", "4+4"], BLUE, "equal partners"), (["1+2", "2+3", "3+4"], ORANGE, "neighbouring rungs")):
        for i, v in enumerate(g):
            m = np.log(pos[v])
            ax.fill_between(np.exp(x), np.exp(-(x - m) ** 2 / 2 / .06 ** 2) * (1 if c == BLUE else .7), color=c, alpha=.85, lw=0, label=t if not i else None)
            ax.text(pos[v], 1.03 if c == BLUE else .73, v, ha="center", fontsize=9.5)
    w = .5 + .5 * np.cos(s["k"] * x)
    ax.plot(np.exp(x), w, color=INK, lw=1.2, ls=(0, (4, 3)), label="wave with k = 9.76")
    ax.set_xscale("log")
    ax.set_xticks([1, 2, 4, 8], ["1", "2", "4", "8"])
    ax.minorticks_off()
    ax.set_ylim(0, 1.45)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_xlabel("chirp mass / lowest rung")
    ax.legend(frameon=False, fontsize=9, ncol=3, loc="upper center")
    ax.set_title("Mixed mergers fall into the gaps", loc="left", fontsize=10.5)
    ax = axs[1]
    c = np.linspace(0, 3, 200)
    ph = 2 * np.pi * s["phase_in_half_turns"] / 2
    for n, col, t in ((1, BLUE, "k = 9.76"), (2, ORANGE, "second harmonic, k = 19.5")):
        y = np.abs(2 + c * np.exp(1j * n * ph)) / (2 + c)
        ax.plot(c, y, color=col, lw=2)
        ax.text(2.95, y[-1] + (.04 if n == 1 else -.075), t, ha="right", fontsize=9.5)
    ax.set_xlabel("mixed mergers per equal merger")
    ax.set_ylabel("amplitude, equal mergers alone = 1")
    ax.set_ylim(0, 1.05)
    ax.set_xlim(0, 3)
    grid(ax)
    ax.set_title("They cancel the fundamental", loc="left", fontsize=10.5)
    title(fig, "Why repeated mergers do not automatically give k = 9.76", "Masses in steps of r = 1.903, the published merger-retention candidate. Schematic peaks.", 1.03)
    save(fig, "fig5_ladder")


def scores():
    m, d = J("models")["models"], J("folds")
    fig, axs = plt.subplots(1, 2, figsize=(12.4, 4.6), gridspec_kw=dict(wspace=.72))
    rows = [("frozen wave", "frozen wave, k = 9.7"), ("two peaks and broken power law", "two peaks, broken power law"), ("Gaussian mixture", "three Gaussians"), ("ladder, r = 1.9032", "ladder, r = 1.903"), ("ladder, free r", "ladder, free ratio"), ("published peaks, fitted heights", "published peaks"), ("one loop (circle)", "one WCT loop"), ("two peaks and broken power law x frozen wave", "two peaks × frozen wave"), ("Gaussian mixture x frozen wave", "three Gaussians × frozen wave")]
    ax = axs[0]
    y = np.arange(len(rows))[::-1]
    for i, (a, t) in zip(y, rows):
        v = m[a]
        col = BLUE if a == "frozen wave" else VIOLET if "x frozen" in a else AQUA if "loop" in a else ORANGE
        ax.plot([v["later_16"], v["later_84"]], [i, i], color=col, lw=2.4)
        ax.scatter([v["later"]], [i], s=62, color=col, edgecolor="white", lw=1.5, zorder=3)
        ax.text(69, i, f"{v['later']:.1f}", fontsize=9.5, va="center", ha="right")
    ax.axvline(0, color=INK, lw=1)
    ax.set_yticks(y, [t for _, t in rows], fontsize=9.5)
    ax.set_xlim(-20, 70)
    ax.set_xlabel("score on 171 later events (smooth background = 0)")
    ax.set_title("Fitted to 173, tested on 171", loc="left", fontsize=10.5)
    grid(ax)
    ax = axs[1]
    g = [("smooth density", "smooth background"), ("smooth density, best width", "smooth, best width"), ("two peaks and broken power law", "two peaks"), ("Gaussian mixture, 3", "3 Gaussians"), ("Gaussian mixture, 4", "4 Gaussians"), ("Gaussian mixture, 5", "5 Gaussians"), ("Gaussian mixture, 6", "6 Gaussians"), ("ladder, r = 1.9032", "ladder")]
    y = np.arange(len(g))[::-1]
    for i, (a, t) in zip(y, g):
        v = d[a + " x wave"]
        ax.plot([v["gain"] - v["gain_sd"], v["gain"] + v["gain_sd"]], [i, i], color=VIOLET, lw=2.4)
        ax.scatter([v["gain"]], [i], s=62, color=VIOLET, edgecolor="white", lw=1.5, zorder=3)
        ax.text(55, i, f"{v['gain']:.1f} ± {v['gain_sd']:.1f}", fontsize=9.5, va="center", ha="right")
    ax.axvline(0, color=INK, lw=1)
    ax.set_xlim(-4, 56)
    ax.set_yticks(y, [t for _, t in g], fontsize=9.5)
    ax.set_xlabel("gain when a wave is added")
    ax.set_title("Tenfold cross-validation, all 344", loc="left", fontsize=10.5)
    grid(ax)
    title(fig, "Ordinary peaks predict the later events better than the wave", "Score = twice the gain of ln likelihood. Left: bars hold 68% of resampled events. Right: ± one standard error.", 1.02)
    save(fig, "fig6_scores")


def spin():
    s = J("spin")
    r = [v for v in s["rungs"].items()]
    lab = {"rung 1": "6.2–9.2", "between, 1+2": "9.3–12.5", "rung 2": "12.7–18", "rung 3": "22.6–37.3", "above": "above 37.3"}
    fig, axs = plt.subplots(1, 2, figsize=(12.4, 4.1), gridspec_kw=dict(wspace=.25))
    x = np.arange(len(r))
    ax = axs[0]
    ax.bar(x, [v["spread"] for _, v in r], .5, color=BLUE)
    for i, (_, v) in enumerate(r):
        e = s["spread_expected"][v["compared_with"]]
        ax.plot([i - .34, i + .34], [e, e], color=ORANGE, lw=3)
        ax.text(i, v["spread"] + .006, f"{v['spread']:.2f}", ha="center", fontsize=9.5)
    ax.plot([], [], color=ORANGE, lw=3, label="expected if all were repeated mergers")
    ax.set_ylim(0, .38)
    ax.legend(frameon=False, fontsize=9.5, loc="upper left")
    ax.set_ylabel("spread of effective spin")
    ax = axs[1]
    for i, (_, v) in enumerate(r):
        ax.plot([i, i], [v["share_low"] * 100, v["share_high"] * 100], color=BLUE, lw=3)
        ax.scatter([i], [v["share"] * 100], s=70, color=BLUE, edgecolor="white", lw=1.5, zorder=3)
        ax.text(i + .1, v["share"] * 100 + 2, f"{v['share']:.0%}", fontsize=9.5)
    need = J("after")["ladder: repeated mergers"]
    for i, (n, _) in enumerate(r):
        ax.scatter([i], [need[n]["share"] * 100], marker="D", s=64, color=ORANGE, zorder=3, label=None if i else "contained in the ladder fit")
        if need[n]["share"] > .1:
            ax.text(i + .1, need[n]["share"] * 100 + 1.5, f"{need[n]['share']:.0%}", fontsize=9.5)
    ax.set_ylim(-3, 108)
    ax.legend(frameon=False, fontsize=9.5, loc="upper left")
    ax.set_ylabel("repeated mergers, % of events")
    for ax in axs:
        ax.set_xticks(x, [f"{lab[n]}\n{v['events']} events" for n, v in r], fontsize=9)
        ax.set_xlabel("chirp mass, solar masses")
        grid(ax)
    title(fig, "Spins speak against repeated mergers as the source of the heavy peak", "Black holes left by a merger spin fast. The measured spins are too small. Bars: 5% to 95%.", 1.03)
    save(fig, "fig7_spin")


def overlay():
    """Harmonics with the fundamental taken out, and folded shapes"""
    d = J("domains")
    X = pd.read_csv(PC / "spectra.csv")
    fig, axs = plt.subplots(1, 2, figsize=(12.4, 4.6), gridspec_kw=dict(wspace=.3, width_ratios=(1.15, 1)))
    u = np.linspace(-.5, .5, 400)
    ax = axs[0]
    st = X[X.steady.astype(str) == "True"]
    Y = np.array([sum(q[f"r{m}"] * np.cos(2 * np.pi * m * u + q[f"psi{m}"]) for m in (2, 3, 4)) for _, q in st.iterrows()])
    lo, hi = np.nanquantile(Y, (.1, .9), axis=0)
    ax.fill_between(u, lo, hi, color=SOFT, alpha=.6, lw=0, label=f"middle 80% of {len(st)} steady NIST lists")
    for q, c in zip([v for v in d["domains"] if v["domain"] != "Fe II"], (BLUE, ORANGE, AQUA)):
        ax.plot(u, sum(q[f"r{m}"] * np.cos(2 * np.pi * m * u + q[f"psi{m}"]) for m in (2, 3, 4)), color=c, lw=2, label=q["domain"])
    ax.axhline(0, color=INK, lw=.8)
    ax.set_xlabel("turns of k ln x from the crest of the main wave")
    ax.set_ylabel("harmonics 2 to 4 / main amplitude")
    ax.set_xlim(-.5, .5)
    ax.set_ylim(-2.4, 4.3)
    ax.legend(frameon=False, fontsize=9.5, ncol=2, loc="upper center")
    ax.set_title("What is left when the main wave is taken out", loc="left", fontsize=10.5)
    grid(ax)
    ax = axs[1]
    L = d["likeness"]
    for j, (t, c) in enumerate((("GWTC", BLUE), ("CMS", ORANGE), ("LHCb", AQUA))):
        y = 2 - j
        for dy, g, u2 in ((.13, "cox", "random lines"), (-.13, "clusters", "random groups")):
            q = L[t][g]
            ax.plot([q["mean"] - 2 * q["sd"], q["mean"] + 2 * q["sd"]], [y + dy] * 2, color=MUTED, lw=5, alpha=.45, solid_capstyle="butt")
            ax.text(.64, y + dy, f"{u2}: p {q['p']:.2f}", fontsize=9, va="center", ha="right")
        ax.scatter([L[t]["all_lists"]], [y], s=80, color=c, edgecolor="white", lw=1.5, zorder=4)
    ax.axvline(0, color=INK, lw=1)
    ax.set_yticks([2, 1, 0], ["GWTC", "CMS", "LHCb"])
    ax.set_xlim(-.2, .65)
    ax.set_ylim(-.5, 2.5)
    ax.set_xlabel("mean likeness of the harmonics with 807 NIST lists")
    ax.set_title("Dots: measured. Grey: null catalogues, ± 2 sd", loc="left", fontsize=10.5)
    grid(ax)
    title(fig, "No common shape beyond the wave that every method finds", "Setting the main waves on top of each other is a choice of units. Only the harmonics could show a common structure.", 1.0)
    save(fig, "fig8_overlay")


def ratios():
    X = pd.read_csv(CC / "spectra.csv")
    a = J("after")["Fe II"]
    fig, axs = plt.subplots(1, 2, figsize=(12.4, 4.5), gridspec_kw=dict(wspace=.5, width_ratios=(1.2, 1)))
    ax = axs[0]
    b = np.arange(.5, 8.4, .25)
    st = X.steady.astype(str) == "True"
    ax.hist([X.ratio_to_GWTC[st], X.ratio_to_GWTC[~st]], b, stacked=True, color=[BLUE, SOFT], label=["steady lists", "other lists"])
    for i in range(1, 9):
        ax.axvline(i, color=INK, lw=.8, ls=(0, (4, 3)), zorder=0)
    ax.set_xlabel("k of the list / 9.7")
    ax.set_ylabel("NIST lists")
    ax.set_xlim(.4, 8.4)
    ax.legend(frameon=True, framealpha=1, edgecolor="white", fontsize=9.5)
    ax.set_title("No preference for whole multiples of 9.7", loc="left", fontsize=10.5)
    grid(ax)
    ax = axs[1]
    w = [("1000 to 120000", "all lines"), ("5000 to 50000", "5–50"), ("5000 to 100000", "5–100"), ("10000 to 80000", "10–80"), ("10000 to 100000", "10–100"), ("15000 to 100000", "15–100"), ("20000 to 100000", "20–100")]
    y = np.arange(len(w))[::-1]
    for i, (t, _) in zip(y, w):
        n, k, p = a["windows"][t]
        ax.scatter(p[1:], [i] * 3, s=34, color=SOFT, zorder=3)
        ax.scatter([k], [i], s=80, color=BLUE, edgecolor="white", lw=1.5, zorder=4)
        ax.text(k + 1.3, i + .24, f"{k:.1f}", fontsize=9)
    for v, t in ((9.7, "9.7"), (31.33, "31.33")):
        ax.axvline(v, color=ORANGE, lw=1.4, ls=(0, (4, 3)), zorder=0)
        ax.text(v, 7.06, t, fontsize=9, ha="center", weight="bold")
    ax.set_yticks(y, [t for _, t in w])
    ax.set_ylim(-.5, 7)
    ax.set_xlim(5, 55)
    ax.set_ylabel("lines used, 1000 cm⁻¹")
    ax.set_xlabel("k of Fe II (blue: highest, grey: next three)")
    ax.set_title("Fe II has no constant scale", loc="left", fontsize=10.5, pad=18)
    grid(ax)
    title(fig, "Atomic frequencies against the black hole value 9.7", "Fe II with its newly opened lines gives 9.69. This is one of 807 lists, seen afterwards, and depends on the range used.", 1.02)
    save(fig, "fig9_ratios")


def blind():
    t, z, m = pd.read_csv(C.BL / "blind.csv"), np.load(C.PRED), np.load(C.BL / "measured.npz")
    fig, axs = plt.subplots(4, 4, figsize=(12.4, 8.6), gridspec_kw=dict(wspace=.12, hspace=.48))
    for ax, (_, q) in zip(axs.flat, t.iterrows()):
        n, hit = q.spectrum, abs(np.log(q["k, lines mixed"] / q.k)) < NEAR
        ax.plot(KG, unit(m[n].astype(float)), color=ORANGE, lw=2.4)
        ax.plot(KG, unit(z[f"{n}~lines mixed"].astype(float)), color=BLUE, lw=1.5)
        ax.set_title(f"{name(n)}: {q['k, lines mixed']:.1f} / {q.k:.1f} {'✓' if hit else '✗'}", fontsize=10, loc="left")
        ax.set_xlim(5, 80)
        ax.set_ylim(0, 1.05)
        ax.set_yticks([])
        ax.set_xticks([20, 40, 60, 80])
        ax.tick_params(labelsize=8.5)
    for ax in axs.flat[len(t):]:
        ax.axis("off")
    ax = axs.flat[len(t)]
    ax.plot([], [], color=BLUE, lw=1.5, label="calculated before")
    ax.plot([], [], color=ORANGE, lw=2.4, label="measured levels")
    ax.legend(frameon=False, fontsize=10.5, loc="center left")
    axs[3, 0].set_xlabel("frequency k")
    title(fig, "Fourteen ions predicted before their energies were read", "Power against k. Titles: calculated k / measured k. 9 of 14 within 3%; exchanged predictions reach 3%.", .965)
    save(fig, "fig10_blind")


def iron():
    z, m = np.load(C.BL / "iron.npz"), np.load(C.BL / "measured.npz")["iron"].astype(float)
    s = J("blind")["iron"]
    fig, ax = plt.subplots(figsize=(12.4, 4.4))
    ax.plot(KG, unit(m), color=INK, lw=2.6, label=f"measured, {s['lines']} lines")
    ax.plot(KG, unit(z["levels"].astype(float)), color=BLUE, lw=1.7, label="predicted from the levels known below")
    ax.plot(KG, unit(z["theory"].astype(float)), color=AQUA, lw=1.7, label="predicted from Hartree–Fock")
    ax.axvline(31.3265, color=ORANGE, lw=1.8, ls=(0, (4, 3)))
    ax.text(31.7, 1.12, "old prediction: constant wave, 31.33", fontsize=9.5)
    ax.set_xlim(20, 80)
    ax.set_ylim(0, 1.28)
    ax.set_xlabel("frequency k")
    ax.set_ylabel("power, highest = 1")
    ax.legend(frameon=False, fontsize=9.5, loc="upper right")
    grid(ax)
    title(fig, "Fe II beyond 50,000 cm⁻¹: none of the frozen predictions is confirmed", f"Highest peak at {s['k']:.1f}. Predicted: {s['k_from_levels']:.1f}, {s['k_from_theory']:.1f} and 31.3.", 1.03)
    save(fig, "fig11_iron")


def endpoints():
    b, d, s = J("blind")["endpoints"], J("blind_development"), J("rule")["by_probability"]
    fig, axs = plt.subplots(1, 2, figsize=(12.4, 4.5), gridspec_kw=dict(wspace=.3, width_ratios=(1.45, 1)))
    ax = axs[0]
    n = [("curve, all lines", "N1", d["rules"]["lines mixed"]["curve"]), ("k within 3%", "N2", d["rules"]["lines mixed"]["k within 3%"]), ("four highest peaks", "N3", d["four highest peaks"]), ("harmonics", "N4", d["harmonics"]), ("one WCT loop", "N5", d["loop, circle"]), ("multiples of 9.7", "N6", d["multiples of 9.7"]), ("Fe II, new region", "N7", None)]
    y = np.arange(len(n))[::-1]
    for i, (t, a, e) in zip(y, n):
        q = next(v for k, v in b.items() if k.startswith(a))
        c = q.get("chance", 0.)
        ax.plot([c, q["value"]], [i, i], color=SOFT, lw=4, zorder=1)
        ax.scatter([c], [i], s=54, color=MUTED, zorder=3)
        ax.scatter([q["value"]], [i], s=84, color=BLUE, edgecolor="white", lw=1.5, zorder=5)
        if e:
            ax.scatter([e["value"]], [i], s=54, facecolor="white", edgecolor=ORANGE, lw=2, zorder=4)
        ax.text(.93, i, f"{'passed' if q['passed'] else 'failed'}, p {'< 0.001' if q['p_corrected'] < .001 else format(q['p_corrected'], '.2f')}", fontsize=9.5, va="center", weight="bold" if q["passed"] else "normal")
    ax.scatter([], [], s=84, color=BLUE, label="new data")
    ax.scatter([], [], s=54, facecolor="white", edgecolor=ORANGE, lw=2, label="74 ions opened before")
    ax.scatter([], [], s=54, color=MUTED, label="chance")
    ax.legend(frameon=False, fontsize=9.5, ncol=3, loc="lower center", bbox_to_anchor=(.45, 1.0))
    ax.axvline(0, color=INK, lw=1)
    ax.set_yticks(y, [t for t, _, _ in n])
    ax.set_xlim(-.18, 1.28)
    ax.set_xticks(np.arange(0, .91, .2))
    ax.set_xlabel("value of the endpoint")
    grid(ax)
    ax = axs[1]
    p = [v for v in s if v["lists"]]
    ax.plot([0, 100], [0, 100], color=INK, lw=1.2, ls=(0, (4, 3)))
    ax.text(57, 64, "honest", fontsize=9.5, rotation=33)
    ax.plot([v["stated"] * 100 for v in p], [v["hits"] * 100 for v in p], color=BLUE, lw=2, marker="o", ms=8, mec="white", mew=1.5)
    ax.set_xlabel("stated probability of k, %")
    ax.set_ylabel("found within 3%, %")
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 100)
    ax.set_title("Known energy errors do not explain all misses", loc="left", fontsize=10.5)
    grid(ax)
    title(fig, "Frozen endpoints: the atomic calculation passes, the WCT additions do not", "p values corrected for seven tests.", 1.07)
    save(fig, "fig12_endpoints")


def future():
    d = json.loads((CC / "predictions" / "gwtc7.json").read_text())["expected_lead"]
    fig, ax = plt.subplots(figsize=(9.5, 3.7))
    for j, n in enumerate((50, 100, 200)):
        for dy, c, t in ((.13, BLUE, "frozen wave"), (-.13, ORANGE, "two peaks and broken power law")):
            a, b, e = d[f"{n} events, {t} true"]["quantiles_5_50_95"]
            ax.plot([a, e], [2 - j + dy] * 2, color=c, lw=3, label=f"if “{t}” is true" if not j else None)
            ax.scatter([b], [2 - j + dy], s=64, color=c, edgecolor="white", lw=1.5, zorder=3)
    ax.axvline(0, color=INK, lw=1)
    ax.set_yticks([2, 1, 0], ["50 new events", "100", "200"])
    ax.set_ylim(-.5, 2.5)
    ax.set_xlabel("lead of the ordinary two-peak model over the frozen wave")
    ax.legend(frameon=False, fontsize=9.5, loc="lower center", bbox_to_anchor=(.45, .97), ncol=2)
    grid(ax)
    title(fig, "About 200 new events would decide between the wave and ordinary peaks", "Frozen 25 December 2026. Bars hold 90% of simulated catalogues.", 1.12)
    save(fig, "fig13_future")


def matrix():
    """Contributions of all pairs of groups to the power at k; they add up to 100%"""
    import cc_shares as Q
    from matplotlib.colors import LinearSegmentedColormap
    from pc_lists import lines, table
    cm = LinearSegmentedColormap.from_list("d", [ORANGE, "#f2f2f0", BLUE])
    T = table().drop_duplicates("spectrum").set_index("spectrum")
    M = []
    for n in ("Pt_II", "Fe_II"):
        L = lines(n, T.set[n])[0]
        l = np.log(L.wavenumber_cm.to_numpy(float))
        t, g = Q.groups_of(L, int(T.electrons[n]))
        S = Q.Scan(np.exp(l))
        M.append((name(n), S.k, Q.group_sums(l, g, len(t), np.array([S.k]))[:, 0], [short(v) for v in t]))
    q = J("models")["parameters"]["Gaussian mixture"]
    w, m, d = (np.array(q[v]) for v in ("shares", "centres", "widths"))
    o = np.argsort(m)
    k = 9.7
    M.append(("GWTC, three Gaussians", k, (w * np.exp(-k ** 2 * d ** 2 / 2 + 1j * k * np.log(m)))[o], [f"{v:.1f} M☉" for v in m[o]]))
    fig, axs = plt.subplots(1, 3, figsize=(12.4, 4.9), gridspec_kw=dict(wspace=.62))
    for ax, (t, k, A, lab) in zip(axs, M):
        P2 = np.real(np.outer(A, A.conj())) / abs(A.sum()) ** 2 * 100
        i = np.arange(len(A)) if len(A) < 9 else np.sort(np.argsort(-np.abs(A))[:9])
        z = P2[np.ix_(i, i)]
        v = np.abs(z).max()
        ax.imshow(z, cmap=cm, vmin=-v, vmax=v)
        for a in range(len(i)):
            for b in range(len(i)):
                ax.text(b, a, f"{z[a, b]:.0f}".replace("-0", "0"), ha="center", va="center", fontsize=8.5, color="white" if abs(z[a, b]) > .6 * v else INK)
        ax.set_xticks(range(len(i)), [lab[x] for x in i], rotation=60, ha="right", fontsize=8.5)
        ax.set_yticks(range(len(i)), [lab[x] for x in i], fontsize=8.5)
        ax.set_title(f"{t}, k = {k:.1f}", loc="left", fontsize=10.5)
        ax.tick_params(length=0)
        for s2 in ax.spines.values():
            s2.set_visible(False)
    title(fig, "Every pair adds or takes away", "Share of the power at k in %, by pairs of groups (diagonal: a group with itself). Atoms: the nine strongest groups. Blue adds, orange takes away.", 1.02)
    save(fig, "fig14_pairs")


def short(group):
    """3d6.4s1 - 3d6.4p1 -> 4s–4p"""
    import re
    a, b = (dict(re.findall(r"(\d[spdfghik])(\d*)", c)) for c in group.split(" - ")) if " - " in group else ({}, {})
    d = {s: int(b.get(s) or (s in b)) - int(a.get(s) or (s in a)) for s in {*a, *b}}
    d = {s: v for s, v in d.items() if v}
    core = [s for s in a if s in b and s not in d]
    return "–".join(sorted(d)) + (f" ({core[-1]}{a[core[-1]] or 1})" if core else "") if d else group


if __name__ == "__main__":
    F = {k: v for k, v in list(globals().items()) if callable(v) and getattr(v, "__module__", "") == "__main__" and k not in ("J", "name", "unit", "short")}
    for n in sys.argv[1:] or F:
        F[n]()
