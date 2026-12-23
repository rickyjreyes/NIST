"""Figure 5. Signal versus correlated background.

Layer 1 (data domain): the 160-bin ln-wavenumber counts divided by their frozen smooth
baseline, for the observed Fe II list and for one illustrative draw from each of three
null generators (frozen Poisson, catalogue-completeness field, log-Gaussian Cox process).
The draws use the validation's own generator code with a dedicated visualization seed
stream (4000) that no validation stage uses; they are examples of the models, not data.

Layer 2 (frequency domain): pointwise 95% bands of the null scan curves dDelta(k) from
artifacts/null_curve_bands.npz, with the observed curve.

Layer 3 (adequacy): all 33 committed adequacy comparisons for all 19 nulls
(artifacts/null_adequacy.csv), next to each null's scan-adjusted significance
(artifacts/summary_by_null.csv).

Layer 4 (power): committed injection-recovery curves (artifacts/injection_recovery.csv).
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.lines import Line2D

import common as c
import alt_nulls as A  # validation generators (imported, never modified)

c.style()
ART = c.ART
adq = pd.read_csv(ART / "null_adequacy.csv")
summ = pd.read_csv(ART / "summary_by_null.csv")
summ["null"] = summ["null"].str.replace(" (primary)", "", regex=False)
inj = pd.read_csv(ART / "injection_recovery.csv")
bands = np.load(ART / "null_curve_bands.npz")
LG = c.json.loads((ART / "alt" / "lgcp_fit.json").read_text())

P, CL, LC = "frozen_poisson", "complete_L0.05_s0.3", "lgcp"
COL = {P: c.BLUE, CL: c.GOLD, LC: c.VIOLET}
NICE = {P: "frozen Poisson", CL: "completeness field (L 0.05, s 0.3)", LC: f"Cox process (s {LG['s']:.2f}, L {LG['L']:.2f})"}

# ---------------------------------------------------------------- data layer
S = A.Setup()
r160 = S.res[c.BINS.index(160)]
draws = {
    P: c.etv.JointPoisson(S.res).draw(c.etv.rng_for(4000, 0), 1)[1][0],
    CL: A.cox_counts(S, c.etv.rng_for(4000, 1), 1, 0.3, 0.05)[1][0],
    LC: A.cox_counts(S, c.etv.rng_for(4000, 2), 1, LG["s"], LG["L"])[1][0],
}


def ratio(y):
    return y / c.etv.baseline_of(y)


def stat(null, name, bins=160):
    row = adq[(adq.null == null) & (adq.bins == bins) & (adq.statistic == name)].iloc[0]
    return row


fig = plt.figure(figsize=(17, 14.2))
c.title(fig, "The significance lives in the background model",
        "One spectrum, one scan, 19 models of what “no signal” looks like. The more faithfully a background reproduces the\n"
        "spectrum's own roughness, the less the k = 31.33 peak stands out. The frozen Poisson model passes 5 of 33 checks, tied for fewest.")

ax = fig.add_axes([0.06, 0.475, 0.405, 0.30])
layers = [(LC, 3.0), (CL, 2.0), (P, 1.0), ("observed", 0.0)]
ell = r160.ell
for name, depth in layers:
    y = r160.y if name == "observed" else draws[name]
    rr = ratio(y)
    off = depth * 2.25
    col = c.FG if name == "observed" else COL[name]
    ax.fill_between(ell, off + 1, off + rr, color=col, alpha=0.16 if name != "observed" else 0.22, lw=0, step="mid")
    ax.step(ell, off + rr, where="mid", color=col, lw=1.3 if name == "observed" else 1.0)
    ax.plot([ell[0], ell[-1]], [off + 1, off + 1], color=c.GRID, lw=0.8)
    if name == "observed":
        disp, acf = stat(P, "dispersion_base").observed, stat(P, "residual_acf_lag1").observed
        lab, sub = "observed Fe II", f"dispersion {disp:.2f}\nlag-1 correlation {acf:.2f}"
    else:
        d, a1 = stat(name, "dispersion_base"), stat(name, "residual_acf_lag1")
        lab = {P: "frozen Poisson", CL: "completeness field", LC: "Cox process"}[name]
        sub = f"one draw; null median\ndispersion {d.null_median:.2f}, lag-1 {a1.null_median:.2f}"
    ax.text(ell[-1] + 0.04, off + 1.35, lab, color=col, fontsize=10.5, fontweight="semibold", va="bottom")
    ax.text(ell[-1] + 0.04, off + 1.25, sub, color=c.MUTED, fontsize=8.6, va="top", linespacing=1.35)
ax.set_xlim(ell[0], ell[-1])
ax.set_ylim(-0.1, 9.2)
ax.set_yticks([])
ax.spines["left"].set_visible(False)
ax.set_xlabel("ln(wavenumber / cm⁻¹), 160 bins")
fig.text(0.06, 0.835, "Layer 1  ·  counts ÷ smooth baseline, in ln(wavenumber)", color=c.FG, fontsize=13, fontweight="semibold")
fig.text(0.06, 0.813, "1 means “exactly the envelope”. Poisson noise is fine-grained and small; the real spectrum\n"
         "and the correlated backgrounds wander in long, coherent swells.",
         color=c.MUTED, fontsize=9.5, va="top", linespacing=1.45)

# ---------------------------------------------------------------- frequency layer
bx = fig.add_axes([0.06, 0.09, 0.50, 0.245])
scan, _ = c.observed_scan(160)
K = c.K_GRID
for name in (LC, CL, P):
    lo, med, hi = bands[f"{name}_160"]
    bx.fill_between(K, 0.01, hi, color=COL[name], alpha=0.30, lw=0)
    bx.plot(K, hi, color=COL[name], lw=1.2)
    bx.plot(K, med, color=COL[name], lw=0.8, ls=(0, (2, 2)), alpha=0.9)
bx.plot(scan.k, np.maximum(scan.deltaD, 0.05), color=c.FG, lw=1.4)
bx.set_yscale("log")
bx.set_ylim(0.3, 900)
bx.set_xlim(0.5, 80)
bx.set_xlabel("log-frequency k")
bx.set_ylabel("ΔD(k), 160 bins (log scale)")
bx.grid(color=c.GRID, lw=0.5)
i = int(np.argmax(scan.deltaD))
bx.annotate(f"observed peak, k = 31.33\nΔD = {scan.deltaD.iloc[i]:.0f}", (scan.k.iloc[i], scan.deltaD.iloc[i]),
            xytext=(40, 420), color=c.FG, fontsize=9.5, arrowprops=dict(arrowstyle="-", color=c.FAINT, lw=0.8))
j0 = np.argmin(np.abs(K - c.K_REF))
ratios = {}
for name, y in {LC: 640, CL: 400, P: 250}.items():
    lo, med, hi = bands[f"{name}_160"]
    ratios[name] = scan.deltaD.iloc[j0] / hi[j0]
    bx.text(79.3, y, f"{NICE[name].split(' (')[0]}: upper edge at k_ref {hi[j0]:.0f}", color=COL[name], fontsize=8.8, ha="right")
side = {name: [scan.deltaD.iloc[np.argmin(np.abs(K - kk))] / bands[f"{name}_160"][2][np.argmin(np.abs(K - kk))]
               for kk in (9.8, 22.0)] for name in (P, CL, LC)}
fig.text(0.06, 0.41, "Layer 2  ·  what each background makes of the scan", color=c.FG, fontsize=13, fontweight="semibold")
fig.text(0.06, 0.388, f"Shaded: below the upper edge of each null's pointwise 95% range of ΔD(k); dashed: null median. At k_ref the peak is\n"
         f"{ratios[P]:.0f}× the Poisson edge but only {ratios[CL]:.1f}× and {ratios[LC]:.1f}× the completeness and Cox edges. The peaks at k ≈ 9.8 and 22\n"
         f"are {min(side[P]):.0f}–{max(side[P]):.0f}× the Poisson edge and fall inside both correlated ranges. Pointwise, not scan-adjusted.",
         color=c.MUTED, fontsize=9.5, va="top", linespacing=1.45)

# ---------------------------------------------------------------- adequacy barcode
STATS = ["n_lines", "dispersion_base", "dispersion_harmonic", "residual_acf_lag1", "residual_acf_lag2",
         "residual_acf_lag3", "median_deltaD_k0.5_8", "median_deltaD_k8_20", "median_deltaD_k20_45",
         "median_deltaD_k45_80", "largest_other_deltaD"]
SHORT = ["lines", "disp.", "disp. H", "acf 1", "acf 2", "acf 3", "ΔD 0.5–8", "ΔD 8–20", "ΔD 20–45", "ΔD 45–80", "max ΔD"]
order = summ.sort_values(["adequacy_consistent", "scan_sigma_160"], ascending=[False, True]).null.tolist()
cx = fig.add_axes([0.715, 0.455, 0.165, 0.29])
M = np.zeros((len(order), 33))
for ri, nm in enumerate(order):
    for bi, b in enumerate(c.BINS):
        for si, st in enumerate(STATS):
            row = adq[(adq.null == nm) & (adq.bins == b) & (adq.statistic == st)].iloc[0]
            q = row.frac_null_ge_observed  # fraction of null >= observed; 0 or 1 = observed in the tail
            M[ri, bi * 11 + si] = 2 if row.consistent else (0 if q <= 0.5 else 1)
cmap = ListedColormap([c.ORANGE, "#b85a8a", c.AQUA])
cx.imshow(M, aspect="auto", cmap=cmap, vmin=-0.5, vmax=2.5, interpolation="nearest")
for x in (10.5, 21.5):
    cx.axvline(x, color=c.BG, lw=3)
cx.set_xticks([5, 16, 27], ["120 bins", "160 bins", "200 bins"], fontsize=8.5)
cx.set_yticks(range(len(order)), [n.replace("complete_", "complete ").replace("_", " ") for n in order], fontsize=8.3)
cx.tick_params(length=0)
for s_ in cx.spines.values():
    s_.set_visible(False)
for ri, nm in enumerate(order):
    rw = summ[summ.null == nm].iloc[0]
    zero = rw.scan_exceed_160 == 0
    sig = f"≥ {rw.scan_sigma_160:.2f}σ" if zero else f"{rw.scan_sigma_160:.2f}σ"
    hl = nm in COL
    cx.text(33.6, ri, f"{int(rw.adequacy_consistent):>2}/33", color=c.FG if hl else c.MUTED, fontsize=8.5, va="center")
    cx.text(40.5, ri, sig, color=COL.get(nm, c.MUTED), fontsize=8.5, va="center", ha="left",
            fontweight="semibold" if hl else "normal")
cx.text(33.6, -1.2, "passed", color=c.MUTED, fontsize=8)
cx.text(40.5, -1.2, "scan σ, 160", color=c.MUTED, fontsize=8)
fig.text(0.61, 0.835, "Layer 3  ·  33 checks of each background", color=c.FG, fontsize=13, fontweight="semibold")
fig.text(0.61, 0.813, "11 properties of the data (line count, overdispersion, residual correlation,\n"
         "ΔD level away from k_ref) at 3 binnings, against 500 simulated catalogues\n"
         "per null. Aqua: observed value inside the null's central 95%. Orange: data above\n"
         "that range. Pink: data below it.",
         color=c.MUTED, fontsize=9.2, va="top", linespacing=1.45)

# ---------------------------------------------------------------- adequacy vs significance
dx = fig.add_axes([0.62, 0.09, 0.155, 0.19])
for _, rw in summ.iterrows():
    zero = rw.scan_exceed_160 == 0
    col = COL.get(rw.null, c.MUTED)
    mk = "^" if zero else "o"
    dx.plot(rw.adequacy_consistent, rw.scan_sigma_160, mk, color=col, ms=7 if rw.null in COL else 5,
            mfc="none" if zero else col, mew=1.3, alpha=1 if rw.null in COL else 0.7)
for nm, (dxo, dyo, ha) in {P: (-2.0, 0.22, "left"), CL: (-1.0, -0.42, "right"), LC: (-0.5, 0.25, "right")}.items():
    rw = summ[summ.null == nm].iloc[0]
    txt = NICE[nm].split(" (")[0] + (f", ≥ {rw.scan_sigma_160:.2f}σ" if rw.scan_exceed_160 == 0 else f", {rw.scan_sigma_160:.2f}σ")
    dx.text(rw.adequacy_consistent + dxo, rw.scan_sigma_160 + dyo, txt, color=COL[nm], fontsize=9, ha=ha)
dx.set_xlim(0, 34.5)
dx.set_ylim(0.8, 5.9)
dx.set_xlabel("adequacy checks passed (of 33)")
dx.set_ylabel("scan-adjusted σ, 160 bins")
dx.grid(color=c.GRID, lw=0.5)
fig.text(0.61, 0.322, "Triangles: no null reached the data, so σ is a lower bound set by N. Dots: measured p.\n"
         "Right: how often a harmonic injected at k_ref is detected above each null's 99.9% level.",
         color=c.MUTED, fontsize=9.2, va="top", linespacing=1.45)
fig.text(0.61, 0.345, "Layer 4  ·  better description, smaller significance,\nand less power to see anything", color=c.FG, fontsize=13,
         fontweight="semibold", va="bottom", linespacing=1.3)

# ---------------------------------------------------------------- injection power
px = fig.add_axes([0.83, 0.09, 0.135, 0.19])
A_OBS = c.harmonic_fit(160)["A"]
for nm in (P, CL, LC):
    g = inj[(inj.null == nm) & (inj.bins == 160)].sort_values("injected_amplitude")
    px.plot(g.injected_amplitude, g.power_fixed_k_at_null_q999, "o-", color=COL[nm], ms=4, lw=1.4)
    p26 = float(g[np.isclose(g.injected_amplitude, 0.26)].power_fixed_k_at_null_q999.iloc[0])
    if p26 > 0.99:
        px.text(0.252, p26 - 0.05, f"{p26:.0%}", color=COL[nm], fontsize=8.8, ha="right", va="top")
    elif nm == LC:
        px.text(0.268, p26 - 0.07, f"{p26:.0%}", color=COL[nm], fontsize=8.8, ha="left", va="top")
    else:
        px.text(0.252, p26 + 0.06, f"{p26:.0%}", color=COL[nm], fontsize=8.8, ha="right", va="bottom")
px.axvline(A_OBS, color=c.FG, lw=0.8, ls=":")
px.text(A_OBS - 0.005, 1.08, f"observed\namplitude {A_OBS:.2f}", color=c.FG, fontsize=8.3, ha="right", va="bottom")
px.set_xlim(0.03, 0.33)
px.set_ylim(-0.03, 1.25)
px.set_yticks([0, 0.5, 1.0], ["0", "50%", "100%"])
px.set_xlabel("injected harmonic amplitude")
px.set_ylabel("detected at fixed k (null 99.9%)")
px.grid(color=c.GRID, lw=0.5)

c.footnote(fig,
           "Sources: validation/extreme_tail_20m/artifacts/null_adequacy.csv (19 nulls × 33 statistics, 500 catalogues each), summary_by_null.csv, null_curve_bands.npz, alt/lgcp_fit.json; "
           "observed scan recomputed with the canonical scanner.\nLayer 1 draws: alt_nulls.cox_counts and etv.JointPoisson, seed stream 4000 (not used by any validation stage). "
           "Adequacy is a descriptive screen added after the protocol; the Cox parameters were fitted to the dispersion. Zero-exceedance σ values are resolution limits (N = 1M or 100k).",
           y=0.008, x=0.05, size=7.8)
c.save(fig, "fig5_background_layers")
