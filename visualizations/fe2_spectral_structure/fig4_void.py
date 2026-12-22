"""Figure 4. The highest peaks of 20 million simulated spectra, at three resolutions, and the observed one."""

import json

import numpy as np
import pandas as pd

from fe2 import K, VALIDATION, Spectrum, etv
from style import *

S = Spectrum()
ART = VALIDATION / "artifacts"
hist = pd.read_csv(ART / "primary_null_histogram.csv")      # every trial, in ΔD cells of 1/4
sig = pd.read_csv(ART / "primary_significance.csv").set_index("quantity")
primary = json.loads((ART / "primary_results.json").read_text())
alt = pd.read_csv(ART / "significance_by_null.csv").query("bins == '160' and quantity == 'scan'").set_index("null").sigma_add_one
largest = pd.read_csv(ART / "primary_largest_maxima.csv")

H = 11.4
fig = canvas("20 million spectra without a harmonic never came close",
             "Blue bands: how strong the highest peak was, at any k, in all 20 million simulated spectra (brighter = more). "
             "Blue dots: the 50 strongest. Ivory: the observed scan.", h=H)
ax = bare(axes(fig, 0, 0, 16, H))
ax.set_xlim(0, 16), ax.set_ylim(0, H)
X0, WK, GAP, Y0, UNIT = 1.15, 3.55, 0.14, 1.42, 8.0 / 370
yof = lambda v: Y0 + UNIT * np.asarray(v)
kg = etv.K_GRID
sea = ramp("#0b1c36", "#17447a", "#2468b5", "#338ced")
for v in range(0, 351, 50):
    ax.plot([X0, X0 + 3 * WK + 2 * GAP], [yof(v)] * 2, color=RULE, lw=0.7, zorder=0)
    ax.text(X0 - 0.12, yof(v), str(v), ha="right", va="center", fontsize=9.8, color=INK2)
ax.text(X0 - 0.68, yof(185), "strength of the peak, ΔD", rotation=90, ha="center", va="center", fontsize=10.5, color=INK2)
for p, b in enumerate(etv.BINS):
    n = hist[f"count_{b}"].to_numpy()
    assert n.sum() == 20_000_000
    x0 = X0 + p * (WK + GAP)
    xof = lambda k_: x0 + WK * np.asarray(k_) / 80
    # every trial: one band per ΔD cell, brightness = logarithm of the number of trials
    v = np.log1p(n) / np.log1p(hist[[f"count_{q}" for q in etv.BINS]].to_numpy().max())
    for lo, hi, v_ in zip(hist.deltaD_lo[n > 0], hist.deltaD_hi[n > 0], v[n > 0]):
        ax.fill_between([x0, x0 + WK], yof(lo), yof(hi), color=sea(v_), alpha=min(1, 0.10 + 1.25 * v_), lw=0, zorder=2)
    # the 50 strongest simulated peaks, at their own k
    big = largest[largest.bins == b]
    assert len(big) == 50
    ax.scatter(xof(big.k), yof(big.scan_max), s=15, color="#a9d2ff", lw=0, zorder=5.5)
    ax.plot([x0, x0 + WK], [yof(0)] * 2, color=INK3, lw=0.8, zorder=3)
    top = float(largest[largest.bins == b].scan_max.max())
    assert hist.deltaD_lo[n > 0].max() <= top < hist.deltaD_hi[n > 0].max()
    ax.plot([x0, x0 + WK], [yof(top)] * 2, color=INK, lw=1.1, ls=(0, (6, 4)), zorder=5)
    ax.text(x0 + WK, yof(top) + 0.10, f"largest of 20,000,000: {top:.1f}", ha="right", fontsize=10, color=INK, zorder=7, path_effects=halo(4))
    # observed scan: every tested k
    y = S.scan[b]
    ax.fill_between(xof(kg), yof(0), yof(y), color=OBSERVED, alpha=0.10, lw=0, zorder=4)
    ax.plot(xof(kg), yof(y), color=OBSERVED, lw=1.7, zorder=6, path_effects=halo(3))
    glow(ax, [xof(K)], [yof(S.obs[b])], "#fff3cf", size=80, zorder=8)
    ax.text(xof(K) + 0.26, yof(S.obs[b]) + 0.02, f"{S.obs[b]:.1f}", fontsize=17, fontweight="semibold", va="center", zorder=9)
    ax.text(xof(K) + 0.26, yof(S.obs[b]) - 0.29, f"observed, {b} bins", fontsize=10.5, color=INK2, va="center", zorder=9)
    ax.text(xof(K) + 0.26, yof(S.obs[b]) - 0.53, "0 of 20,000,000 reach it", fontsize=10.5, color=INK2, va="center", zorder=9)
    for k_ in range(0, 80, 20):
        ax.text(xof(k_), Y0 - 0.24, str(k_), ha="center", fontsize=9.8, color=INK2)
ax.text(X0 + 1.5 * WK + GAP, Y0 - 0.52, "log-frequency k (0.5 to 80 in each panel)", ha="center", fontsize=10.5, color=INK2)
ax.text(X0 + 0.475 * WK, yof(180), "No simulated peak\nlies in this space.", fontsize=12.5, linespacing=1.45, va="center")
ax.text(X0 + 2 * (WK + GAP) + 0.5 * WK, yof(125), "Smaller observed\npeaks also clear the\nblue: the spectrum is\nrougher than this\nmodel at many k.", fontsize=10.5,
        color=INK2, va="center", linespacing=1.4)

# ------------------------------------------------------------------ what the count can and cannot say
LX, LY0, LU = 13.05, Y0, 1.40
yy = lambda s: LY0 + LU * s
ax.text(LX - 0.55, 9.95, "What a zero count can show", fontsize=13, fontweight="semibold")
ax.text(LX - 0.55, 9.65, "Gaussian-equivalent, one-sided", fontsize=10, color=INK2)
ax.plot([LX, LX], [yy(0), yy(5.75)], color=INK3, lw=0.8)
for v in range(6):
    ax.plot([LX - 0.06, LX], [yy(v)] * 2, color=INK3, lw=0.8)
    ax.text(LX - 0.14, yy(v), f"{v}σ", ha="right", va="center", fontsize=9.8, color=INK2)
s0, s95 = sig.loc["scan_adjusted_bins160", "sigma_add_one"], sig.loc["scan_adjusted_bins160", "cp95_sigma_one_sided"]


def find(obj, name):
    if isinstance(obj, dict):
        if name in obj:
            return obj[name]
        for v_ in obj.values():
            r_ = find(v_, name)
            if r_ is not None:
                return r_


s1200 = find(primary, "p_add_one_adjusted_sigma")
items = [(s0, POISSON, True, f"{s0:.3f}σ  nominal", "p = 1/20,000,001, the limit set\nby the number of trials", 0.20),
         (s95, POISSON, False, f"{s95:.3f}σ  exact 95% bound", "from 0 exceedances in 20,000,000", -0.36),
         (s1200, POISSON, True, f"{s1200:.2f}σ  after ×1,200", "for analysis choices made earlier", 0.0),
         (alt["complete_L0.05_s0.3"], COMPLETE, True, f"{alt['complete_L0.05_s0.3']:.2f}σ  completeness field", "same peak, other background", 0.0),
         (alt["lgcp"], COX, True, f"{alt['lgcp']:.2f}σ  correlated Cox", "same peak, other background", 0.0)]
for s, colour, solid, head, sub, dy in items:
    ax.scatter([LX], [yy(s)], s=95, color=colour if solid else BG, ec=colour, lw=2, zorder=5)
    ax.plot([LX + 0.10, LX + 0.26], [yy(s), yy(s) + dy], color=INK3, lw=0.8)
    ax.text(LX + 0.32, yy(s) + dy, head, fontsize=11.5, fontweight="semibold", va="center")
    ax.text(LX + 0.32, yy(s) + dy - 0.16, sub, fontsize=9.6, color=INK2, va="top", linespacing=1.35)
key(fig, ["observed", "poisson", "complete", "cox"], y=0.30)
save(fig, "fig4_void")
