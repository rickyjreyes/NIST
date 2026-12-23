"""Figure 2. Multiplicative spectral recurrence: the equiangular spiral of k = 31.3265.

Placing every line at polar radius r = sigma (linear wavenumber) and angle
theta = k ln sigma + phi makes the fitted harmonic's period a rotation: one turn
multiplies sigma by lambda = exp(2 pi / k). The curve r = exp((theta - phi)/k) is a
logarithmic (equiangular) spiral, so each turn is a scaled copy of the previous one.
"""

import math

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import LinearSegmentedColormap
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks

import common as c

c.style()
L = c.lines()
r = c.resolution()
h = c.harmonic_fit()
k, phi, A = c.K_REF, h["phi"], h["A"]
lam = c.RATIO
lo, hi = r.edges[0], r.edges[-1]
w = r.edges[1] - r.edges[0]
ell = L.ell.to_numpy()

# observed / expected density along ell, smoothed by a Gaussian of 0.012 in ell (display)
g = np.linspace(lo, hi, 6000)
dg = g[1] - g[0]
hist = np.histogram(ell, np.append(g - dg / 2, g[-1] + dg / 2))[0].astype(float)
expd = np.interp(g, r.ell, r.mu0 / w) * dg
sm = 0.012 / dg
ratio = gaussian_filter1d(hist, sm, mode="nearest") / gaussian_filter1d(expd, sm, mode="nearest")

fig = plt.figure(figsize=(17, 12))
c.title(fig, "One turn, one multiplication by 1.2221",
        "Every Fe II line sits at radius = its wavenumber σ and angle = its phase k·ln σ + φ. The path is an equiangular spiral:\n"
        "each full turn scales σ by the same factor λ = e^(2π/k), so the ten turns are copies of one another at growing size.")

ax = fig.add_axes([0.05, 0.075, 0.50, 0.74], projection="polar")
ax.set_facecolor(c.BG)
ax.set_theta_zero_location("N")
ax.set_theta_direction(-1)
th = k * g + phi
R = np.exp(g)
pts = np.column_stack([th, R]).reshape(-1, 1, 2)
segs = np.concatenate([pts[:-1], pts[1:]], axis=1)
cmap = LinearSegmentedColormap.from_list("d", ["#1d5fbf", "#2a3a55", "#c75a22", "#ffb070"])
lc = LineCollection(segs, cmap=cmap, norm=plt.Normalize(0.4, 1.8), linewidths=1.5 + 5.5 * np.clip(ratio - 0.6, 0, 1.4))
lc.set_array(ratio[:-1])
glow = LineCollection(segs, colors=c.ORANGE, linewidths=14 * np.clip(ratio - 1.0, 0, 1.2), alpha=0.10)
ax.add_collection(glow)
ax.add_collection(lc)
# every line as a dot, radially jittered by 1% for visibility only
rng = np.random.default_rng(2)
lt = k * ell + phi
lr = np.exp(ell) * (1 + rng.normal(0, 0.006, len(ell)))
ax.scatter(lt, lr, s=0.9, color="#f2f4f7", alpha=0.35, linewidths=0, rasterized=True)
# crest ray
ns = np.arange(np.ceil((k * lo + phi) / (2 * np.pi)), np.floor((k * hi + phi) / (2 * np.pi)) + 1)
crests = np.exp((2 * np.pi * ns - phi) / k)
ax.plot([0, 0], [0, 53000], color=c.AQUA, lw=1.2, alpha=0.9)
for i, cr in enumerate(crests):
    ax.plot(0, cr, "o", color=c.AQUA, ms=6, mec=c.BG, mew=1.2, zorder=5)
    if i % 1 == 0 and cr > 9000:
        ax.annotate(f"{cr:,.0f} cm⁻¹ · {1e7 / cr:,.0f} nm", (0, cr), xytext=(-8, 0), textcoords="offset points",
                    color=c.AQUA, fontsize=8.4, va="center", ha="right",
                    bbox=dict(boxstyle="round,pad=0.18", fc=c.BG, ec="none", alpha=0.82))
ax.text(math.pi, 600, "", color=c.FAINT)
ax.set_rlim(0, 52000)
ax.set_rticks([])
ax.set_xticks(np.linspace(0, 2 * np.pi, 8, endpoint=False))
ax.set_xticklabels(["crest", "", "+π/2", "", "trough", "", "−π/2", ""], color=c.MUTED, fontsize=10)
ax.grid(False)
ax.spines["polar"].set_visible(False)
ax.text(np.radians(205), 47500, f"outer edge of the list\n{math.exp(hi):,.0f} cm⁻¹", color=c.FAINT, fontsize=9, ha="center")
ax.text(np.radians(160), 2600, f"inner edge\n{math.exp(lo):,.0f} cm⁻¹", color=c.FAINT, fontsize=8.5, ha="center")

# ---------------- right: lambda(k) with every scan peak
bx = fig.add_axes([0.63, 0.46, 0.33, 0.255])
kk = np.linspace(5, 60, 600)
bx.plot(kk, np.exp(2 * np.pi / kk), color=c.MUTED, lw=1.3)
scan, _ = c.observed_scan(160)
d = scan.deltaD.to_numpy()
ks = scan.k.to_numpy()
pk, _ = find_peaks(d)
_top = pd.read_csv(c.ART / "primary_largest_maxima.csv")
NULL_MAX_160 = float(_top[(_top.bins == 160) & (_top["rank"] == 1)].scan_max.iloc[0])  # largest of 20M null maxima
sel = [i for i in pk if d[i] > NULL_MAX_160]
for i in sel:
    lk = math.exp(2 * math.pi / ks[i])
    big = abs(ks[i] - k) < 0.1
    bx.plot(ks[i], lk, "o", ms=4 + 0.045 * d[i], color=c.AQUA if big else c.BLUE, mec=c.BG, mew=1, zorder=4,
            alpha=1 if big else 0.85)
    bx.text(ks[i] + (1.2 if not big else 1.4), lk + (0.03 if not big else -0.19),
            f"k {ks[i]:.2f} → ×{lk:.4f}\nΔD {d[i]:.0f}", color=c.AQUA if big else c.MUTED, fontsize=8.6,
            fontweight="semibold" if big else "normal", va="bottom", ha="left")
bx.set_xlim(5, 60)
bx.set_ylim(1.0, 2.25)
bx.set_xlabel("log-frequency k")
bx.set_ylabel("ratio per cycle  λ = e^(2π/k)")
bx.grid(color=c.GRID, lw=0.6)
fig.text(0.63, 0.80, "λ is fixed by k alone", color=c.FG, fontsize=14, fontweight="semibold")
fig.text(0.63, 0.785,
         "Points: every peak of the observed 160-bin scan that exceeds the largest of 20,000,000\n"
         f"Poisson null maxima (ΔD > {NULL_MAX_160:.1f}); size ∝ ΔD. k = 31.33 is the tallest, not the only one.",
         color=c.MUTED, fontsize=9.6, va="top", linespacing=1.5)

# ---------------- right: linear ladder
cx = fig.add_axes([0.63, 0.205, 0.33, 0.12])
cx.set_xlim(4500, 52000)
cx.set_ylim(-1.2, 2.6)
cx.axhline(0, color=c.GRID, lw=1)
for a, b in zip(crests[:-1], crests[1:]):
    xs = np.linspace(a, b, 60)
    hgt = 0.35 + 1.6 * (b - a) / (crests[-1] - crests[-2])
    cx.plot(xs, hgt * np.sin(np.pi * (xs - a) / (b - a)), color=c.AQUA, lw=1.2, alpha=0.8)
for cr in crests:
    cx.plot([cr, cr], [-0.18, 0.18], color=c.AQUA, lw=1.8)
cx.text(crests[-2] + 600, 2.1, "×1.2221", color=c.AQUA, fontsize=9.5)
cx.text(crests[0], 1.1, "×1.2221", color=c.AQUA, fontsize=8, ha="left")
cx.set_yticks([])
cx.spines["left"].set_visible(False)
cx.set_xlabel("crest wavenumber σ (cm⁻¹), linear axis")
cx.set_xticks([10000, 20000, 30000, 40000, 50000])
cx.set_xticklabels(["10,000", "20,000", "30,000", "40,000", "50,000"])
fig.text(0.63, 0.392, "Equal steps in ln σ, growing steps in σ", color=c.FG, fontsize=14, fontweight="semibold")
fig.text(0.63, 0.377,
         f"The ten crests in the list run from {crests[0]:,.0f} to {crests[-1]:,.0f} cm⁻¹ ({1e7 / crests[0]:,.0f}–{1e7 / crests[-1]:,.0f} nm).\n"
         "Each gap is 22% wider than the one before; on the spiral they are all one turn.",
         color=c.MUTED, fontsize=9.6, va="top", linespacing=1.5)

lam_lo, lam_hi = math.exp(2 * math.pi / (k + 0.0318 / 2)), math.exp(2 * math.pi / (k - 0.0318 / 2))
fig.text(0.63, 0.15,
         f"Precision. k sits on a grid of spacing 0.0318, so λ = {lam:.4f} ± {abs(lam_hi - lam_lo) / 2:.4f}.\n"
         f"Gaussian baselines up to 0.108 in ln σ keep the best k at 31.29–31.39 (λ = {math.exp(2*math.pi/31.39):.4f}–{math.exp(2*math.pi/31.29):.4f});\n"
         "wider ones, and every polynomial baseline, move the maximum to k ≈ 7.8–11.\n"
         f"The dominant reference's lines alone peak at k = 31.14 (λ = {math.exp(2*math.pi/31.14):.4f}).",
         color=c.MUTED, fontsize=9.2, va="top", linespacing=1.55)
fig.text(0.63, 0.048, "Retrospective: k is the maximum of a scan of these same lines.", color=c.ORANGE, fontsize=10)
c.footnote(fig,
           f"Spiral: r = σ, θ = k ln σ + φ with k = {k:.10f}, φ = {phi:.4f} rad (canonical 160-bin fit). Path colour and width: observed ÷ expected line density along ln σ "
           "(expected = μ0, smoothed 0.012 in ln σ, display only). Dots: the 9,447 lines, radius jittered ±0.6% for visibility.\n"
           "Peaks: canonical observed scan (2,500 k values, 0.5–80). Largest null maximum and sensitivity values from validation/extreme_tail_20m/artifacts "
           "(primary_largest_maxima.csv, sensitivity_baselines.csv, sensitivity_subsets.csv). Wavelengths are 10⁷/σ (vacuum).",
           y=0.008, x=0.03, size=7.6)
c.save(fig, "fig2_multiplicative_spiral")
