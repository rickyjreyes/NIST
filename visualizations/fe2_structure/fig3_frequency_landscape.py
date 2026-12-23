"""Figure 3. Logarithmic coordinate transformation and the frequency landscape.

Top: the observed scan statistic dDelta(k) recomputed for Gaussian baseline widths of
3-14 bins (160 bins), a surface over (k, width). Bottom: the frozen decomposition of the
160-bin ln-wavenumber counts into smooth background, fitted harmonic and what remains.
"""

import math

import numpy as np
import matplotlib.pyplot as plt
from matplotlib import cm
from matplotlib.colors import LinearSegmentedColormap, Normalize, LightSource

import common as c
import landscape

c.style()
sig, kg, dD = landscape.compute()
r = c.resolution()
h = c.harmonic_fit()
k, phi, A = c.K_REF, h["phi"], h["A"]

fig = plt.figure(figsize=(17, 15))
c.title(fig, "Where k = 31.33 lives in the frequency landscape",
        "Top: the scan statistic ΔD(k) for the same 9,447 lines, recomputed with smooth backgrounds from narrow (front) to wide (back).\n"
        "Bottom: what the frozen fit does to the ln-wavenumber counts: background, a single fitted harmonic, and the structure left over.")

# ------------------------------------------------------------------ surface
ax = fig.add_axes([-0.04, 0.40, 0.86, 0.52], projection="3d")
ax.set_facecolor(c.BG)
KMAX = 55.0
m = kg <= KMAX
K, S = np.meshgrid(kg[m][::2], sig)
Z = dD[:, m][:, ::2]
cmap = LinearSegmentedColormap.from_list("land", ["#0b1d3a", "#123f7a", "#1f6fd1", "#5aa0f0", "#f0a060", "#ff7a2a"])
norm = Normalize(0, 520)
ls = LightSource(azdeg=300, altdeg=35)
rgb = ls.shade(np.clip(Z, 0, 520), cmap=cmap, norm=norm, vert_exag=0.02, blend_mode="soft")
ax.plot_surface(K, S, np.clip(Z, 0, 520), facecolors=rgb, rstride=1, cstride=1, linewidth=0, antialiased=True, shade=False)
# ridge lines across widths at 31.3 and 9.7
for kk, col in ((k, c.AQUA), (9.69, c.GOLD)):
    j = np.argmin(np.abs(kg - kk))
    win = slice(max(j - 6, 0), j + 7)
    zr = np.array([dD[i, win].max() for i in range(len(sig))])
    kr = np.array([kg[win][dD[i, win].argmax()] for i in range(len(sig))])
    ax.plot(kr, sig, np.clip(zr, 0, 520) + 6, color=col, lw=2.2, zorder=10)
# frozen row
i6 = int(np.where(sig == 6.0)[0][0])
ax.plot(kg[m], np.full(m.sum(), 6.0), np.clip(dD[i6, m], 0, 520) + 4, color="white", lw=1.6, zorder=11)
ax.plot([k], [6.0], [dD[i6, np.argmin(np.abs(kg - k))] + 30], "v", color="white", ms=9, zorder=12)
ax.text(k, 6.0, dD[i6].max() + 70, "frozen setting\nσ_B = 6 bins, k = 31.33\nΔD = 315.7", color="white", fontsize=9.5, ha="center", zorder=13)
ax.text(9.69, 14.6, 540, "k ≈ 9.7 ridge\n(ΔD up to 827, clipped)", color=c.GOLD, fontsize=9.5, ha="center")
ax.set_xlim(0, KMAX)
ax.set_ylim(3, 14)
ax.set_zlim(0, 560)
ax.view_init(elev=27, azim=-62)
ax.set_box_aspect((2.6, 1.0, 0.70), zoom=1.38)
ax.set_xlabel("log-frequency k", labelpad=12)
ax.set_ylabel("baseline width σ_B (bins)", labelpad=10)
ax.set_zlabel("ΔD", labelpad=6)
for a in (ax.xaxis, ax.yaxis, ax.zaxis):
    a.set_pane_color((0, 0, 0, 0))
    a._axinfo["grid"]["color"] = (0.2, 0.22, 0.26, 0.6)
    a._axinfo["grid"]["linewidth"] = 0.5
ax.tick_params(colors=c.MUTED, labelsize=9)

tx = 0.785
fig.text(tx, 0.845, "Two ridges, one switch", color=c.FG, fontsize=14, fontweight="semibold")
fig.text(tx, 0.825,
         "With narrow backgrounds (3–9 bins)\n"
         "the highest point sits on the aqua ridge\n"
         "at k = 31.29–31.39. From 9.5 bins on\n"
         "the gold ridge at k ≈ 9.7 overtakes it\n"
         "and keeps rising, because a wider\n"
         "background leaves more slow variation\n"
         "for the harmonic to fit.\n\n"
         "The scan maximum therefore depends\n"
         "on a smoothing choice. ΔD values at\n"
         "different widths are not comparable\n"
         "significances.",
         color=c.MUTED, fontsize=10.4, va="top", linespacing=1.55)
fig.text(tx, 0.555, "Frozen choice, documented in the\nprotocol before the 20M run: σ_B = 6.", color=c.FAINT, fontsize=9.5, va="top", linespacing=1.5)

# ------------------------------------------------------------- decomposition
ell = r.ell
x0, x1 = r.edges[0], r.edges[-1]
B = r.baseline
mu0, mu1 = h["mu0"], h["mu1"]
harm = mu1 / mu0
lx = np.linspace(x0, x1, 2000)
harm_fine = np.exp(A * np.cos(k * lx + phi))
harm_fine *= np.mean(harm) / np.mean(np.exp(A * np.cos(k * ell + phi)))

def strip(rect):
    a = fig.add_axes(rect)
    a.set_xlim(x0, x1)
    a.grid(axis="x", color=c.GRID, lw=0.5)
    return a

ns = np.arange(np.ceil((k * x0 + phi) / (2 * np.pi)), np.floor((k * x1 + phi) / (2 * np.pi)) + 1)
crest_x = (2 * np.pi * ns - phi) / k

a1 = strip([0.07, 0.300, 0.70, 0.100])
a1.bar(ell, r.y, width=(x1 - x0) / 160 * 0.9, color="#3a4250")
a1.plot(ell, B, color=c.MUTED, lw=1.6, label="Gaussian background B (σ_B = 6 bins)")
a1.plot(ell, mu0, color=c.BLUE, lw=1.6, ls="--", label="μ0 = B × linear drift")
a1.set_ylabel("lines per bin")
a1.legend(frameon=False, fontsize=9, loc="upper left", labelcolor=c.MUTED)
a1.set_xticklabels([])
top = a1.secondary_xaxis("top", functions=(np.exp, np.log))
ticks = [6000, 8000, 10000, 15000, 20000, 30000, 40000, 50000]
top.set_xticks(ticks)
top.set_xticklabels([f"{t:,}" for t in ticks], fontsize=9)
top.set_xlabel("wavenumber σ (cm⁻¹), shown on the logarithmic axis it is analysed in", fontsize=10, labelpad=6)
a1.text(x1, a1.get_ylim()[1] * 0.92, "① counts and smooth background", color=c.FG, fontsize=10.5, ha="right", va="top")

a2 = strip([0.07, 0.185, 0.70, 0.100])
a2.axhline(1, color=c.GRID, lw=1)
a2.plot(ell, r.y / mu0, color=c.MUTED, lw=1.0, marker="o", ms=2.4)
a2.plot(lx, harm_fine, color=c.AQUA, lw=2.0)
for cx_ in crest_x:
    a2.axvline(cx_, color=c.AQUA, lw=0.6, alpha=0.35)
a2.set_ylim(0, 2.6)
a2.set_ylabel("counts ÷ μ0")
a2.set_xticklabels([])
a2.text(x1, 2.5, f"② the harmonic fitted at k = {k:.2f}: A = {A:.3f}, crests every ×{c.RATIO:.4f} (aqua)", color=c.AQUA, fontsize=10.5, ha="right", va="top")

a3 = strip([0.07, 0.070, 0.70, 0.100])
a3.axhline(1, color=c.GRID, lw=1)
res = r.y / mu1
a3.plot(ell, res, color=c.ORANGE, lw=1.0, marker="o", ms=2.4)
a3.set_ylim(0, 2.6)
a3.set_ylabel("counts ÷ μ1")
a3.set_xlabel("ln σ")
pear = float(np.sum((r.y - mu1) ** 2 / mu1) / (len(r.y) - 4))
rr = (r.y - mu1) / np.sqrt(mu1)
acf1 = float(np.corrcoef(rr[:-1], rr[1:])[0, 1])
a3.text(x1, 2.5, f"③ left after the harmonic: variance {pear:.2f}× Poisson, neighbouring bins correlated (lag-1 ≈ {acf1:.2f})",
        color=c.ORANGE, fontsize=10.5, ha="right", va="top")

fig.text(tx, 0.385, "Reading the strips", color=c.FG, fontsize=13, fontweight="semibold")
fig.text(tx, 0.367,
         "① On the ln σ axis the line density\n"
         "rises steeply toward the ultraviolet;\n"
         "the background absorbs that envelope.\n\n"
         "② Dividing it out leaves wiggles of\n"
         "±20–40%. One harmonic captures part\n"
         "of them, not all.\n\n"
         "③ What remains is still 4.3× more\n"
         "variable than Poisson and smooth from\n"
         "bin to bin: correlated structure that\n"
         "the single harmonic does not explain,\n"
         "and that the Poisson null ignores\n"
         "(Figure 5).",
         color=c.MUTED, fontsize=10, va="top", linespacing=1.5)

c.footnote(fig,
           "Surface: canonical scanner (scripts/nist_wct_log_spectral_scan_FIXED.py, unchanged), 160 bins, degree-1 drift, 2,500 k values on 0.5–80 (shown to 55), Gaussian baseline widths 3–14 bins in steps of 0.5; heights clipped at 520. "
           "Reproduces sensitivity_baselines.csv at widths 3–8, 10, 12 to < 1e-8.\n"
           f"Strips: frozen 160-bin fit; μ1 = μ0 × e^(A cos(k ln σ + φ)) with renormalisation, k = {k:.10f}, φ = {phi:.4f} rad. Pearson dispersion and lag-1 autocorrelation of Pearson residuals computed here from the 160 bins "
           "(report: 4.33 and 0.52).",
           y=0.006, x=0.05, size=7.8)
c.save(fig, "fig3_frequency_landscape")
