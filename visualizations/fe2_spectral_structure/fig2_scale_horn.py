"""Figure 2. A horn made of spectral lines: exact recurrence would make every segment an enlargement of the last."""

import numpy as np
from matplotlib.patches import Ellipse

from fe2 import K, LAM, PERIOD, Spectrum, windows
from style import *

S, H = Spectrum(), 0.018                                 # H: kernel width in ln(wavenumber)
W = windows(S)
fig = canvas("If the pattern repeats by a ratio, the spectrum has a vanishing point",
             "Each ring is one Fe II line, placed at its wavenumber. The ring's radius is wavenumber × local line density over background, "
             "so an exact repeat is an exact enlargement.")
ax = bare(axes(fig, 0, 0, 16, 10))
ax.set_xlim(0, 16), ax.set_ylim(0, 10)
AX0, UNIT, YC, CONE, TILT = 0.95, 14.0 / 50000, 5.86, 0.122, 0.30
px = lambda nu: AX0 + UNIT * np.asarray(nu)
rad = lambda nu, g: CONE * UNIT * 1.0 * np.asarray(nu) * g   # inches

# ---- one ring per line
nu = np.exp(np.sort(S.x))
R = rad(nu, S.relative_density(np.log(nu), h=H))
front, back = Light(16, 10, 240), Light(16, 10, 240)
for lo, hi, buf in ((-np.pi / 2, np.pi / 2, front), (np.pi / 2, 3 * np.pi / 2, back)):
    n = 1500
    t = lo + (hi - lo) * (np.arange(n) + 0.5) / n
    for i in range(0, len(nu), 400):
        r = R[i:i + 400, None]
        buf.points(px(nu[i:i + 400])[:, None] - TILT * r * np.cos(t), YC + r * np.sin(t), np.repeat(r / n, n, axis=1).ravel() * 240)
img = screen(glow_image(front, ["#000000", "#45423f", "#b3ab99", "#fffaf0"], 1.6, 0.5),
             glow_image(back, ["#000000", "#1a2236", "#465372", "#8d9cbf"], 1.6, 0.5) * 0.8, np.full((2400, 3840, 3), rgb(BG)))
ax.imshow(img, extent=(0, 16, 0, 10), origin="lower", interpolation="bilinear", zorder=1, aspect="auto")

# ---- fitted recurrence: rings at the crests and the exactly self-similar outline
crests = [w["n"] for w in W]
crests = [crests[0] - 1] + crests
g_fit = np.exp(S.amp) / np.mean(np.exp(S.amp * np.cos(np.linspace(0, 2 * np.pi, 1000))))
norm = np.mean(np.exp(S.amp * np.cos(np.linspace(0, 2 * np.pi, 1000))))
v = np.exp(np.linspace(np.log(700), S.hi, 6000))
out = rad(v, np.exp(S.amp * np.cos(K * np.log(v) - S.phase)) / norm)
inside = v >= np.exp(S.lo)
for sgn in (1, -1):
    ax.plot(px(v[inside]), YC + sgn * out[inside], color=FIT, lw=1.8, zorder=4, path_effects=halo(3.2))
    ax.plot(px(v[~inside]), YC + sgn * out[~inside], color=FIT, lw=1.0, alpha=0.55, zorder=4, ls=(0, (2, 2)))
    ax.plot([px(0), px(np.exp(S.hi))], [YC, YC + sgn * rad(np.exp(S.hi), g_fit)], color=FIT, lw=0.7, alpha=0.6, zorder=3)
ax.plot([px(0)], [YC], "o", ms=5, color=FIT, zorder=5)
ax.text(px(0), YC - 0.28, "0 cm⁻¹", ha="center", fontsize=9.8, color=INK2)
note(ax, px(0) - 0.35, YC + 0.85, "Vanishing point: ln ν → −∞.\nDashed: no lines in the file\nbelow 5,721 cm⁻¹.", va="center", fontsize=9.6)

ax.text(0.6, 8.05, "ln ν → ln ν + 2π/k    ⇔    ν → λν", fontsize=17, color=INK)
ax.text(0.6, 7.68, "k = 31.3265,  λ = exp(2π/k) = 1.2221  (95% bootstrap interval 1.2209 – 1.2235)", fontsize=11, color=INK2)
arc_y = 3.42
for i, n in enumerate(crests):
    c = np.exp(S.crest(n))
    r = rad(c, g_fit)
    ax.add_patch(Ellipse((px(c), YC), 2 * TILT * r, 2 * r, fc="none", ec=FIT, lw=1.6, zorder=5))
    ax.plot([px(c)] * 2, [YC - r, arc_y + 0.02], color=FIT, lw=0.5, alpha=0.55, zorder=2)
    if n < crests[-1]:
        d = np.exp(S.crest(n + 1))
        t = np.linspace(0, np.pi, 60)
        w2 = (px(d) - px(c)) / 2
        ax.plot(px(c) + w2 * (1 - np.cos(t)), arc_y - 0.42 * w2 * np.sin(t), color=FIT, lw=1.3, zorder=4)
        if w2 > 0.36:
            ax.text(px(c) + w2, arc_y - 0.42 * w2 - 0.17, "×1.2221", ha="center", fontsize=8.5 + 2.2 * min(w2, 1.0), color=INK)
    if i >= 2:
        ax.text(px(c), arc_y + 0.08 + 0.0, f"{c:,.0f}", ha="center", fontsize=9, color=INK2, path_effects=halo(3))
ax.text(px(np.exp(S.hi)) + 0.02, arc_y - 0.17, "crest, cm⁻¹", fontsize=9.2, color=INK3, ha="right")

# ---- the segments, each divided by λ^m so that all have one size
y0, sw = 1.72, 1.42
ax.text(0.6, 2.58, "Shrink segment m by λᵐ and all should match: eight of ten bulge at the crest, two do not", fontsize=13, fontweight="semibold")
for j, w in enumerate(W):
    cx = 0.6 + sw * (j + 0.5) + 0.045 * j
    th = np.linspace(-np.pi, np.pi, 500)
    ell = w["crest"] + th / K
    ok = ell <= S.hi
    xs = cx + th / (2 * np.pi) * sw
    base = 0.36 * np.exp(th / K)
    d = S.relative_density(ell[ok], h=H)
    ax.fill_between(xs[ok], y0 - base[ok] * d, y0 + base[ok] * d, color=OBSERVED, alpha=0.80, lw=0, zorder=3)
    f = np.exp(S.amp * np.cos(th)) / norm
    for sgn in (1, -1):
        ax.plot(xs, y0 + sgn * base * f, color=FIT, lw=1.7, zorder=4, path_effects=halo(3))
    A, se = np.hypot(w["cos"], w["sin"]), np.sqrt(np.trace(w["cov"]) / 2)
    ax.text(cx, 0.93, f"÷λ{str(j).translate(str.maketrans('0123456789', '⁰¹²³⁴⁵⁶⁷⁸⁹'))}", ha="center", fontsize=10.5, color=INK2)
    ax.text(cx, 0.68, f"{w['cos']:+.2f} ± {np.sqrt(w['cov'][0, 0]):.2f}".replace("-0.00", "0.00").replace("-", "−"), ha="center", fontsize=10.5,
            color=INK, fontweight="semibold" if w["cos"] > 2 * np.sqrt(w["cov"][0, 0]) else "normal")
key(fig, ["observed", "fit"], y=0.28)
ax.text(15.4, 0.28, f"Numbers: in-phase amplitude of each segment ± 1 s.e. (whole spectrum: {S.amp:.2f})", fontsize=9.8, color=INK2, ha="right", va="center")
save(fig, "fig2_scale_horn")
