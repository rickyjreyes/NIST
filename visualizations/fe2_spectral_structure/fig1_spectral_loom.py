"""Figure 1. Every transition as a thread: from its place in the spectrum to its folded phase."""

import numpy as np
from scipy.ndimage import gaussian_filter1d

from fe2 import K, LAM, Spectrum
from style import *

S = Spectrum()
x = np.sort(S.x)
turn = (K * x - S.phase) / (2 * np.pi) + 0.5          # integer part: window; fraction: phase
win, frac = np.floor(turn).astype(int), turn % 1.0
crest_half = np.abs(frac - 0.5) < 0.25

fig = canvas("Each line looks accidental. Folded together, they are not evenly spread",
             f"All 9,447 Fe II lines in the catalogue file. The axis is cut every factor λ = exp(2π/k) = {LAM:.4f} "
             "and the pieces are laid on top of one another.")
ax = bare(axes(fig, 0, 0, 16, 10))
ax.set_xlim(0, 16), ax.set_ylim(0, 10)
X0, X1 = 0.75, 15.25
top_x = lambda ell: X0 + (np.asarray(ell) - S.lo) / (S.hi - S.lo) * (X1 - X0)
bot_x = lambda f: X0 + np.asarray(f) * (X1 - X0)
BAR0, BAR1, FOLD, PILE = 7.62, 8.18, 3.75, 1.28       # inches

# ---- the pile: one dot per line, two dots per row of a column
COLS, PITCH = 144, 0.05
col = np.minimum((frac * COLS).astype(int), COLS - 1)
order = np.lexsort((x, col))
rank = np.empty(len(x), int)
rank[order] = np.arange(len(x)) - np.searchsorted(col[order], np.arange(COLS))[col[order]]
height = lambda n: PILE + PITCH * np.asarray(n) / 2
dot_x, dot_y = bot_x((col + 0.27 + 0.46 * (rank % 2)) / COLS), PILE + PITCH * (rank // 2 + 0.5)

# ---- threads: smooth path to the folded phase, then straight down onto the line's own dot
step = 1 / 640                                          # one light sample per 1/640 inch of height
s = np.arange(0, 1, step / (BAR0 - FOLD))
ease = s ** 3 * (10 - 15 * s + 6 * s * s)
warm, cool = Light(16, 10, 240), Light(16, 10, 240)
for sel, buf in ((crest_half, warm), (~crest_half, cool)):
    a, b, d = top_x(x[sel])[:, None], dot_x[sel][:, None], dot_y[sel]
    for i in range(0, len(a), 600):
        q = slice(i, i + 600)
        buf.points(a[q] + (b[q] - a[q]) * ease, np.broadcast_to(BAR0 - (BAR0 - FOLD) * s, (len(a[q]), len(s))))
        fall = np.arange(PILE, FOLD, step)
        yy, xx = np.broadcast_arrays(fall, b[q])
        keep = yy > d[q][:, None] + 0.02
        buf.points(xx[keep], yy[keep])
img = screen(glow_image(warm, ["#000000", "#5a3608", "#c98f0c", "#ffe7b0"], 0.10, 0.6),
             glow_image(cool, ["#000000", "#16233d", "#3f5f93", "#b9cdf0"], 0.10, 0.6), np.full((2400, 3840, 3), rgb(BG)))
ax.imshow(img, extent=(0, 16, 0, 10), origin="lower", interpolation="bilinear", zorder=1, aspect="auto")

# ---- the spectrum as catalogued
ax.vlines(top_x(x), BAR0, BAR1, color=OBSERVED, lw=0.35, alpha=0.40, rasterized=True, zorder=3)
for n in range(win.min(), win.max() + 2):
    c = (S.phase + 2 * np.pi * (n - 0.5)) / K
    if S.lo < c < S.hi:
        ax.plot([top_x(c)] * 2, [BAR0, BAR1 + 0.09], color=BG, lw=3.2, zorder=4, solid_capstyle="butt")
        ax.plot([top_x(c)] * 2, [BAR0, BAR1 + 0.09], color=FIT, lw=1.1, zorder=5, solid_capstyle="butt")
for v in (6000, 8000, 10000, 15000, 20000, 30000, 40000, 50000):
    ax.text(top_x(np.log(v)), BAR1 + 0.17, f"{v:,}", ha="center", fontsize=9.8, color=INK2)
ax.text(X0, BAR1 + 0.46, "Wavenumber (cm⁻¹), logarithmic. Gold marks: where the axis is cut", fontsize=9.8, color=INK2)

for sel, c in ((crest_half, "#f6e7c4"), (~crest_half, "#a9b8d4")):
    ax.scatter(dot_x[sel], dot_y[sel], s=6.2, color=c, lw=0, rasterized=True, zorder=6)

# expected pile from the smooth background, and with the fitted harmonic (summed over all windows)
g = np.linspace(S.lo, S.hi, 800001)
gf = ((K * g - S.phase) / (2 * np.pi) + 0.5) % 1
bg = S.background(g) * (g[1] - g[0])
harm = np.exp(np.interp(g, S.r.ell, np.log(S.mu1 / S.mu0)))
fine = 1450
bins, m = np.linspace(0, 1, fine + 1), (np.arange(fine) + 0.5) / fine
smooth = gaussian_filter1d(np.histogram(gf, bins, weights=bg)[0] * fine / COLS, 8, mode="wrap")
fitted = gaussian_filter1d(np.histogram(gf, bins, weights=bg * harm)[0] * fine / COLS, 8, mode="wrap")
ax.plot(bot_x(m), height(smooth), color="#ffffff", lw=1.7, ls=(0, (5, 3)), zorder=8, path_effects=halo(4))
ax.plot(bot_x(m), height(fitted), color=FIT, lw=3.0, zorder=8, path_effects=halo(5.5))

# ---- read-out under the pile
ax.plot([X0, X1], [PILE - 0.03] * 2, color=INK3, lw=0.7)
half = (m > 0.25) & (m < 0.75)
expected = float(smooth[half].sum() / smooth.sum() * len(x))
inside = int(crest_half.sum())
ax.plot([bot_x(0.25) + 0.04] * 2 + [bot_x(0.75) - 0.04] * 2, [PILE - 0.10, PILE - 0.19, PILE - 0.19, PILE - 0.10], color=INK2, lw=0.9)
ax.text(bot_x(0.5), PILE - 0.40, f"half a step around the fitted crest: {inside:,} lines, {expected:,.0f} expected from the smooth background",
        ha="center", fontsize=11.5, fontweight="medium")
left = int((frac < 0.25).sum())
exp_left = float(smooth[m < 0.25].sum() / smooth.sum() * len(x))
for f, n, e in ((0.125, left, exp_left), (0.875, len(x) - inside - left, len(x) - expected - exp_left)):
    ax.text(bot_x(f), PILE - 0.40, f"{n:,} lines, {e:,.0f} expected", ha="center", fontsize=10.5, color=INK2)
key(fig, ["observed", "fit"])
ax.plot([5.32, 5.66], [0.32] * 2, color="#ffffff", lw=1.7, ls=(0, (3, 2)))
ax.text(5.76, 0.32, "Smooth background alone", fontsize=9.8, color=INK2, va="center")
ax.text(X1, 0.32, "k was chosen from these same lines, so some excess at the crest is guaranteed.",
        fontsize=9.8, color=INK2, ha="right", va="center")
save(fig, "fig1_spectral_loom")
print(inside, round(expected))
