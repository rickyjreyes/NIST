"""Figure 3. The logarithm as a mirror; background, harmonic and remainder; the frequency landscape."""

import numpy as np
from matplotlib.collections import LineCollection

from fe2 import K, LAM, PERIOD, Spectrum, etv, windows
from style import *

S = Spectrum()
W = windows(S)
r = S.r
H = 13.6
fig = canvas("A logarithm turns equal ratios into equal steps, and a step into a frequency",
             "Every Fe II line is a ray: up from its wavenumber, reflected by the curve ln ν. Uneven gold crests become an even ladder.", h=H)
ax = bare(axes(fig, 0, 0, 16, H))
ax.set_xlim(0, 16), ax.set_ylim(0, H)

# ------------------------------------------------------------------ mirror
MX0, MX1, MY0, MY1 = 0.75, 6.75, 6.25, 11.72
nux = lambda nu: MX0 + (np.asarray(nu) - 3000) / (S.hi_nu - 3000) * (MX1 - MX0)
S.hi_nu = float(np.exp(S.hi))
elly = lambda ell: MY0 + (np.asarray(ell) - S.lo) / (S.hi - S.lo) * (MY1 - MY0)
OUT = 7.25
x = np.sort(S.x)
warm_sel = np.cos(K * x - S.phase) > 0
warm, cool = Light(16, H, 240), Light(16, H, 240)
d = 1 / 480
for sel, buf in ((warm_sel, warm), (~warm_sel, cool)):
    vx, hy = nux(np.exp(x[sel])), elly(x[sel])
    up = np.arange(MY0 - 0.12, MY1, d)
    for i in range(0, len(vx), 800):
        X, Y = np.broadcast_arrays(vx[i:i + 800, None], up)
        keep = Y <= hy[i:i + 800, None]
        buf.points(X[keep], Y[keep], 0.75)
        side = np.arange(MX0, OUT, d)
        Y, X = np.broadcast_arrays(hy[i:i + 800, None], side)
        keep = X >= vx[i:i + 800, None]
        buf.points(X[keep], Y[keep])
nx, ny = int(16 * 240), int(H * 240)
img = screen(glow_image(warm, ["#000000", "#4d2f07", "#b9830d", "#ffe7b0"], 0.12, 0.3),
             glow_image(cool, ["#000000", "#131e35", "#3a5688", "#b9cdf0"], 0.12, 0.3), np.full((ny, nx, 3), rgb(BG)))
ax.imshow(img, extent=(0, 16, 0, H), origin="lower", interpolation="bilinear", zorder=1, aspect="auto")
g = np.linspace(S.lo, S.hi, 800)
ax.plot(nux(np.exp(g)), elly(g), color="#ffffff", lw=2.4, zorder=6, path_effects=halo(5))
ax.text(nux(27000) - 0.35, elly(np.log(27000)) + 0.32, "ln ν", fontsize=15, ha="right", zorder=7)
for v in (10000, 20000, 30000, 40000, 50000):
    ax.text(nux(min(v, S.hi_nu)), MY0 - 0.36, f"{v:,}", ha="center", fontsize=9.5, color=INK2)
ax.text((MX0 + MX1) / 2, MY0 - 0.62, "wavenumber ν (cm⁻¹), linear scale; gold ticks: crests of the fitted harmonic", ha="center", fontsize=9.8, color=INK2)
crest_l = [S.crest(n) for n in range(W[0]["n"] - 1, 60) if S.lo < S.crest(n) < S.hi]
for c in crest_l:
    ax.plot([nux(np.exp(c))] * 2, [MY0 - 0.17, MY0 - 0.04], color=FIT, lw=2.2, zorder=6)

# ------------------------------------------------------------------ decomposition along the ln axis
cols = {"obs": (7.45, 9.35), "bg": (9.65, 11.1), "harm": (11.4, 12.7), "dial": (12.7, 13.45), "rest": (13.7, 15.3)}
for c in crest_l:
    ax.fill_between([OUT, cols["rest"][1]], elly(c) - 0.13, elly(c) + 0.13, color=FIT, alpha=0.085, lw=0, zorder=2)
heads = {"obs": "Observed density\n(log scale)", "bg": "Smooth background", "harm": "Fitted harmonic", "rest": "What is left"}
for k_, t in heads.items():
    ax.text(cols[k_][0], MY1 + 0.16, t, fontsize=10.5, fontweight="semibold", va="bottom", linespacing=1.25)
yl = elly(r.ell)
logd, logb = np.log(np.maximum(r.y, 0.5)), np.log(S.mu0)
lo_, span = np.log(0.5) - 0.02, max(logd.max(), logb.max()) - np.log(0.5) + 0.05
sx = lambda key_, v: cols[key_][0] + (v - lo_) / span * (cols[key_][1] - cols[key_][0])
hbar = yl[1] - yl[0]
ax.barh(yl, sx("obs", logd) - cols["obs"][0], left=cols["obs"][0], height=0.72 * hbar, color=OBSERVED, alpha=0.9, lw=0, zorder=4)
ax.plot(sx("obs", logb), yl, color="#ffffff", lw=1.4, ls=(0, (4, 2.5)), zorder=5, path_effects=halo(3))
ax.fill_betweenx(yl, cols["bg"][0], cols["bg"][0] + (sx("obs", logb) - cols["obs"][0]) * 0.74, color="#59617a", alpha=0.55, lw=0, zorder=3)
ax.plot(cols["bg"][0] + (sx("obs", logb) - cols["obs"][0]) * 0.74, yl, color="#ffffff", lw=1.4, ls=(0, (4, 2.5)), zorder=4)
hs = 0.62                                               # inches per unit of ln(density), shared by harmonic and remainder
fine = np.linspace(S.lo, S.hi, 1500)
hc, rc = 12.05, 14.5
harm = S.amp * np.cos(K * fine - S.phase)
ax.fill_betweenx(elly(fine), hc, hc + hs * harm, color=FIT, alpha=0.35, lw=0, zorder=4)
ax.plot(hc + hs * harm, elly(fine), color=FIT, lw=2.0, zorder=5)
rest = logd - np.log(S.mu1)
ax.barh(yl, hs * rest, left=rc, height=0.72 * hbar, color=OBSERVED, alpha=0.75, lw=0, zorder=4)
for c0 in (hc, rc):
    ax.plot([c0] * 2, [MY0, MY1], color=INK3, lw=0.6, zorder=3)
    ax.plot([c0, c0 + hs], [MY0 - 0.12] * 2, color=INK2, lw=1.0)
    ax.text(c0 + hs / 2, MY0 - 0.36, "×e", ha="center", fontsize=9.5, color=INK2)
ax.text((cols["dial"][0] + cols["dial"][1]) / 2, MY1 + 0.16, "Phase\nper step", fontsize=10.5, fontweight="semibold", ha="center", va="bottom", linespacing=1.25)
for w in W:                                             # dial: arrow up = in phase with the whole-spectrum fit
    cx, cy, R = (cols["dial"][0] + cols["dial"][1]) / 2, elly(w["crest"]), 0.20
    t = np.linspace(0, 2 * np.pi, 80)
    ax.fill(cx + R * np.cos(t), cy + R * np.sin(t), fc=BG, ec=INK3, lw=0.7, zorder=5)
    amp, se = np.hypot(w["cos"], w["sin"]), np.sqrt(np.trace(w["cov"]) / 2)
    ang = np.arctan2(w["sin"], w["cos"])
    dash = amp < 2 * se
    L = R * min(1, amp / 0.5)
    if dash:
        ax.plot([cx], [cy], "o", ms=3.2, mfc="none", mec=INK2, mew=0.9, zorder=6)
    else:
        ax.annotate("", (cx + L * np.sin(ang), cy + L * np.cos(ang)), (cx, cy), zorder=6,
                    arrowprops=dict(arrowstyle="-|>,head_width=0.16,head_length=0.26", color=OBSERVED, lw=1.5, shrinkA=0, shrinkB=0))
ax.text((cols["dial"][0] + cols["dial"][1]) / 2, MY0 - 0.36, "up: in phase", ha="center", fontsize=9.5, color=INK2)

# ------------------------------------------------------------------ landscape
kg = etv.K_GRID
widths = np.sort(np.append(np.geomspace(2, 40, 110), 6.0))    # Gaussian background width in bins; 6 = frozen
D = etv.Scanner(r.ell).scan(np.repeat(r.y[None], len(widths), 0),
                            np.vstack([etv.baseline_of(r.y, s).ravel() for s in widths]), curves=True)[-1]
frozen = int(np.argmin(np.abs(widths - 6.0)))
assert abs(D[frozen].max() - S.obs[160]) < 1e-3
GX0, GW, SHIFT, GY0, DEPTH, HS = 1.0, 11.2, 2.3, 1.05, 1.95, 2.0 / 1350
u = np.log(widths / widths[0]) / np.log(widths[-1] / widths[0])
xof = lambda k_, q: GX0 + k_ / 80 * GW + SHIFT * q
yof = lambda h, q: GY0 + DEPTH * q + HS * h
cm = ramp("#1a2338", "#34466e", "#7189b8", "#dfe3ea", "#ffffff")
for i in range(len(widths) - 1, -1, -1):
    X, Y = xof(kg, u[i]), yof(D[i], u[i])
    ax.fill_between(X, yof(0, u[i]) - 0.02, Y, color=BG, lw=0, zorder=10 + (len(widths) - i) * 0.01, rasterized=True)
    seg = np.stack([np.column_stack([X[:-1], Y[:-1]]), np.column_stack([X[1:], Y[1:]])], axis=1)
    lc = LineCollection(seg, colors=cm(np.clip(0.5 * (D[i][1:] + D[i][:-1]) / 700, 0, 1) ** 0.6), lw=0.8, zorder=10.005 + (len(widths) - i) * 0.01, rasterized=True)
    ax.add_collection(lc)
    if i == frozen:
        ax.plot(X, Y, color=INK, lw=1.9, zorder=10.006 + (len(widths) - i) * 0.01)
j = int(np.argmin(np.abs(kg - K)))
ax.plot(xof(K, u), yof(D[:, j], u), color=FIT, lw=2.6, zorder=14, path_effects=halo(4))
ax.text(0.6, 5.28, "The frequency landscape", fontsize=13, fontweight="semibold")
ax.text(3.45, 5.28, "Height: fit improvement ΔD at every tested k (160 bins). Depth: how smooth the background is required to be.", fontsize=10.5, color=INK2)
for kt in (0, 10, 20, 30, 40, 50, 60, 70, 80):
    ax.text(xof(kt, 0), GY0 - 0.24, str(kt), ha="center", fontsize=9.5, color=INK2, zorder=15)
ax.text(xof(40, 0), GY0 - 0.47, "log-frequency k", ha="center", fontsize=10.5, color=INK2, zorder=15)
for wt, lab in ((widths[0], f"{widths[0] * S.width:.2f}"), (6, f"{6 * S.width:.2f} (frozen)"), (15, f"{15 * S.width:.2f}"), (40, f"{40 * S.width:.2f}")):
    q = np.log(wt / widths[0]) / np.log(widths[-1] / widths[0])
    ax.text(xof(80, q) + 0.14, yof(0, q), lab, fontsize=9.5, color=INK if wt == 6 else INK2, va="center", zorder=15)
ax.text(15.4, yof(0, 1) + 0.24, "background width\nin ln ν (s.d.)", fontsize=9.8, color=INK2, va="bottom", ha="right", linespacing=1.3)
top = np.unravel_index(np.argmax(D), D.shape)
xt, yt = xof(kg[top[1]], u[top[0]]), yof(D[top], u[top[0]])
note(ax, xt + 0.42, yt - 0.02, f"k = {kg[top[1]]:.1f} overtakes once the background\nis smoother than about 0.12", va="top", color=INK, zorder=20)
cross = widths[np.argmax(D[:, kg < 15].max(1) > D[:, j])] * S.width
steady = D[widths * S.width > 0.09, j]
e = int(np.argmin(np.abs(widths - 34)))
note(ax, xof(K, u[e]) + 0.38, yof(D[e, j], u[e]) + 0.60, f"k = {K:.2f}: between {steady.min():.0f} and {steady.max():.0f}\nfor every width above 0.09", va="center", color=INK, zorder=20)
ax.plot([xof(K, u[e]) + 0.33, xof(K, u[e]) + 0.04], [yof(D[e, j], u[e]) + 0.50, yof(D[e, j], u[e]) + 0.06], color=INK2, lw=0.8, zorder=20)
ax.text(15.4, 1.02, "Ivory curve: the frozen analysis,\npeak ΔD 315.7", fontsize=9.8, color=INK2, ha="right", va="top", linespacing=1.4)
key(fig, ["observed", "fit"], y=0.25)
ax.plot([5.32, 5.66], [0.25] * 2, color="#ffffff", lw=1.5, ls=(0, (3, 2)))
ax.text(5.76, 0.25, "Smooth background", fontsize=9.8, color=INK2, va="center")
save(fig, "fig3_log_mirror")
print("crossover width", cross, "ridge range beyond 0.09:", D[widths * S.width > 0.09, j].min(), D[:, j].max())
