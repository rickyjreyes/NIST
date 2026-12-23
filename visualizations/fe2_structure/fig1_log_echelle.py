"""Figure 1. Hidden spectral organization: a log-echelle diagram of 9,447 Fe II lines.

The ln(wavenumber) axis is cut into consecutive segments of length 2*pi/k_ref and the
segments are stacked, so a structure that repeats every factor 1.2221 in wavenumber
lines up vertically. Colour behind the lines is observed / expected line density, where
"expected" is the frozen smooth model mu0 (Gaussian baseline sigma = 6 bins, 160 bins,
degree-1 drift, no harmonic). The bottom panel collapses every turn onto one cycle.
"""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, LogNorm
from scipy.ndimage import gaussian_filter

import common as c

c.style()
L = c.lines()
r = c.resolution()
h = c.harmonic_fit()
k, phi, A = c.K_REF, h["phi"], h["A"]
lo, hi = r.edges[0], r.edges[-1]
w = r.edges[1] - r.edges[0]

ell = L.ell.to_numpy()
inten = L["intens_num"].to_numpy()
theta = k * ell + phi                        # model: mu ∝ exp(A cos theta); crest at theta = 2πn
turn = np.floor(theta / (2 * np.pi)).astype(int)
ph = np.mod(theta, 2 * np.pi)
ph_c = np.where(ph > np.pi, ph - 2 * np.pi, ph)  # centre the crest at 0
t0, t1 = turn.min(), turn.max()

# expected density on a fine grid (lines per unit ell) from mu0
g = np.linspace(lo, hi, 400001)
dg = g[1] - g[0]
dens = np.interp(g, r.ell, r.mu0 / w)
gth = k * g + phi
gturn = np.floor(gth / (2 * np.pi)).astype(int)
gph = np.mod(gth, 2 * np.pi)
gph = np.where(gph > np.pi, gph - 2 * np.pi, gph)

NPH = 72
pe = np.linspace(-np.pi, np.pi, NPH + 1)
turns = np.arange(t0, t1 + 1)
obs = np.zeros((len(turns), NPH))
exp_ = np.zeros_like(obs)
for i, t in enumerate(turns):
    obs[i] = np.histogram(ph_c[turn == t], pe)[0]
    exp_[i] = np.histogram(gph[gturn == t], pe, weights=dens[gturn == t] * dg)[0]
# coverage: fraction of each (turn, phase) cell that lies inside the line list
cov = np.zeros_like(obs)
cell = (pe[1] - pe[0]) / k
for i, t in enumerate(turns):
    cov[i] = np.histogram(gph[gturn == t], pe)[0] * dg / cell
cov = np.clip(cov, 0, 1)
valid = (cov > 0.5).astype(float)
# normalised (masked) circular smoothing: nothing leaks across the edges of the list
f = lambda a: gaussian_filter(a, (0, 2.0), mode="wrap")
so = f(obs * valid) / np.maximum(f(valid), 1e-9)
se = f(exp_ * valid) / np.maximum(f(valid), 1e-9)
ratio = np.where(valid > 0, so / np.maximum(se, 1e-9), np.nan)

# collapsed cycle
NC = 24
pc = np.linspace(-np.pi, np.pi, NC + 1)
oc = np.histogram(ph_c, pc)[0]
ec = np.histogram(gph, pc, weights=dens * dg)[0]
rc = oc / ec
err = np.sqrt(oc) / ec

# ---------------------------------------------------------------- figure
fig = plt.figure(figsize=(16, 13.5))
c.title(fig, "9,447 lines, stacked turn by turn",
        "The ln-wavenumber axis of the Fe II line list is cut into segments of length 2π/k and stacked, so anything that repeats\n"
        "every ×1.2221 in wavenumber falls into one column. Each tick is one transition; colour is observed ÷ expected line density.")

ax = fig.add_axes([0.07, 0.30, 0.60, 0.53])
cmap = LinearSegmentedColormap.from_list("div", ["#123a7a", "#1d5fbf", "#1b1f27", "#b4461a", "#f08a3a"])
cmap.set_bad(c.BG)
# each turn is drawn as its own strip, smoothed only along phase: adjacent rows are not
# adjacent in wavenumber at the same phase, so no vertical interpolation is applied
for i, t in enumerate(turns):
    row = np.ma.masked_invalid(ratio[i][None, :])
    ax.imshow(row, extent=[-np.pi, np.pi, t - 0.46, t + 0.46], origin="lower", aspect="auto",
              cmap=cmap, vmin=0.35, vmax=1.65, interpolation="bilinear", alpha=0.95)
    miss = ~np.isfinite(ratio[i])
    if miss.any():
        for a0, a1 in zip(pe[:-1][miss], pe[1:][miss]):
            ax.add_patch(plt.Rectangle((a0, t - 0.46), a1 - a0, 0.92, facecolor="none", edgecolor=c.GRID,
                                       hatch="////", lw=0))
# individual lines as ticks; brightness by log intensity, size reduced in crowded turns
li = np.log10(np.where(np.isfinite(inten) & (inten > 0), inten, np.nan))
q = (li - np.nanpercentile(li, 2)) / (np.nanpercentile(li, 98) - np.nanpercentile(li, 2))
q = np.clip(np.nan_to_num(q, nan=0.15), 0, 1)
rng = np.random.default_rng(1)  # vertical jitter inside a row, display only
yy = turn + rng.uniform(-0.40, 0.40, len(turn))
crowd = np.sqrt(np.bincount(turn - t0)[turn - t0] / 600.0)
order = np.argsort(q)
ax.scatter(ph_c[order], yy[order], s=((1.0 + 4.5 * q ** 2) / crowd)[order], c=q[order], cmap="Greys_r",
           vmin=-0.5, vmax=1.15, linewidths=0, alpha=0.75, rasterized=True)
ax.axvline(0, color=c.AQUA, lw=1.4, alpha=0.9)
for s in (-np.pi, np.pi):
    ax.axvline(s, color=c.BLUE, lw=0.8, alpha=0.6, ls=(0, (3, 3)))
ax.set_xlim(-np.pi, np.pi)
ax.set_ylim(t0 - 0.5, t1 + 0.5)
ax.text(-0.54, t1 + 0.0, "beyond\nthe list", color=c.FAINT, fontsize=8.5, ha="center", va="center")
ax.set_xticks([-np.pi, -np.pi / 2, 0, np.pi / 2, np.pi])
ax.set_xticklabels(["trough", "−π/2", "crest  (θ = 0)", "+π/2", "trough"])
ax.set_xlabel("phase within one ×1.2221 cycle,  θ = k·ln σ + φ   (mod 2π)", labelpad=8)
ax.set_yticks(turns)
crest_wn = np.exp((2 * np.pi * turns - phi) / k)
ax.set_yticklabels([f"{x:,.0f}" if lo <= np.log(x) <= hi else f"({x:,.0f})" for x in crest_wn], fontsize=9.5)
ax.set_ylabel("turn, labelled by its crest wavenumber σ (cm⁻¹)", labelpad=8)
ax.tick_params(length=0)
for s in ax.spines.values():
    s.set_visible(False)
counts = np.bincount(turn - t0)
ax2 = ax.twinx()
ax2.set_ylim(ax.get_ylim())
ax2.set_yticks(turns)
ax2.set_yticklabels([f"{n:,} lines" for n in counts], fontsize=9, color=c.FAINT)
ax2.tick_params(length=0)
for s in ax2.spines.values():
    s.set_visible(False)

# collapsed panel
bx = fig.add_axes([0.07, 0.112, 0.60, 0.14])
xc = 0.5 * (pc[1:] + pc[:-1])
bx.bar(xc, rc - 1, bottom=1, width=(pc[1] - pc[0]) * 0.86,
       color=[c.ORANGE if v > 1 else c.BLUE for v in rc], alpha=0.85)
bx.errorbar(xc, rc, yerr=err, fmt="none", ecolor=c.FG, elinewidth=0.8, capsize=0, alpha=0.6)
xx = np.linspace(-np.pi, np.pi, 400)
bx.plot(xx, np.exp(A * np.cos(xx)) / np.mean(np.exp(A * np.cos(xx))), color=c.AQUA, lw=2.2)
bx.axhline(1, color=c.MUTED, lw=0.8)
bx.set_xlim(-np.pi, np.pi)
bx.set_ylim(0.6, 1.62)
bx.set_xticks([-np.pi, 0, np.pi])
bx.set_xticklabels(["trough", "crest", "trough"])
bx.set_ylabel("observed ÷ expected")
bx.text(-np.pi + 0.08, 1.60, "all 10.8 turns collapsed onto one cycle (24 phase bins, ±√N)", color=c.FG, fontsize=11, va="top")
bx.text(1.55, 1.42, f"fitted harmonic e^(A cos θ),  A = {A:.3f}", color=c.AQUA, fontsize=10.5)

# right column: text and turn-by-turn coherence
tx = 0.72
fig.text(tx, 0.81, "What the stack shows", color=c.FG, fontsize=15, fontweight="semibold")
fig.text(tx, 0.785,
         "Folded this way, line density is higher near θ = 0\n"
         "and lower near ±π: about 1.3× expected at the crest\n"
         "and 0.75–0.8× in the trough. The fitted harmonic\n"
         f"(A = {A:.3f}, {np.exp(A):.2f}× to {np.exp(-A):.2f}×) traces that excess.\n\n"
         "The excess is not equally clear in every turn:\n"
         "the per-turn preference below wanders, and the two\n"
         "highest-wavenumber turns hold 43% of all lines.",
         color=c.MUTED, fontsize=11, va="top", linespacing=1.6)

# per-turn circular mean of (observed - expected) phase weight
cx = fig.add_axes([tx + 0.035, 0.31, 0.20, 0.22], projection="polar")
cx.set_facecolor(c.BG)
cx.set_theta_zero_location("N")
cx.set_theta_direction(-1)
for i, t in enumerate(turns):
    if counts[i] < 50:
        continue
    pm = 0.5 * (pe[1:] + pe[:-1])
    wgt = obs[i] - exp_[i]
    z = np.sum(wgt * np.exp(1j * pm)) / max(exp_[i].sum(), 1)
    col = plt.cm.viridis((i) / (len(turns) - 1))
    cx.plot([0, np.angle(z)], [0, abs(z)], color=col, lw=2.0, solid_capstyle="round")
    cx.plot(np.angle(z), abs(z), "o", color=col, ms=5)
zt = np.sum((oc - ec) * np.exp(1j * xc)) / ec.sum()
cx.plot([0, np.angle(zt)], [0, abs(zt)], color=c.AQUA, lw=3.2)
cx.set_rlim(0, 0.42)
cx.set_rticks([0.1, 0.2, 0.3, 0.4])
cx.set_yticklabels([])
cx.set_xticks(np.linspace(0, 2 * np.pi, 4, endpoint=False))
cx.set_xticklabels(["crest", "+π/2", "trough", "−π/2"], color=c.MUTED, fontsize=9)
cx.grid(color=c.GRID, lw=0.7)
cx.spines["polar"].set_color(c.GRID)
fig.text(tx, 0.57, "Preferred phase, turn by turn", color=c.FG, fontsize=12.5, fontweight="semibold")
fig.text(tx, 0.255,
         "Each spoke: one turn's first Fourier moment of the\n"
         "excess (observed − expected), colour from low σ\n"
         "(purple) to high σ (yellow); turns with < 50 lines\n"
         "omitted. Aqua: all turns together. Spokes pointing\n"
         "up agree with the collapsed crest.",
         color=c.MUTED, fontsize=9.8, va="top", linespacing=1.55)

fig.text(tx, 0.135, "Retrospective: k and φ were fitted to these same lines.", color=c.ORANGE, fontsize=10.5)
c.footnote(fig,
           "Data: data/Fe_lines.csv, Fe II (sp_num = 2), 9,447 unique wavenumbers σ = 5,721–49,991 cm⁻¹, cleaned by the unchanged canonical scanner. "
           f"\n"
           f"k = {k:.10f} (scan maximum, 160 bins), φ = {phi:.4f} rad in the canonical convention "
           "log μ = log B + c + d·z + A cos(k ln σ + φ); B = Gaussian smooth of the 160-bin counts, width 6 bins.\n"
           "Expected density = μ0 (same model without the harmonic), "
           "integrated over each phase cell.\n"
           "Heat map smoothed over 2 phase cells (circular), never between turns; hatched cells lie outside the line list. Tick vertical position inside a row is random jitter for legibility.")
c.save(fig, "fig1_log_echelle")
