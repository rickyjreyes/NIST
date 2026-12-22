"""Figure 5. One observed scan against three ideas of what a spectrum without a harmonic looks like."""

import json
import textwrap

import numpy as np
import pandas as pd

from fe2 import K, VALIDATION, Spectrum, etv
from style import *
import alt_nulls

S = Spectrum()
ART = VALIDATION / "artifacts"
bands = np.load(ART / "null_curve_bands.npz")
sig = pd.read_csv(ART / "significance_by_null.csv")
adequacy = pd.read_csv(ART / "null_adequacy.csv")
inject = pd.read_csv(ART / "injection_recovery.csv").query("bins == 160")
lgcp = json.loads((ART / "alt" / "lgcp_fit.json").read_text())
MODELS = [("frozen_poisson", "Frozen Poisson", "independent lines on a smooth background", POISSON),
          ("complete_L0.05_s0.3", "Completeness field", "detection varies by ±30% over 0.05 in ln ν", COMPLETE),
          ("lgcp", "Correlated Cox", "line density itself wanders; tuned to this spectrum's scatter", COX)]

H = 14.6
fig = canvas("The peak never changes. What counts as ordinary does",
             "Ivory: the same observed scan (160 bins) on every pane. Colour: where 95% of simulated spectra with no harmonic fall, at each k.", h=H)
ax = bare(axes(fig, 0, 0, 16, H))
ax.set_xlim(0, 16), ax.set_ylim(0, H)
kg, obs = etv.K_GRID, S.scan[160]
X0, WK, Y0, UNIT, DX, DY = 0.95, 8.3, 6.45, 2.70 / 360, 0.62, 2.02
xof = lambda k_, d: X0 + WK * np.asarray(k_) / 80 + DX * d
yof = lambda v, d: Y0 + UNIT * np.asarray(v) + DY * d
for d in (2, 1, 0):
    name, title, sub, colour = MODELS[d]
    z = 10 - 3 * d
    lo, med, hi = bands[f"{name}_160"]
    ax.fill([xof(0, d), xof(98, d), xof(98, d), xof(0, d)], [yof(0, d), yof(0, d), yof(360, d), yof(360, d)], color=BG, alpha=0.22, lw=0, zorder=z)
    ax.fill([xof(0, d), xof(98, d), xof(98, d), xof(0, d)], [yof(0, d), yof(0, d), yof(360, d), yof(360, d)], color=colour, alpha=0.055, lw=0, zorder=z)
    ax.plot([xof(0, d), xof(98, d)], [yof(0, d)] * 2, color=INK3, lw=0.8, zorder=z + 0.1)
    ax.fill_between(xof(kg, d), yof(lo, d), yof(hi, d), color=colour, alpha=0.42, lw=0, zorder=z + 0.2)
    ax.plot(xof(kg, d), yof(hi, d), color=colour, lw=1.6, zorder=z + 0.3)
    ax.plot(xof(kg, d), yof(obs, d), color=OBSERVED, lw=1.7, zorder=z + 0.5, path_effects=halo(3))
    glow(ax, [xof(K, d)], [yof(S.obs[160], d)], "#fff3cf", size=42, zorder=z + 0.6)
    # distribution of the highest peak anywhere in the scan, on the same height scale
    if d == 0:
        h = pd.read_csv(ART / "primary_null_histogram.csv")
        col = [c for c in h.columns if "160" in c][0]
        left = h[[c for c in h.columns if "lo" in c.lower() or "left" in c.lower() or "edge" in c.lower()][0]].to_numpy(float)
        n, e = h[col].to_numpy(float), np.append(left, 2 * left[-1] - left[-2])
    else:
        q = np.load(ART / "alt" / f"{name}_hist.npz")
        n, e = q["hist"][1].astype(float), q["edges"]
    grid = np.arange(0, 361, 6.0)
    dens = np.add.reduceat(np.append(n, 0), np.minimum(np.searchsorted(e[:-1], grid[:-1] - 1e-9), len(n)))
    over = n[e[:-1] >= 360].sum()
    dens[-1] -= over if dens[-1] >= over else 0
    w = 1.45 * dens / dens.max()
    ax.barh(yof(0.5 * (grid[1:] + grid[:-1]), d), w, left=xof(82, d), height=UNIT * 6 * 0.8, color=colour, lw=0, zorder=z + 0.4)
    ax.plot([xof(K, d) + 0.1, xof(98, d)], [yof(S.obs[160], d)] * 2, color=INK2, lw=0.9, ls=(0, (6, 4)), zorder=z + 0.45)
    r = sig[(sig.null == name) & (sig.bins == "160") & (sig.quantity == "scan")].iloc[0]
    tx, ty = 12.62, yof(150, d) + (0.18 if d else 0.0)
    ax.text(tx, ty - 0.82, textwrap.fill(sub, 42), fontsize=9.8, color=INK2, va="top", linespacing=1.35, zorder=20)
    ax.text(tx, ty, title, fontsize=13, fontweight="semibold", va="center", zorder=20)
    share = f"0 of {int(r.trials):,}" if r.exceedances == 0 else f"{100 * r.exceedances / r.trials:.1f}%".replace("0.5%", "0.5%")
    ax.text(tx, ty - 0.30, f"{share} reach the observed peak", fontsize=11, va="center", zorder=20)
    ax.text(tx, ty - 0.56, f"{r.sigma_add_one:.2f}σ" + (", limited by the number of trials" if d == 0 else ""), fontsize=11, va="center", zorder=20)
    if d == 0:
        for v in (0, 100, 200, 300):
            ax.text(xof(0, 0) - 0.12, yof(v, 0), str(v), ha="right", va="center", fontsize=9.5, color=INK2)
        for k_ in range(0, 81, 10):
            ax.text(xof(k_, 0), Y0 - 0.23, str(k_), ha="center", fontsize=9.5, color=INK2)
        ax.text(xof(40, 0), Y0 - 0.47, "log-frequency k", ha="center", fontsize=10.5, color=INK2)
        ax.text(xof(82, 0), Y0 - 0.23, "highest peak at any k", fontsize=9.8, color=INK2)
        ax.text(xof(0, 0) - 0.62, yof(180, 0), "ΔD", rotation=90, ha="center", va="center", fontsize=10.5, color=INK2)

# ------------------------------------------------------------------ line-up: one real, three simulated
rng = np.random.default_rng(20261222)
F = alt_nulls.Setup()
fine = etv.BINS[1] * 15                                  # 2,400 cells
draw = lambda s, L: rng.poisson(F.envelope * (np.exp(alt_nulls.ou_field(rng, 1, s, L, F.cell)[0] - 0.5 * s * s) if s else 1.0))
real = np.histogram(S.x, np.linspace(S.lo, S.hi, len(F.envelope) + 1))[0]
strips = [("Simulated: Poisson", draw(0, 0), POISSON), ("Observed Fe II", real, OBSERVED),
          ("Simulated: completeness", draw(0.3, 0.05), COMPLETE), ("Simulated: Cox", draw(lgcp["s"], lgcp["L"]), COX)]
LX, LW = 0.6, 5.7
ax.text(LX, 5.28, "One of these is real", fontsize=13, fontweight="semibold")
ax.text(LX + 2.15, 5.28, "line density over background, first draw of each model", fontsize=9.8, color=INK2)
cells = F.envelope
sm = lambda a: np.convolve(np.pad(a.astype(float), 60, mode="reflect"), np.exp(-0.5 * (np.arange(-60, 61) / 13) ** 2), "valid")
xs = LX + LW * (np.arange(len(cells)) + 0.5) / len(cells)
for i, (lab, c, colour) in enumerate(strips):
    yb = 4.20 - i * 1.02
    ratio = sm(c) / sm(cells)
    ax.fill_between(xs, yb, yb + 0.36 * ratio, color=colour, alpha=0.92 if colour == OBSERVED else 0.75, lw=0, zorder=3)
    ax.plot([LX, LX + LW], [yb + 0.36] * 2, color=BG, lw=0.9, ls=(0, (3, 2)), zorder=4)
    ax.text(LX, yb - 0.19, lab, fontsize=10, color=INK if colour == OBSERVED else INK2, fontweight="semibold" if colour == OBSERVED else "normal")

# ------------------------------------------------------------------ 33 adequacy checks
NAMES = {"n_lines": "number of lines", "dispersion_base": "scatter about background", "dispersion_harmonic": "scatter about full fit",
         "residual_acf_lag1": "neighbour correlation, 1 bin", "residual_acf_lag2": "… 2 bins", "residual_acf_lag3": "… 3 bins",
         "median_deltaD_k0.5_8": "typical ΔD, k 0.5–8", "median_deltaD_k8_20": "… k 8–20", "median_deltaD_k20_45": "… k 20–45",
         "median_deltaD_k45_80": "… k 45–80", "largest_other_deltaD": "largest other peak"}
AX, AY, STEP = 9.02, 4.58, 0.315
ax.text(6.75, 5.28, "Which models look like the data?", fontsize=13, fontweight="semibold")
for m, (name, title, _, colour) in enumerate(MODELS):
    sub = adequacy[adequacy.null == name]
    ok = sub.set_index(["statistic", "bins"]).consistent
    x0 = AX + m * 0.86
    for r_, st in enumerate(NAMES):
        for c_, b in enumerate(etv.BINS):
            good = bool(ok[(st, b)])
            ax.scatter([x0 + 0.21 * c_], [AY - STEP * r_], s=44, marker="s", color=colour if good else "none", ec=colour if good else INK3, lw=0.9, zorder=3)
    ax.text(x0 + 0.21, AY + 0.27, f"{int(sub.consistent.sum())}/33", ha="center", fontsize=11.5, fontweight="semibold")
for r_, st in enumerate(NAMES):
    ax.text(AX - 0.18, AY - STEP * r_, NAMES[st], ha="right", va="center", fontsize=9.6, color=INK2)
ax.text(AX + 1.07, AY - STEP * 11 + 0.0, "120, 160, 200 bins. Filled: observed value\ninside the model's 95% range.", ha="center", va="top", fontsize=9.4, color=INK2, linespacing=1.35)

# ------------------------------------------------------------------ injection and recovery
bx = axes(fig, 12.45, 1.62, 2.75, 3.05)
ax.text(11.95, 5.28, "Could a real signal be seen?", fontsize=13, fontweight="semibold")
for name, title, _, colour in MODELS:
    q = inject[inject.null == name]
    bx.plot(q.injected_amplitude, 100 * q.power_scan_at_null_q999, color=colour, lw=2.2, zorder=3)
    at = q[np.isclose(q.injected_amplitude, 0.26)].iloc[0]
    bx.scatter([0.26], [100 * at.power_scan_at_null_q999], s=46, color=colour, ec=BG, lw=1.5, zorder=4)
    bx.annotate(f"{100 * at.power_scan_at_null_q999:.0f}%", (0.26, 100 * at.power_scan_at_null_q999), (-8, 5 if name != "frozen_poisson" else -14), textcoords="offset points", ha="right", fontsize=10.5, color=INK)
bx.axvline(0.26, color=INK2, lw=0.9, ls=(0, (6, 4)), zorder=1)
bx.set_xlim(0.04, 0.305), bx.set_ylim(-2, 104)
bx.set_yticks([0, 50, 100]), bx.set_yticklabels(["0%", "50%", "100%"])
bx.set_xticks([0.1, 0.2, 0.26]), bx.set_xlabel("injected amplitude (0.26 = observed)")
ax.text(12.45, 4.93, "injected harmonics found above the null's 99.9% level", fontsize=9.4, color=INK2, ha="left")
key(fig, ["observed", "poisson", "complete", "cox"], y=0.30)
save(fig, "fig5_backgrounds")
