"""Figure 4. The 20-million-trial validation: the gap between the null and the data.

Everything plotted is a committed count from validation/extreme_tail_20m/artifacts:
the complete histograms of 20,000,000 Poisson-null scan maxima at 120/160/200 bins,
the largest null maxima, and the significance ledger. No tail is extrapolated.
"""

import math

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import norm, beta

import common as c

c.style()
H = pd.read_csv(c.ART / "primary_null_histogram.csv")
PR = c.json_art("primary_results.json")
obs = {int(b): v for b, v in PR["observed_deltaD"].items()}
top = pd.read_csv(c.ART / "primary_largest_maxima.csv")
nullmax = {b: float(top[(top.bins == b) & (top["rank"] == 1)].scan_max.iloc[0]) for b in c.BINS}
N = PR["n_trials"]
row = PR["rows"]["scan_adjusted_bins160"]

fig = plt.figure(figsize=(17, 13.6))
c.title(fig, "Twenty million chances, none came close",
        "Each grey ridge is the complete distribution of the largest ΔD found by the same scan in 20,000,000 synthetic line lists drawn from\n"
        "the frozen Poisson null. The coloured needles are the real Fe II lists. Between them: nothing, at any of three binnings.")

ax = fig.add_axes([0.06, 0.40, 0.62, 0.43])
cols = {120: c.BLUE, 160: c.AQUA, 200: c.VIOLET}
off = {200: 0.0, 160: 8.3, 120: 16.6}
for b in (200, 160, 120):
    x = 0.5 * (H.deltaD_lo + H.deltaD_hi).to_numpy()
    y = H[f"count_{b}"].to_numpy().astype(float)
    ly = np.where(y > 0, np.log10(y), np.nan)
    base = off[b]
    ok = y > 0
    ax.fill_between(x[ok], base, base + ly[ok], color="#c9ced6", alpha=0.18, step="mid", lw=0)
    ax.step(x[ok], base + ly[ok], where="mid", color="#e3e6ea", lw=1.0)
    ax.plot([0, 380], [base, base], color=c.GRID, lw=0.8)
    # largest null and observed
    ax.plot([nullmax[b]] * 2, [base, base + 1.4], color="#e3e6ea", lw=1.2)
    ax.text(nullmax[b] + 2, base + 1.55, f"largest of 20M: {nullmax[b]:.1f}", color=c.MUTED, fontsize=9)
    ax.plot([obs[b]] * 2, [base, base + 7.0], color=cols[b], lw=3.0, solid_capstyle="round")
    ax.plot([obs[b]] * 2, [base, base + 7.0], color=cols[b], lw=12, alpha=0.12)
    ax.text(obs[b] - 3, base + 6.4, f"{b} bins  ΔD = {obs[b]:.1f}", color=cols[b], fontsize=11, ha="right",
            fontweight="semibold")
    # gap ruler
    ax.annotate("", (obs[b] - 1, base + 3.2), (nullmax[b] + 1, base + 3.2),
                arrowprops=dict(arrowstyle="<->", color=c.FAINT, lw=0.8))
    ax.text(0.5 * (obs[b] + nullmax[b]), base + 3.5, f"empty: no null reached {nullmax[b]:.0f}–{obs[b]:.0f}",
            color=c.FAINT, fontsize=9, ha="center")
    ax.text(-4, base + 3.65, f"{b}", color=cols[b], fontsize=10, ha="right", va="center")
ax.set_xlim(-12, 380)
ax.set_ylim(-0.4, 25.6)
ax.set_yticks([off[b] + v for b in (200, 160, 120) for v in (0, 2, 4, 6)])
ax.set_yticklabels(["1", "100", "10⁴", "10⁶"] * 3, fontsize=8.5)
ax.set_ylabel("null catalogues per 0.25 in ΔD  (log scale, one ridge per binning)")
ax.set_xlabel("scan maximum ΔD")
ax.spines["left"].set_color(c.GRID)

# ---------------------------------------------------------------- resolution
bx = fig.add_axes([0.75, 0.45, 0.21, 0.29])
Ns = np.logspace(3, 8, 300)
bx.plot(Ns, norm.isf(1 / (Ns + 1)), color=c.MUTED, lw=1.5, label="zero exceedances, add-one p")
cp = [norm.isf(beta.ppf(0.95, 1, n)) for n in Ns]
bx.plot(Ns, cp, color=c.MUTED, lw=1.0, ls="--", label="95% upper bound on p")
pts = [(5000, "earlier runs\n5,000 nulls"), (100000, "completeness\nnulls 100k"), (1_000_000, "other alt.\nnulls 1M"), (N, "this run\n20M")]
for n, lab in pts:
    s = norm.isf(1 / (n + 1))
    bx.plot(n, s, "o", color=c.AQUA if n == N else c.FG, ms=7 if n == N else 5, zorder=5)
    if n == N:
        bx.text(n * 0.42, s + 0.03, "this run, 20M", color=c.AQUA, fontsize=8.5, ha="right", va="bottom")
    elif n == 5000:
        bx.text(n * 0.8, s + 0.02, lab, color=c.MUTED, fontsize=8.5, ha="right", va="bottom")
    else:
        bx.text(n * 1.2, s - 0.36, lab, color=c.MUTED, fontsize=8.5, ha="left", va="top")
bx.plot(N, row["cp95_sigma_one_sided"], "o", mfc="none", mec=c.AQUA, ms=7)
bx.set_xscale("log")
bx.set_xlim(1e3, 1e8)
bx.set_ylim(3.0, 5.8)
bx.set_xlabel("null trials N")
bx.set_ylabel("one-sided σ")
bx.grid(color=c.GRID, lw=0.5)
bx.legend(frameon=False, fontsize=8.5, loc="lower right", labelcolor=c.MUTED)
fig.text(0.75, 0.835, "With zero exceedances,\nN sets the number", color=c.FG, fontsize=14, fontweight="semibold", va="top",
         linespacing=1.3)
fig.text(0.75, 0.79,
         "No trial reached the data, so the p-value is\n"
         "bounded only by how many trials were run.",
         color=c.MUTED, fontsize=9.8, va="top", linespacing=1.5)

# --------------------------------------------------------------- ledger
lx, ly0 = 0.75, 0.372
fig.text(lx, ly0, "Primary result (all three binnings identical)", color=c.FG, fontsize=11.5, fontweight="semibold")
led = [("0 of 20,000,000 exceedances", "", c.FG),
       (f"p = (0+1)/(N+1) = {row['p_add_one']:.1e}", f"{row['sigma_add_one']:.3f}σ", c.AQUA),
       (f"95% upper bound {row['cp95_upper_one_sided']:.3e}", f"{row['cp95_sigma_one_sided']:.3f}σ", c.AQUA),
       (f"99% upper bound {row['cp99_upper_one_sided']:.3e}", f"{row['cp99_sigma_one_sided']:.3f}σ", c.MUTED),
       ("× 1,200 documented historical choices", "3.846σ", c.ORANGE)]
for i, (a, b_, col) in enumerate(led):
    yy = ly0 - 0.03 - 0.025 * i
    fig.text(lx, yy, a, color=col if i else c.FG, fontsize=10)
    fig.text(0.965, yy, b_, color=col, fontsize=10.5, ha="right", fontweight="semibold")
fig.text(lx, ly0 - 0.175,
         "Conditional on the frozen Poisson null. A selection\n"
         "factor of only 1.9 already brings it below 5σ.",
         color=c.MUTED, fontsize=9.4, va="top", linespacing=1.5)

# ---------------------------------------------------------- scan vs null max
cx = fig.add_axes([0.06, 0.075, 0.62, 0.22])
scan, _ = c.observed_scan(160)
kk, d = scan.k.to_numpy(), scan.deltaD.to_numpy()
above = d > nullmax[160]
cx.fill_between(kk, nullmax[160], d, where=above, color=c.ORANGE, alpha=0.35, lw=0, interpolate=True)
cx.plot(kk, d, color=c.FG, lw=1.1)
cx.axhline(nullmax[160], color=c.MUTED, lw=1, ls="--")
cx.text(79, nullmax[160] + 8, f"largest of 20M null maxima, 160 bins ({nullmax[160]:.1f})", color=c.MUTED, fontsize=9, ha="right")
cx.plot(c.K_REF, d.max(), "o", color=c.AQUA, ms=6)
cx.text(c.K_REF + 1, d.max() - 10, "k = 31.33", color=c.AQUA, fontsize=10)
cx.set_xlim(0.5, 80)
cx.set_ylim(0, 340)
cx.set_xlabel("log-frequency k")
cx.set_ylabel("observed ΔD(k), 160 bins")
cx.grid(color=c.GRID, lw=0.5)
fig.text(0.06, 0.315, "…but the same null is beaten almost everywhere", color=c.FG, fontsize=14, fontweight="semibold")
fig.text(0.75, 0.152,
         f"Orange: {above.mean() * 100:.0f}% of all 2,500 frequencies exceed\n"
         "the largest null maximum, at six separate peaks\n"
         "(k ≈ 9.8, 17.4, 22.0, 31.3, 35.4, 48.3). A test passed\n"
         "this easily measures a departure from the noise\n"
         "model; it does not single out k = 31.33.",
         color=c.MUTED, fontsize=9.8, va="top", linespacing=1.5)

c.footnote(fig,
           "Sources: validation/extreme_tail_20m/artifacts/primary_null_histogram.csv (all 20,000,000 trials per binning, ΔD bins of 0.25), primary_largest_maxima.csv, primary_results.json, primary_significance.csv; "
           "observed scan recomputed with the canonical scanner.\nEach trial is one synthetic point process read at all three binnings (null maxima correlate 0.74–0.84 between binnings). "
           "Bounds are exact one-sided Clopper–Pearson. The resolution curve is Φ⁻¹(1 − 1/(N+1)); open circle: 95% bound at N = 20M. No null tail is extrapolated.",
           y=0.008, x=0.05, size=7.8)
c.save(fig, "fig4_twenty_million")
