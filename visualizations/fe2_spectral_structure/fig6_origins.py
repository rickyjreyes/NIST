"""Figure 6. Where the harmonic comes from in the catalogue, and what remains untested."""

import json

import numpy as np
import pandas as pd
from matplotlib.patches import Ellipse, Rectangle

from fe2 import DERIVED, K, LAM, PERIOD, ROOT, Spectrum, etv, quasi_poisson
from style import *

S = Spectrum()
L, r = S.lines, S.r
rng = np.random.default_rng(6)
src = L.source.to_numpy()
is_ft, is_gr = np.isin(src, ["ft", "ft_excluded"]), src == "grating"


def phasor(sel, lo=None, hi=None):
    """Harmonic at the frozen k with the sample's own smooth background: (in-phase, quadrature), covariance, ΔD."""
    m = np.ones(r.bins, bool) if lo is None else (r.edges[:-1] >= lo - 1e-9) & (r.edges[1:] <= hi + 1e-9)
    y = np.histogram(S.x[sel], r.edges)[0].astype(float)[m]
    base = np.asarray(etv.baseline_of(y), float).ravel()
    keep = base > 0.05
    y, base, e = y[keep], base[keep], r.ell[m][keep]
    t = K * e - S.phase
    X = np.column_stack([np.ones(len(e)), e - e.mean(), np.cos(t), np.sin(t)])
    beta, cov, phi = quasi_poisson(y, base, X)
    b0 = quasi_poisson(y, base, X[:, :2])[0]
    mu1, mu0 = base * np.exp(X @ beta), base * np.exp(X[:, :2] @ b0)
    return beta[2:], cov[2:, 2:], float(2 * np.sum(y * np.log(mu1 / mu0) - mu1 + mu0)), phi, int(y.sum())


H, UP = 17.0, 1.8
fig = canvas("Some transitions carry the harmonic, others do not, and its origin is still open",
             "Each dot is one of the 9,447 lines, placed by the two energy levels it connects. Equal wavenumber runs diagonally; gold: crests of the fitted harmonic.", h=H)
page = bare(axes(fig, 0, 0, 16, H))
page.set_xlim(0, 16), page.set_ylim(0, H)

# ------------------------------------------------------------------ energy-level map (Ritz plane)
ax = axes(fig, 1.15, 5.35 + UP, 8.35, 8.35)
Ei, Ek = L["Ei(cm-1)"].astype(float).to_numpy() / 1e3, L["Ek(cm-1)"].astype(float).to_numpy() / 1e3
lim = (-3, 134)
e = np.array(lim)
for n in range(40, 60):
    c = np.exp(S.crest(n)) / 1e3
    if np.exp(S.lo) / 1e3 < c < np.exp(S.hi) / 1e3:
        a, b_ = np.exp(S.crest(n) - PERIOD / 8) / 1e3, np.exp(S.crest(n) + PERIOD / 8) / 1e3
        ax.fill_between(e, e + a, e + b_, color=FIT, alpha=0.13, lw=0, zorder=1)
        ax.plot(e, e + c, color=FIT, lw=0.9, alpha=0.9, zorder=1)
for edge in (np.exp(S.lo) / 1e3, np.exp(S.hi) / 1e3):
    ax.plot(e, e + edge, color=INK2, lw=0.9, ls=(0, (6, 4)), zorder=1)
for m, colour, s, al in ((~is_ft & ~is_gr, "#8a90a0", 5, 0.8), (is_ft, FT, 4.5, 0.62), (is_gr, GRATING, 4.5, 0.85)):
    ax.scatter(Ei[m], Ek[m], s=s, color=colour, alpha=al, lw=0, rasterized=True, zorder=3)
ax.set_xlim(*lim), ax.set_ylim(*lim)
ax.set_xlabel("energy of the lower level (10³ cm⁻¹)"), ax.set_ylabel("energy of the upper level (10³ cm⁻¹)")
ax.set_xticks(range(0, 121, 20)), ax.set_yticks(range(0, 121, 20))
labels = [("3d6.4s – 3d6.4p", "4s – 4p", (-1.5, 71), "left"), ("3d6.4p – 3d6.4d", "4p – 4d", (32, 97), "right"),
          ("3d6.4d – 3d6.4f", "4d – 4f", (62, 117), "right"), ("3d6.4f – 3d6.5g", "4f – 5g", (90, 129.5), "right")]
for arr, text, pos, ha in labels:
    m = L.array == arr
    q = (np.median(Ei[m]), np.median(Ek[m]))
    ax.annotate(text, q, pos, fontsize=12, fontweight="semibold", ha=ha, va="center", zorder=6, path_effects=halo(4),
                arrowprops=dict(arrowstyle="-", color=INK2, lw=0.8, shrinkA=2, shrinkB=5))
ax.text(77, 77 + np.exp(S.lo) / 1e3 - 5.5, "5,721 cm⁻¹: file begins", rotation=45, fontsize=9.6, color=INK2, ha="center", va="center", rotation_mode="anchor")
ax.text(36, 36 + np.exp(S.hi) / 1e3 + 3.0, "50,000 cm⁻¹: file ends", rotation=45, fontsize=9.6, color=INK2, ha="center", va="center", rotation_mode="anchor")
n_nj = int(L.nave_johansson.sum())
note(ax, 46, 41, f"One publication, Nave & Johansson (2013),\nsupplies {n_nj:,} of the 9,447 lines ({100 * n_nj / len(L):.0f}%).\n"
     f"The \"62%\" group is part of it: {int((src == 'ft').sum()):,}\nFourier-transform lines used for the levels.", va="top", color=INK, fontsize=10.6)
for i, (colour, text) in enumerate(((FT, f"Fourier transform: {int(is_ft.sum()):,}"), (GRATING, f"Grating spectrograph: {int(is_gr.sum()):,}"),
                                    ("#8a90a0", f"Calculated from levels: {int((src == 'calculated').sum()):,}"), ("#8a90a0", f"Other: {int((src == 'other').sum()):,}"))):
    ax.scatter([47.2], [21.0 - 4.2 * i], s=34, color=colour, lw=0)
    ax.text(49.6, 21.0 - 4.2 * i, text, fontsize=10.3, va="center", color=INK2)

# selection rules: amplitude in phase with the whole, within each class
twoJ = lambda c: L[c].astype(str).str.extract(r"^(\d+)/2$")[0].astype(float)
dJ = ((twoJ("J_k") - twoJ("J_i")) / 2).to_numpy()
mult = lambda c: L[c].astype(str).str.extract(r"(\d)\[?[A-Z0-9]")[0]
E1 = L.Type.isna().to_numpy()
same = (mult("term_i") == mult("term_k")).to_numpy()
rules = [("ΔJ = −1", E1 & (dJ == -1)), ("ΔJ = 0", E1 & (dJ == 0)), ("ΔJ = +1", E1 & (dJ == 1)), ("same spin", E1 & same), ("spin changes", E1 & ~same), ("forbidden (M1, E2)", ~E1)]
sx_ = axes(fig, 8.25, 6.0 + UP, 1.25, 2.15)
rule_rows = []
for i, (lab, m) in enumerate(rules):
    beta, cov, dD, phi, n = phasor(m)
    se = float(np.sqrt(cov[0, 0]))
    rule_rows.append(dict(rule=lab, lines=n, in_phase=beta[0], se=se, quadrature=beta[1], deltaD=dD))
    sx_.plot([beta[0] - se, beta[0] + se], [-i, -i], color=OBSERVED, lw=2)
    sx_.scatter([beta[0]], [-i], s=42, color=OBSERVED, ec=BG, lw=1.4, zorder=3)
    sx_.text(-0.17, -i, lab, ha="right", va="center", fontsize=9.8, color=INK2)
sx_.axvline(0, color=INK3, lw=0.8), sx_.axvline(S.amp, color=FIT, lw=1.6, zorder=0)
sx_.set_xlim(-0.14, 0.5), sx_.set_ylim(-5.6, 0.6), sx_.set_yticks([]), sx_.spines["left"].set_visible(False)
sx_.set_xticks([0, S.amp]), sx_.set_xticklabels(["0", f"{S.amp:.2f}"])
sx_.set_title("Harmonic by selection rule", fontsize=10.6, loc="right", color=INK, pad=6)

# ------------------------------------------------------------------ same window, two instruments
lo, hi = r.edges[np.searchsorted(r.edges, 10.35)], r.edges[-1]
inwin = (S.x >= lo) & (S.x <= hi)
page.text(10.35, 13.62 + UP, "Same spectral region, two methods", fontsize=13, fontweight="semibold")
page.text(10.35, 13.34 + UP, f"{np.exp(lo):,.0f} to {np.exp(hi):,.0f} cm⁻¹, folded at the fitted step", fontsize=10, color=INK2)
out = {}
for q, (name, m, colour) in enumerate((("Fourier transform", is_ft & inwin, FT), ("Grating", is_gr & inwin, GRATING))):
    beta, cov, dD, phi, n = phasor(m, lo, hi)
    A = np.hypot(*beta)
    se = float(np.sqrt(beta @ cov @ beta) / A)
    out[name] = (A, se, dD, n, beta, cov)
    bx = axes(fig, 10.35 + 2.6 * q, 11.35 + UP, 2.35, 1.55)
    edges = np.linspace(-np.pi, np.pi, 17)
    th = (K * S.x[m] - S.phase + np.pi) % (2 * np.pi) - np.pi
    g = np.linspace(lo, hi, 60001)
    y = np.histogram(S.x[m], r.edges)[0].astype(float)
    w_ = np.flatnonzero(r.edges[:-1] >= lo - 1e-9)
    base = np.asarray(etv.baseline_of(y[w_]), float).ravel()
    bgd = np.interp(g, r.ell[w_], base)
    expect = np.histogram((K * g - S.phase + np.pi) % (2 * np.pi) - np.pi, edges, weights=bgd)[0]
    ratio = np.histogram(th, edges)[0] / (expect / expect.sum() * m.sum())
    mid = 0.5 * (edges[1:] + edges[:-1])
    bx.bar(mid, ratio - 1, bottom=1, width=np.diff(edges) * 0.84, color=colour, lw=0)
    t = np.linspace(-np.pi, np.pi, 200)
    f = np.exp(beta[0] * np.cos(t) + beta[1] * np.sin(t))
    bx.plot(t, f / f.mean(), color=FIT, lw=2.2, path_effects=halo(3.5))
    bx.axhline(1, color=INK3, lw=0.7)
    bx.set_ylim(0.55, 1.6), bx.set_xlim(-np.pi, np.pi)
    bx.set_xticks([-np.pi / 2, 0, np.pi / 2]), bx.set_xticklabels(["−¼", "crest", "+¼"])
    bx.set_yticks([0.75, 1, 1.25, 1.5] if q == 0 else [])
    if q:
        bx.spines["left"].set_visible(False)
    page.text(10.35 + 2.6 * q, 13.02 + UP, f"{name}, {n:,} lines", fontsize=10.5, fontweight="semibold")
    page.text(10.35 + 2.6 * q, 10.86 + UP, f"amplitude {A:.2f} ± {se:.2f}", fontsize=10.5)
(a1, s1, *_, b1, c1), (a2, s2, *_, b2, c2) = out.values()
diff, cd = b1 - b2, c1 + c2
chi2 = float(diff @ np.linalg.solve(cd, diff))
from scipy.stats import chi2 as chi2_dist, norm
z = norm.isf(chi2_dist.sf(chi2, 2) / 2)
page.text(10.35, 10.55 + UP, f"The two differ by about {z:.1f}σ. Found after the fact, and the two\nlists do not sample the same lines: a lead to test, not a result.", fontsize=9.8,
          color=INK2, va="top", linespacing=1.4)

# ------------------------------------------------------------------ transition arrays as phasors
page.text(10.35, 9.55 + UP, "Each transition array pulls its own way", fontsize=13, fontweight="semibold")
page.text(10.35, 9.32 + UP, "Arrow: strength and phase of the harmonic within one array.\nUp = in phase with the whole. Grey: below 2 s.e. Ellipse: 1 s.e.", fontsize=10, color=INK2, va="top", linespacing=1.4)
cx, cy, R = 12.75, 7.72, 1.95
arrays = L.array.value_counts().head(12).index
tt = np.linspace(0, 2 * np.pi, 200)
for rad in (0.5, 1.0):
    page.plot(cx + R * rad * np.cos(tt), cy + R * rad * np.sin(tt), color=RULE, lw=0.9)
    page.text(cx + 0.03, cy - R * rad + 0.05, f"{rad:g}", fontsize=9, color=INK3)
page.plot([cx, cx], [cy - R, cy + R * 1.15], color=RULE, lw=0.9), page.plot([cx - R, cx + R], [cy, cy], color=RULE, lw=0.9)
rows, covs = [], {}
for a_ in arrays:
    beta, cov, dD, phi, n = phasor((L.array == a_).to_numpy())
    A, covs[a_] = float(np.hypot(*beta)), cov
    rows.append(dict(array=a_, lines=n, in_phase=beta[0], quadrature=beta[1], amplitude=A, se=float(np.sqrt(beta @ cov @ beta) / A), deltaD=dD, dispersion=phi))
fam = pd.DataFrame(rows)
short = lambda s: s.replace("3d6.", "")
for q in fam.itertuples():
    shown = q.amplitude > 2 * q.se
    if shown and q.amplitude < 1.12:
        val, vec = np.linalg.eigh(covs[q.array])
        page.add_patch(Ellipse((cx + R * q.quadrature, cy + R * q.in_phase), 2 * R * np.sqrt(val[0]), 2 * R * np.sqrt(val[1]),
                               angle=np.degrees(np.arctan2(vec[0, 1], vec[1, 1])), fc=OBSERVED, ec="none", alpha=0.13, zorder=2))
    f = min(1.0, 1.12 / q.amplitude)
    x1, y1 = cx + R * q.quadrature * f, cy + R * q.in_phase * f
    page.annotate("", (x1, y1), (cx, cy), arrowprops=dict(arrowstyle="-|>,head_width=0.2,head_length=0.34", color=OBSERVED if shown else INK3,
                                                         lw=2.0 if shown else 1.0, shrinkA=0, shrinkB=0), zorder=5 if shown else 3)
place = {"3d6.4f – 3d6.5g": (-0.12, 0.10, "right"), "3d6.4d – 3d6.4f": (0.10, 0.10, "left"), "3d6.4p – 3d6.5s": (0.12, -0.12, "left"), "3d6.6p – 3d6.6d": (0.02, 0.16, "center")}
for q in fam.itertuples():
    if q.array in place:
        dx, dy, ha = place[q.array]
        f = min(1.0, 1.12 / q.amplitude)
        extra = f" ({q.amplitude:.1f}, cut)" if f < 1 else ""
        page.text(cx + R * q.quadrature * f + dx, cy + R * q.in_phase * f + dy, f"{short(q.array)}{extra}", fontsize=10.5, ha=ha, va="center", zorder=7, path_effects=halo(4))
drop = ["3d6.4d – 3d6.4f", "3d6.4f – 3d6.5g"]
scanner = etv.Scanner(r.ell)
best = lambda sel: float(scanner.scan(*(lambda y: (y[None], np.asarray(etv.baseline_of(y)).reshape(1, -1)))(np.histogram(S.x[sel], r.edges)[0].astype(float)))[0][0])
gone = L.array.isin(drop).to_numpy()
rand = [best(~np.isin(np.arange(len(L)), rng.choice(len(L), gone.sum(), replace=False))) for _ in range(200)]
left_ = best(~gone)
page.text(10.35, 5.02, f"Remove 4d – 4f and 4f – 5g ({gone.sum()} lines): the peak falls from {S.obs[160]:.0f} to {left_:.0f}.\n"
          f"Removing as many at random: {np.median(rand):.0f} ({np.percentile(rand, 2.5):.0f} to {np.percentile(rand, 97.5):.0f}).", fontsize=10, color=INK, va="center", linespacing=1.4)

# ------------------------------------------------------------------ neighbouring ions, same frozen scan
nx_ = axes(fig, 1.95, 4.75, 7.55, 1.52)
page.text(0.6, 6.42, "Neighbouring ions, same scan: none peaks at the same k; Co II comes closest", fontsize=13, fontweight="semibold")
ions = [("Ti", "ti"), ("Cr", "cr"), ("Mn", "mn"), ("Fe", "fe"), ("Co", "co"), ("Ni", "ni")]
nx_.axvline(K, color=FIT, lw=1.6, zorder=0)
ion_rows = []
for i, (el, tag) in enumerate(ions):
    folder = ROOT / "outputs_r" / ("fe_ion2_160" if tag == "fe" else f"batch_neighbors/{tag}_ion2_160_full")
    q = pd.read_csv(folder / "nist_scan_curve.csv")
    n = len(pd.read_csv(folder / "nist_lines_clean.csv", low_memory=False))
    kb = float(q.k[q.deltaD.idxmax()])
    ion_rows.append(dict(ion=f"{el} II", lines=n, k_best=kb, deltaD=float(q.deltaD.max())))
    y0 = -i
    nx_.fill_between(q.k, y0, y0 + 0.88 * q.deltaD / q.deltaD.max(), color=OBSERVED, alpha=0.9 if el == "Fe" else 0.45, lw=0, zorder=2)
    nx_.text(-1.2, y0 + 0.3, f"{el} II", ha="right", va="center", fontsize=10, fontweight="semibold" if el == "Fe" else "normal", color=INK if el == "Fe" else INK2)
    nx_.text(81, y0 + 0.3, f"{kb:.1f}", va="center", fontsize=10, color=INK if el == "Fe" else INK2)
nx_.text(81, 1.02, "best k", fontsize=9.8, color=INK2, va="bottom")
nx_.set_xlim(0.5, 80), nx_.set_ylim(-5.05, 1), nx_.set_yticks([]), nx_.spines["left"].set_visible(False)
nx_.set_xticks([0.5, 20, 40, 60, 80]), nx_.set_xticklabels(["0.5", "20", "40", "60", "80"])
print(pd.DataFrame(ion_rows).to_string(), pd.DataFrame(rule_rows).round(3).to_string())

# ------------------------------------------------------------------ status strip along ln(wavenumber), past the end of the data
SX0, SX1, NU1 = 1.15, 15.3, 112000
sx = lambda ell: SX0 + (np.asarray(ell) - S.lo) / (np.log(NU1) - S.lo) * (SX1 - SX0)
base_y, amp_y = 2.45, 0.62
page.text(0.6, 3.72, "What is known, and what would test it", fontsize=13, fontweight="semibold")
g = np.linspace(S.lo, S.hi, 1200)
rel = S.relative_density(g, h=0.018)
page.fill_between(sx(g), base_y, base_y + amp_y * rel, color=OBSERVED, alpha=0.85, lw=0, zorder=3)
g_all = np.linspace(S.lo, S.hi, 900)
page.plot(sx(g_all), base_y + amp_y * np.exp(S.amp * np.cos(K * g_all - S.phase)) / 1.017, color=FIT, lw=2, zorder=5, path_effects=halo(3.5))
g_f = np.linspace(S.hi, np.log(NU1), 700)
page.plot(sx(g_f), base_y + amp_y * np.exp(S.amp * np.cos(K * g_f - S.phase)) / 1.017, color=FIT, lw=2, ls=(0, (2.2, 1.6)), zorder=5)
ci = pd.read_csv(ROOT / "tables_r" / "statistical_audit" / "peak_confidence_intervals.csv")
sd_k = 0.085
mid_l = float(np.average(S.x))
for n in range(54, 60):
    c = S.crest(n)
    if c < np.log(NU1):
        half = 1.96 * sd_k * (c - mid_l) / K
        page.fill_between([sx(c - half), sx(c + half)], base_y - 0.02, base_y + amp_y * 1.32, color=FIT, alpha=0.20, lw=0, zorder=2)
        page.text(sx(c) + (0.22 if n == 54 else 0), base_y + amp_y * 1.32 + 0.08, f"{np.exp(c):,.0f}", ha="center", fontsize=9.6, color=INK2)
page.plot([sx(S.hi)] * 2, [base_y - 0.1, base_y + 1.16], color=INK2, lw=0.9, ls=(0, (6, 4)))
page.plot([SX0, SX1], [base_y] * 2, color=INK3, lw=0.8)
for v in (6000, 10000, 20000, 30000, 50000, 70000, 100000):
    page.text(sx(np.log(v)), base_y - 0.22, f"{v:,}", ha="center", fontsize=9.6, color=INK2)
page.text(SX0 - 0.12, base_y - 0.22, "cm⁻¹", ha="right", fontsize=9.6, color=INK2)
page.text(sx(S.hi) + 0.10, 3.72, "Not in the file and not examined: do crests fall here?", fontsize=10.5, fontweight="semibold")
page.add_patch(Rectangle((SX0, 1.02), SX1 - SX0, 0.72, fc="none", ec=HYPOTHESIS, lw=1.1, ls=(0, (4, 2.5))))
page.add_patch(Rectangle((SX0, 1.02), 0.32, 0.72, fc="none", ec=HYPOTHESIS, lw=0.6, hatch="//////"))
turns = K * (S.hi - S.lo) / (2 * np.pi)
page.text(SX0 + 0.50, 1.38, "Hypothesis (WCT): a modulation  δ(E) = A cos(k ln(E/E₀) + φ).  It has the shape of the fit, but the published statement derives neither k nor A, "
          f"and has not been tested.\nThe code's reference winding numbers are 10, 15 and 20; this file spans {turns:.1f} steps, a number set by where the file is cut. No figure here shows a mechanism.",
          fontsize=9.9, va="center", linespacing=1.5)
key(fig, ["ft", "grating", "fit", "prediction", "observed", "hypothesis"], y=0.42, gap=0.36)
save(fig, "fig6_origins")
pd.DataFrame(ion_rows).round(4).to_csv(DERIVED / "neighbour_ion_peaks.csv", index=False)
pd.DataFrame(rule_rows).round(4).to_csv(DERIVED / "selection_rule_amplitudes.csv", index=False)
fam.round(4).to_csv(DERIVED / "transition_array_phasors.csv", index=False)
(DERIVED / "figure6_numbers.json").write_text(json.dumps({
    "window_cm-1": [float(np.exp(lo)), float(np.exp(hi))],
    **{k_: dict(amplitude=v[0], se=v[1], deltaD=v[2], lines=v[3]) for k_, v in out.items()},
    "difference_chi2_2dof": chi2, "difference_sigma_two_sided": float(z),
    "deltaD_without_4d4f_4f5g": left_, "lines_removed": int(gone.sum()), "deltaD_random_removal_median_2.5_97.5": [float(v) for v in np.percentile(rand, [50, 2.5, 97.5])],
    "windings": turns}, indent=1) + "\n")
print(open(DERIVED / "figure6_numbers.json").read(), fam.round(2).to_string())
