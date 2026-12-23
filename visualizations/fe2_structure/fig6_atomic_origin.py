"""Figure 6. Atomic spectral origin and independent validation.

A  Transition atlas: every one of the 9,447 lines placed by its lower-level energy E_i and
   its ln-wavenumber, over the crest bands of the fitted k = 31.33 harmonic; a marginal shows
   which reference supplies the lines at each ln-wavenumber.
B  Contribution ledger: an exact additive split of the harmonic's in-phase excess
   (defined below) by reference source, selection-rule class and transition family.
C  The dominant reference, from the committed sensitivity table
   (validation/extreme_tail_20m/artifacts/sensitivity_subsets.csv).
D  Evidence tiers: what is measured, what is fitted, what is hypothetical, what would test it.

In-phase excess of a group g of lines (160 bins, frozen baseline width 6 bins):
    U_g = sum_b (y_gb - G6[y_g]_b) cos(k ell_b + phi)
where y_g are the group's counts and G6 the canonical Gaussian smoother. G6 is linear, so
the U_g of any partition sum exactly to the total U of the full list. This is a descriptive
decomposition computed for this figure; it carries no p-value.
"""

import re

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from matplotlib.transforms import blended_transform_factory

import common as c

c.style()
etv = c.etv
d = c.lines().copy()
r = c.resolution(160)
h = c.harmonic_fit(160)
K, PHI = c.K_REF, h["phi"]
N = len(d)


# ------------------------------------------------------------------ labels from NIST metadata
def outer(conf):
    """Outer-electron part of a configuration: '3d6.(5D).4d' -> '4d', '3d7' -> '3d7'."""
    toks = [t for t in str(conf).split(".") if t and not t.startswith("(")]
    return toks[0] if len(toks) == 1 else "".join(toks[1:])


LS_TERM = re.compile(r"^(?:[a-z] )?(\d)[SPDFGHIKLMN]\*?$")


def spin(term):
    m = LS_TERM.match(str(term).strip())
    return int(m.group(1)) if m else None


d["family"] = d.conf_i.map(outer) + " → " + d.conf_k.map(outer)
si, sk = d.term_i.map(spin), d.term_k.map(spin)
forbidden = d.Type.notna()
d["rule"] = np.where(forbidden, "forbidden (M1, E2)",
                     np.where(si.isna() | sk.isna(), "E1, non-LS term (J1K)",
                              np.where(si == sk, "E1, ΔS = 0", "E1, ΔS ≠ 0 (intercombination)")))
d["source"] = np.where(d.line_ref == c.DOMINANT_REF, c.DOMINANT_REF,
                       np.where(d.line_ref.str.startswith("L18349"), "other L18349 tables",
                                np.where(d.line_ref.isin(["", "nan"]), "no reference listed", "other references")))
odd = d.term_i.astype(str).str.contains(r"\*") != d.term_k.astype(str).str.contains(r"\*")
PARITY_E1 = float(odd[~forbidden].mean())

COSB = np.cos(K * r.ell + PHI)
U_TOTAL = float(np.sum((r.y - r.baseline) * COSB))


def excess(mask):
    y = np.histogram(d.ell[mask], bins=r.edges)[0].astype(float)
    return float(np.sum((y - etv.baseline_of(y)) * COSB))


def ledger(col, order=None, top=None):
    counts = d[col].value_counts()
    keys = order or list(counts.index[:top])
    rows = [(k_, counts[k_] / N, excess((d[col] == k_).to_numpy()) / U_TOTAL) for k_ in keys]
    rest = ~d[col].isin(keys)
    if rest.any():
        rows.append((f"all other {col if col != 'family' else 'families'} ({d.loc[rest, col].nunique()})",
                     rest.mean(), excess(rest.to_numpy()) / U_TOTAL))
    return rows


SRC = ledger("source", [c.DOMINANT_REF, "other L18349 tables", "other references", "no reference listed"])
RULE = ledger("rule", ["E1, ΔS = 0", "E1, ΔS ≠ 0 (intercombination)", "E1, non-LS term (J1K)", "forbidden (M1, E2)"])
FAM = ledger("family", top=9)
assert abs(sum(u for *_, u in SRC) - 1) < 1e-9 and abs(sum(u for *_, u in FAM) - 1) < 1e-9

def pct(v):
    return f"{int(round(v * 100))}%"


FAMCOL = {"4p → 4d": c.AQUA, "4d → 4f": c.VIOLET, "4f → 5g": c.GOLD, "4s → 4p": c.ORANGE, "4p → 5d": "#e07bb5"}

fig = plt.figure(figsize=(17, 15.6))
c.title(fig, "Where in the atom the k = 31.33 harmonic sits",
        "Each Fe II line joins two catalogued energy levels. Placing the lines by level energy and by ln(wavenumber) shows which reference\n"
        "tables, selection-rule classes and transition families carry the fitted harmonic, and how far that is from a physical explanation.")

# ------------------------------------------------------------------ A: transition atlas
ax = fig.add_axes([0.06, 0.455, 0.43, 0.33])
lo_ell, hi_ell = r.edges[0], r.edges[-1]
n0 = int(np.floor((K * lo_ell + PHI) / (2 * np.pi))) - 1
for n in range(n0, n0 + 14):
    a_, b_ = (2 * np.pi * n - np.pi / 2 - PHI) / K, (2 * np.pi * n + np.pi / 2 - PHI) / K
    ax.axhspan(a_, b_, color="white", alpha=0.055, lw=0)
    ax.axhline((2 * np.pi * n - PHI) / K, color="white", alpha=0.12, lw=0.6)
Ei = d["Ei(cm-1)_num"].to_numpy() / 1e3
grp = d.family.where(d.family.isin(FAMCOL), "other")
m = (grp == "other").to_numpy()
ax.scatter(Ei[m], d.ell[m], s=2.2, color=c.FAINT, alpha=0.55, lw=0, rasterized=True)
for f, col in FAMCOL.items():
    mm = (grp == f).to_numpy()
    ax.scatter(Ei[mm], d.ell[mm], s=3.2, color=col, alpha=0.85, lw=0, rasterized=True)
ax.set_ylim(lo_ell, hi_ell)
ax.set_xlim(-2, 124)
ax.set_xlabel("lower-level energy E_i (10³ cm⁻¹)")
ax.set_ylabel("ln(wavenumber / cm⁻¹)")
sec = ax.secondary_yaxis("left", functions=(lambda v: v, lambda v: v))
sec.set_visible(False)
for i, (f, col) in enumerate(list(FAMCOL.items()) + [("other families", c.FAINT)]):
    ax.text(0.015, 0.30 - i * 0.048, f, transform=ax.transAxes, color=col, fontsize=9.5, ha="left", va="top",
            fontweight="semibold", bbox=dict(boxstyle="square,pad=0.15", fc=c.BG, ec="none", alpha=0.75))
fig.text(0.06, 0.845, "A  ·  Transition atlas", color=c.FG, fontsize=13, fontweight="semibold")
fig.text(0.06, 0.825, "Every line, placed by its lower level and its ln(wavenumber). Columns are lines sharing a lower level;\n"
         f"light bands are the crests of the fitted harmonic (cos(kℓ + φ) > 0), {np.ptp(r.edges) * K / (2 * np.pi):.1f} turns across the list.",
         color=c.MUTED, fontsize=9.5, va="top", linespacing=1.45)

# marginal: which reference supplies each ln-wavenumber bin
mx = fig.add_axes([0.495, 0.455, 0.055, 0.33], sharey=ax)
dom = np.histogram(d.ell[d.source == c.DOMINANT_REF], bins=r.edges)[0]
oth = np.histogram(d.ell[d.source != c.DOMINANT_REF], bins=r.edges)[0]
ctr = 0.5 * (r.edges[1:] + r.edges[:-1])
hgt = np.diff(r.edges)
mx.barh(ctr, dom, height=hgt, color=c.BLUE, lw=0)
mx.barh(ctr, oth, left=dom, height=hgt, color=c.FAINT, lw=0)
mx.set_xlim(0, (dom + oth).max() * 1.05)
mx.tick_params(labelleft=False, left=False)
mx.set_xticks([0, 100])
mx.set_xlabel("lines / bin", fontsize=8.5)
mx.text(0.5, 1.01, c.DOMINANT_REF, color=c.BLUE, fontsize=8, ha="center", va="bottom", transform=mx.transAxes)
mx.text(0.5, 1.045, "other refs", color=c.MUTED, fontsize=8, ha="center", va="bottom", transform=mx.transAxes)

# ------------------------------------------------------------------ B: contribution ledger
bx = fig.add_axes([0.745, 0.455, 0.21, 0.33])
rows, y, ylab, ycol, heads = [], 0, [], [], []
for head, block in (("Reference source", SRC), ("Selection-rule class", RULE), ("Transition family (lower → upper)", FAM)):
    heads.append((y, head))
    y += 1
    for lab, ns, us in block:
        rows.append((y, ns, us, FAMCOL.get(lab, c.BLUE if lab == c.DOMINANT_REF else c.MUTED)))
        ylab.append((y, lab))
        y += 1
    y += 0.6
for yy, ns, us, col in rows:
    bx.barh(yy, ns, height=0.78, color="none", ec=c.MUTED, lw=0.8)
    bx.barh(yy, us, height=0.42, color=col, lw=0)
    bx.text(max(ns, us, 0) + 0.012, yy, f"{pct(ns)} → {pct(us)}", color=c.FG if abs(us - ns) > 0.05 else c.MUTED,
            fontsize=8.2, va="center")
for yy, lab in ylab:
    bx.text(-0.02, yy, lab, color=FAMCOL.get(lab, c.FG), fontsize=8.6, ha="right", va="center")
for yy, head in heads:
    bx.text(-0.02, yy, head, color=c.MUTED, fontsize=9, ha="right", va="center", fontstyle="italic")
bx.axvline(0, color=c.FAINT, lw=0.8)
bx.set_ylim(y - 0.4, -0.8)
bx.set_xlim(-0.05, 0.98)
bx.set_yticks([])
bx.set_xticks([0, 0.25, 0.5, 0.75], ["0", "25%", "50%", "75%"])
bx.spines["left"].set_visible(False)
bx.set_xlabel("outline: share of lines · fill: share of in-phase excess U")
fig.text(0.585, 0.845, "B  ·  Who carries the harmonic", color=c.FG, fontsize=13, fontweight="semibold")
fig.text(0.585, 0.825, f"Exact additive split of U = {U_TOTAL:,.0f} (counts above each group's own smooth envelope, projected\n"
         "on the fitted harmonic). Groups that carry more than their share of lines push the fill past the outline.",
         color=c.MUTED, fontsize=9.5, va="top", linespacing=1.45)

# ------------------------------------------------------------------ C: dominant reference
sub = pd.read_csv(c.ART / "sensitivity_subsets.csv")
NAMES = {"all_lines": "all lines", "dominant_reference_only": f"{c.DOMINANT_REF} only",
         "all_other_references": "all other references", "drop_weakest_10pct": "drop weakest 10%",
         "drop_weakest_25pct": "drop weakest 25%", "drop_weakest_50pct": "drop weakest 50%",
         "ritz_air_wavelength": "Ritz wavelengths", "observed_air_wavelength": "observed wavelengths"}
cx = fig.add_axes([0.20, 0.07, 0.19, 0.265])
lab_tr = blended_transform_factory(cx.transAxes, cx.transData)
for i, (key, lab) in enumerate(NAMES.items()):
    g = sub[sub.subset == key].set_index("bins")
    n_ = int(g.n_lines.iloc[0])
    col = c.BLUE if key == "dominant_reference_only" else (c.ORANGE if key == "all_other_references" else c.MUTED)
    cx.barh(i, g.loc[160, "deltaD_at_k_ref"], height=0.55, color=col, alpha=0.9 if col != c.MUTED else 0.55, lw=0)
    for b, mk in ((120, "|"), (200, "|")):
        cx.plot(g.loc[b, "deltaD_at_k_ref"], i, mk, color=c.FG, ms=9, mew=1.2)
    kb = g.k_best.to_numpy()
    near = np.abs(kb / K - 1) < 0.02
    ktxt = " / ".join(f"{v:.1f}" for v in kb)
    cx.text(410, i, ktxt, color=c.AQUA if near.all() else c.ORANGE, fontsize=8.6, va="center")
    cx.text(-0.03, i, f"{lab}  ({n_:,})", transform=lab_tr, color=c.FG if col == c.MUTED else col, fontsize=8.8,
            ha="right", va="center")
cx.set_ylim(len(NAMES) - 0.4, -0.6)
cx.set_xlim(0, 400)
cx.set_yticks([])
cx.spines["left"].set_visible(False)
cx.set_xlabel("ΔD at k = 31.33 (bar: 160 bins; ticks: 120, 200)")
cx.grid(axis="x", color=c.GRID, lw=0.5)
fig.text(0.06, 0.395, "C  ·  One reference table carries the peak", color=c.FG, fontsize=13, fontweight="semibold")
fig.text(0.06, 0.375, f"{(d.source == c.DOMINANT_REF).sum():,} of {N:,} lines ({(d.source == c.DOMINANT_REF).mean():.0%}) come from reference code {c.DOMINANT_REF}. Alone they\n"
         "give a larger ΔD; the other 3,579 give 29, with best k 10.3 / 10.4 / 32.2.\n"
         "Right column: best k at 120 / 160 / 200 bins; aqua = within 2% of 31.33.",
         color=c.MUTED, fontsize=9.5, va="top", linespacing=1.45)

# ------------------------------------------------------------------ D: evidence tiers
bat = pd.read_csv(c.ROOT / "outputs" / "batch_neighbors" / "batch_results.csv")
bat = bat[bat["mode"].str.startswith("full")]
tiers = [
    ("ESTABLISHED  ·  measured", c.FG, "-", 0.10,
     f"9,447 catalogued Fe II lines with level assignments; E1 lines change parity ({PARITY_E1:.0%}), as the selection rule requires.\n"
     f"The ΔD(k) peak at 31.33 is a property of this list. {SRC[0][1]:.0%} of lines and {SRC[0][2]:.0%} of the in-phase excess come from one reference table."),
    ("RETROSPECTIVE  ·  fitted and frozen statistics", c.BLUE, "-", 0.0,
     "k and φ were fitted to these lines. Frozen Poisson null: 0 of 20M,\n"
     "5.33σ. Backgrounds that reproduce the spectrum's correlations:\n"
     "1.59σ and 2.58σ. Exploratory scans of other ions in the same\n"
     "database, k chosen by scan, peak where shown (right)."),
    ("HYPOTHETICAL  ·  WCT mechanism", c.VIOLET, (0, (5, 3)), 0.0,
     "A log-periodic modulation of the transition density with ratio λ = e^(2π/k) = 1.2221. No mechanism is derived from atomic\n"
     "structure in this repository, none is tested by panels A–C, and 5.33σ against a Poisson model does not imply one."),
    ("FUTURE  ·  independent test", c.GOLD, (0, (1.5, 2.5)), 0.0,
     "Stated in advance: k = 31.33. Needed: an independently compiled Fe II line list (not from the L18349 tables), a background\n"
     "that reproduces that list's correlations, and a physical account of why the structure is periodic in ln(wavenumber)."),
]
x0, w, top, gap = 0.50, 0.46, 0.365, 0.01
HGT = [0.066, 0.088, 0.066, 0.066]
yb = top + gap
for i, (head, col, ls, fill, body) in enumerate(tiers):
    hgt_t = HGT[i]
    yb = yb - gap - hgt_t
    box = FancyBboxPatch((x0, yb), w, hgt_t, boxstyle="round,pad=0.002,rounding_size=0.006", transform=fig.transFigure,
                         fc=col if fill else "none", ec=col, lw=1.4, ls=ls)
    if fill:
        box.set_facecolor((*plt.matplotlib.colors.to_rgb(col), fill))
    fig.add_artist(box)
    fig.text(x0 + 0.01, yb + hgt_t - 0.012, head, color=col, fontsize=10.5, fontweight="semibold", va="top")
    fig.text(x0 + 0.01, yb + hgt_t - 0.030, body, color=c.FG if i == 0 else c.MUTED, fontsize=8.7, va="top", linespacing=1.4)
    if i == 1:
        kx = fig.add_axes([x0 + 0.33, yb + 0.014, 0.115, hgt_t - 0.024])
        kx.set_facecolor("none")
        kx.axvline(K, color=c.AQUA, lw=1.2)
        for j, (lab, g) in enumerate(bat.groupby("label", sort=False)):
            kx.plot(g.k_best, np.full(len(g), j), "o", ms=3.5, color=c.MUTED, mfc="none", mew=1)
            kx.text(8.5, j, f"{lab.title()} II", color=c.MUTED, fontsize=7.5, va="center", ha="right")
        kx.set_xlim(10, 75)
        kx.set_ylim(-0.8, bat.label.nunique() - 0.2)
        kx.set_yticks([])
        kx.set_xticks([15, 31.33, 66], ["15", "31.33", "66"], fontsize=7.5)
        kx.text(K, bat.label.nunique() - 0.1, "k_ref", color=c.AQUA, fontsize=7.5, ha="center", va="bottom")
        kx.tick_params(length=2, pad=1)
        for s_ in ("left", "right", "top"):
            kx.spines[s_].set_visible(False)
fig.text(x0, 0.395, "D  ·  Four kinds of statement, kept apart", color=c.FG, fontsize=13, fontweight="semibold")

c.footnote(fig,
           "Data: data/Fe_lines.csv (NIST ASD export) cleaned by the canonical scanner; 160 bins, frozen baseline G6 (Gaussian, 6 bins), k = 31.3265306, φ from the frozen Poisson fit. "
           "U_g = Σ_b (y_gb − G6[y_g]_b) cos(kℓ_b + φ); groups sum exactly to U.\n"
           "Families: outer-electron configurations conf_i → conf_k. ΔS from LS term multiplicities; J1K terms (e.g. 2[7/2]*) have no LS spin. Forbidden: NIST Type M1/E2. "
           "C: artifacts/sensitivity_subsets.csv. D (ions): outputs/batch_neighbors/batch_results.csv, 120/160/200 bins, scan-selected k.",
           y=0.008, x=0.05, size=7.8)
c.save(fig, "fig6_atomic_origin")
