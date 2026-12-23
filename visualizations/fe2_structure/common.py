"""Shared data access and style for the Fe II visualization package.

Every observed quantity is recomputed with the repository's unchanged canonical
scanner (scripts/nist_wct_log_spectral_scan_FIXED.py) through the frozen settings
in validation/extreme_tail_20m/etv.py. Monte Carlo quantities are read from the
committed artifacts of that validation; nothing here re-runs or alters them.
"""

from __future__ import annotations

import json
import math
import sys
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
VAL = ROOT / "validation" / "extreme_tail_20m"
ART = VAL / "artifacts"
OUT = HERE / "out"
OUT.mkdir(exist_ok=True)
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(VAL))

import nist_wct_log_spectral_scan_FIXED as canon  # noqa: E402
import etv  # noqa: E402  (frozen constants only; the C++ kernel is never built here)

K_REF = etv.K_REF                     # 31.3265306122449
K_GRID = etv.K_GRID                   # 2,500 points on [0.5, 80]
BINS = etv.BINS                       # (120, 160, 200)
PRIMARY = etv.PRIMARY_BINS            # 160
RATIO = math.exp(2 * math.pi / K_REF)  # multiplicative recurrence, ~1.2221
DOMINANT_REF = "L18349c139"


# ----------------------------------------------------------------- data
@lru_cache(None)
def lines() -> pd.DataFrame:
    """Fe II lines exactly as the canonical scanner cleans them (9,447 unique wavenumbers)."""
    df = etv.load_lines()
    for c in ("intens", "Aki(s^-1)", "Ei(cm-1)", "Ek(cm-1)"):
        if c in df:
            df[c + "_num"] = pd.to_numeric(df[c].astype(str).str.extract(r"([-+0-9.eE]+)")[0], errors="coerce")
    df["line_ref"] = df["line_ref"].astype(str).str.strip()
    return df


@lru_cache(None)
def resolution(bins: int = PRIMARY):
    return etv.Resolution(lines(), bins)


@lru_cache(None)
def observed_scan(bins: int = PRIMARY, sigma: float = etv.SIGMA):
    """Canonical observed scan curve (DataFrame with k, deltaD, amplitude, phase) and best row."""
    r = resolution(bins)
    base = r.baseline if sigma == etv.SIGMA else etv.baseline_of(r.y, sigma)
    scan, best, _ = canon.scan_k(r.ell, r.y, base, K_GRID, etv.DEGREE)
    return scan, best


def harmonic_fit(bins: int = PRIMARY, k: float = K_REF):
    """Fitted (a, b, A, phi, mu0, mu1) at frequency k with the frozen baseline and drift.
    Model: log mu = log B + X0 beta + a cos(k ell) + b sin(k ell) = ... + A cos(k ell + phi_c),
    canonical phase convention phi_c = atan2(-b, a)."""
    r = resolution(bins)
    X0 = canon.design_poly(r.ell, etv.DEGREE)
    X1 = np.column_stack([X0, np.cos(k * r.ell), np.sin(k * r.ell)])
    beta, _, mu1 = canon.fit_poisson_loglinear(r.y, r.baseline, X1)
    _, _, mu0 = canon.fit_poisson_loglinear(r.y, r.baseline, X0)
    a, b = beta[-2], beta[-1]
    return dict(a=a, b=b, A=math.hypot(a, b), phi=math.atan2(-b, a), mu0=mu0, mu1=mu1, beta=beta)


def json_art(name):
    return json.loads((ART / name).read_text())


# ---------------------------------------------------------------- style
BG = "#0e1014"
FG = "#e8eaed"
MUTED = "#9aa0a6"
FAINT = "#5f6368"
GRID = "#2a2e35"
BLUE = "#338ced"
ORANGE = "#e76624"
AQUA = "#00a888"
VIOLET = "#9a7cf0"
GOLD = "#d9a441"
RED = "#e5484d"


def style():
    import matplotlib as mpl
    from matplotlib import font_manager as fm
    for f in Path("/usr/share/fonts/opentype/inter").glob("Inter-*.otf"):
        try:
            fm.fontManager.addfont(str(f))
        except Exception:
            pass
    mpl.rcParams.update({
        "figure.facecolor": BG, "axes.facecolor": BG, "savefig.facecolor": BG,
        "text.color": FG, "axes.labelcolor": MUTED, "axes.edgecolor": GRID,
        "xtick.color": MUTED, "ytick.color": MUTED, "font.family": ["Inter", "DejaVu Sans"],
        "font.size": 11, "axes.titlesize": 13, "axes.spines.top": False, "axes.spines.right": False,
        "mathtext.fontset": "custom", "mathtext.rm": "Inter", "mathtext.it": "Inter:italic",
        "mathtext.bf": "Inter:bold", "pdf.fonttype": 42, "svg.fonttype": "none",
        "axes.unicode_minus": False,
    })


def save(fig, name, dpi=200):
    fig.savefig(OUT / f"{name}.png", dpi=dpi)
    fig.savefig(OUT / f"{name}.pdf")
    print("wrote", OUT / f"{name}.png", "and .pdf")


def footnote(fig, text, y=0.012, x=0.05, size=8.2):
    fig.text(x, y, text, color=FAINT, fontsize=size, ha="left", va="bottom", linespacing=1.55)


def title(fig, main, sub=None, x=0.05, y=0.955, size=26):
    fig.text(x, y, main, color=FG, fontsize=size, fontweight="semibold", va="top")
    if sub:
        fig.text(x, y - 0.045, sub, color=MUTED, fontsize=12.5, va="top", linespacing=1.6)


def sigma_of_p(p):
    from scipy.stats import norm
    return float(norm.isf(p))
