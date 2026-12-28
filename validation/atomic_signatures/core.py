"""Frequency and phase signatures: spectra, frozen-parameter statistics, null models. See PROTOCOL.md."""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / "extreme_tail_20m")]
import alt_nulls  # noqa: E402
import etv  # noqa: E402

etv.LIB = HERE / "build" / "libscan.so"
KG = etv.K_GRID
X_MID, X_RYD, EV = 20000.0, 109737.316, 8065.543937  # 1/cm; 1 eV in 1/cm
OLD = {"Fe_I": ("Fe", 1), "Fe_II": ("Fe", 2), "Fe_III": ("Fe", 3), "Cr_I": ("Cr", 1), "Cr_II": ("Cr", 2),
       "Ti_I": ("Ti", 1), "Ti_II": ("Ti", 2), "Mn_II": ("Mn", 2), "Co_II": ("Co", 2)}
SURVEY = ["Sc_I", "V_I", "V_II", "Hf_I", "W_I", "W_II", "Th_I", "Th_II"]
FIRST17 = list(OLD) + SURVEY
CLIP = 10.0


def wrap(a):
    """Angle in (-pi, pi]."""
    return np.pi - np.mod(np.pi - np.asarray(a, float), 2 * np.pi)


def phase_at(phi0, k, x0):
    """Phase for reference x0, given the phase phi0 for ln(x) itself (x0 = 1 per cm)."""
    return wrap(phi0 + k * np.log(x0))


def spectra():
    """All ions with at least 200 lines in range: name -> number of lines."""
    names = FIRST17 + sorted(p.stem for p in (HERE / "data" / "nist").glob("*.csv") if p.stem not in FIRST17)
    n = {s: len(load(s)) for s in names}
    return {s: v for s, v in n.items() if v >= 200}


def load(name):
    """Cleaned line list; label columns that NIST leaves out are added empty."""
    L = read(name)
    for c in ("conf_i", "term_i", "J_i", "conf_k", "term_k", "J_k", "line_ref"):
        if c not in L:
            L[c] = ""
    return L


def read(name):
    c = etv.canon
    if name in OLD:
        el, ion = OLD[name]
        return c.clean_lines(c.read_nist_csv(etv.ROOT / "data" / f"{el}_lines.csv"), ion=ion)
    d = HERE.parent / "expanded_spectra" / "nist" if name in SURVEY else HERE / "data" / "nist"
    return c.clean_lines(c.read_nist_csv(d / f"{name}.csv"), ion=None)


def setup(lines):
    keep = etv.load_lines
    etv.load_lines = lambda: lines
    try:
        return alt_nulls.Setup()
    finally:
        etv.load_lines = keep


def fit(Y, B, ell, k, iters=60):
    """Batched Poisson fits without and with a harmonic. Y [T,n]; k scalar or [T].

    Returns c, s (cos and sin coefficients), mu0, mu1, cov (T,2,2) of (c, s).
    """
    Y = np.atleast_2d(np.asarray(Y, float))
    T, n = Y.shape
    B = np.maximum(np.broadcast_to(B, Y.shape), etv.canon.EPS)
    k = np.broadcast_to(np.asarray(k, float), (T,))
    z = (ell - ell.mean()) / ell.std()
    X = np.stack([np.ones((T, n)), np.broadcast_to(z, (T, n)), np.cos(k[:, None] * ell), np.sin(k[:, None] * ell)], 2)
    out = []
    for p in (2, 4):
        D = X[:, :, :p]
        b = np.zeros((T, p))
        b[:, 0] = np.log(np.maximum(Y.sum(1), 1e-9) / B.sum(1))
        for _ in range(iters):
            mu = B * np.exp(np.clip(np.einsum("tnp,tp->tn", D, b), -CLIP, CLIP))
            H = np.einsum("tnp,tn,tnq->tpq", D, mu, D, optimize=True) + 1e-8 * np.eye(p)
            st = np.linalg.solve(H, np.einsum("tnp,tn->tp", D, Y - mu)[..., None])[..., 0]
            st *= np.minimum(1, 2 / np.maximum(np.abs(st).max(1), 1e-12))[:, None]
            b += st
            if np.abs(st).max() < 1e-7:
                break
        out.append((b, B * np.exp(np.clip(np.einsum("tnp,tp->tn", D, b), -CLIP, CLIP)), H))
    (_, m0, _), (b, m1, H) = out
    return b[:, 2], b[:, 3], m0, m1, np.linalg.inv(H)[:, 2:, 2:]


def phi_of(c, s):
    """c cos(k l) + s sin(k l) = A cos(k l + phi)."""
    return np.arctan2(-s, c)


def frozen_score(Y, mu0, c, s, k, ell):
    """2 log likelihood ratio of the frozen harmonic, with the total held at that of the baseline."""
    h = np.exp(np.clip(c[:, None] * np.cos(k[:, None] * ell) + s[:, None] * np.sin(k[:, None] * ell), -CLIP, CLIP))
    m = mu0 * h
    m *= (mu0.sum(1) / m.sum(1))[:, None]
    return 2 * (Y * np.log(m / mu0)).sum(1)


SINGULAR = {"rows": 0, "scans": 0}


def scan(scanner, Y, B, **kw):
    """Double-precision scan. Single precision fails at low k on short ranges, so it is never used here.

    A k at which the fit is singular (tiny training sets in sparse spectra) is not a candidate peak;
    data and simulations are treated alike and the number of affected rows is recorded.
    A row with no valid frequency at all returns -inf; Holdout then makes no prediction.
    """
    out = scanner.scan(Y, B, double=True, **kw)
    SINGULAR["scans"] += len(out[0])
    bad = np.flatnonzero(~np.isfinite(out[0]))
    if len(bad):
        SINGULAR["rows"] += len(bad)
        Y, B = np.atleast_2d(Y), np.asarray(B)
        c = scanner.scan(Y[bad], B if B.ndim == 1 else B[bad], double=True, curves=True)[3]
        c[~np.isfinite(c)] = -np.inf
        out[0][bad], out[1][bad] = c.max(1), c.argmax(1)
        if len(out) > 3:
            out[3][bad] = c
        if np.isnan(out[0]).any():
            raise FloatingPointError("scan returned NaN")
    return out


class Holdout:
    """Train on one set of bins, freeze k, phi and A, score the other set."""

    def __init__(self, ell, train, test):
        self.ell, self.a, self.b = ell, train, test
        self.scan = etv.Scanner(ell[train])

    def run(self, Y, B):
        a, b, ell = self.a, self.b, self.ell
        top, i, *_ = scan(self.scan, Y[:, a], B[:, a])
        k, none = KG[i], np.isneginf(top)
        c, s, *_ = fit(Y[:, a], B[:, a], ell[a], k)
        c, s = np.where(none, 0, c), np.where(none, 0, s)
        c2, s2, m0, _, _ = fit(Y[:, b], B[:, b], ell[b], k)
        return frozen_score(Y[:, b], m0, c, s, k, ell[b]), np.where(none, 0, np.cos(phi_of(c, s) - phi_of(c2, s2))), k


class Battery:
    """Block, halves and full-scan statistics for one spectrum. Cuts are fixed by the observed line counts."""

    NAMES = ("T4", "C4", "T2", "C2", "maxD", "D_wct", "D_gw")

    def __init__(self, S):
        r = S.res[1]
        self.r, self.S = r, S
        u = (np.cumsum(r.y) - r.y / 2) / r.y.sum()
        idx = np.arange(r.bins)
        mk = lambda n: [Holdout(r.ell, idx[g != i], idx[g == i]) for g in [np.minimum((u * n).astype(int), n - 1)] for i in range(n)]
        self.four, self.two = mk(4), mk(2)
        self.full = etv.Scanner(r.ell)

    def run(self, Y):
        """Returns statistics [7, T], the full-data k [T] and the fold k [4, T]."""
        Y = np.atleast_2d(Y)
        B = etv.baseline_of(Y)
        f = [h.run(Y, B) for h in self.four]
        t = [h.run(Y, B) for h in self.two]
        M, A, _ = scan(self.full, Y, B)
        D = []
        for k in (K_WCT, K_GW):
            _, _, m0, m1, _ = fit(Y, B, self.r.ell, k)
            D.append(2 * (Y * np.log(m1 / m0) - (m1 - m0)).sum(1))
        st = [sum(x[0] for x in f), np.mean([x[1] for x in f], 0), sum(x[0] for x in t), np.mean([x[1] for x in t], 0), M, *D]
        return np.array(st), KG[A], np.array([x[2] for x in f])


K_WCT = 2 * np.pi / np.log(np.sqrt(1.5))
K_GW = 9.7


def cox160(S, g, T, s, L, harmonic=None):
    """Cox counts at 160 bins; harmonic = (A, k, phi for ln x), scalars or [T,1]."""
    lam = S.envelope * np.exp(alt_nulls.ou_field(g, T, s, L, S.cell) - 0.5 * s * s)
    if harmonic is not None:
        A, k, p = harmonic
        c = S.lo + S.cell * (np.arange(alt_nulls.FINE) + 0.5)
        h = np.exp(A * np.cos(k * c[None] + p))
        lam = lam * h / ((S.envelope * h).sum(1, keepdims=True) / S.envelope.sum())
    return g.poisson(lam).reshape(T, 160, -1).sum(2).astype(float)


GRID_S = np.arange(0.15, 1.201, 0.05)
GRID_L = [.001, .0015, .002, .003, .005, .0075, .01, .015, .02, .03, .045, .07, .1, .15, .2, .3, .5]


def tune_cox(S, k, reps=200):
    """Match the dispersion left at three resolutions after removing the harmonic at k (as in expanded_spectra)."""
    disp = lambda Y, ell: (lambda m: ((Y - m) ** 2 / m).sum(1) / (Y.shape[1] - 4))(np.maximum(fit(Y, etv.baseline_of(Y), ell, k)[3], 1e-9))
    tg = np.array([disp(r.y[None], r.ell)[0] for r in S.res])
    t = []
    for i, s in enumerate(GRID_S):
        for j, L in enumerate(GRID_L):
            Y = alt_nulls.cox_counts(S, etv.rng_for(60, i * 100 + j), reps, s, L)
            sim = np.array([disp(y, r.ell).mean() for y, r in zip(Y, S.res)])
            t.append((float(((sim - tg) ** 2).sum()), float(s), float(L)))
    return sorted(t)[:5]


def bin160(ell, S):
    e = S.res[1].edges
    return np.histogram(np.clip(ell, e[0], e[-1]), e)[0].astype(float)
