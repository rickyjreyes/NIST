"""Shared data access. Reads the repository's frozen data and validation code; writes nothing there."""

from __future__ import annotations

import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
VALIDATION = ROOT / "validation" / "extreme_tail_20m"
DERIVED = HERE / "derived"
FIGURES = HERE / "figures"
sys.path.insert(0, str(VALIDATION))

import etv  # noqa: E402  (the validated data loader, statistic and scan kernel)
import fixedk  # noqa: E402

etv.LIB = HERE / "build" / "libscan.so"  # keep compiled output out of validation/

import re  # noqa: E402

import numpy as np  # noqa: E402

K = etv.K_REF                       # retrospectively fitted log-frequency
PERIOD = 2 * np.pi / K              # one step in ln(wavenumber)
LAM = float(np.exp(PERIOD))         # the same step as a ratio of wavenumbers
PRIMARY = etv.PRIMARY_BINS          # 160

# NIST ASD line_ref codes. The number is the publication, the "c" suffix a comment.
# L18349 = Nave & Johansson, ApJS 204, 1 (2013); comment texts: see README, "Provenance".
SOURCES = {
    "ft": ["L18349c139"],                       # Fourier transform spectra
    "ft_excluded": ["L18349c148", "L18349c145"],  # FT, left out of the level optimization
    "grating": ["L18349c142", "L18349c143"],     # grating spectrograph line lists
}


def shell(conf: str) -> str:
    """Configuration without parent terms: '3d6.(5D).4s' -> '3d6.4s'."""
    return re.sub(r"\.+", ".", re.sub(r"\([^)]*\)", "", str(conf))).strip(".")


class Spectrum:
    """The 9,447 lines, the frozen background and the fitted harmonic at 160 bins."""

    def __init__(self):
        L = etv.load_lines()
        ref = L.line_ref.fillna("").astype(str)
        L["source"] = "other"
        L.loc[ref == "", "source"] = "calculated"  # no observed wavelength: from energy levels
        for name, codes in SOURCES.items():
            L.loc[ref.isin(codes), "source"] = name
        L["nave_johansson"] = ref.str.startswith("L18349")
        L["array"] = L.conf_i.map(shell) + " – " + L.conf_k.map(shell)
        self.lines, self.x = L, L.ell.to_numpy(float)
        self.res = {b: etv.Resolution(L, b) for b in etv.BINS}
        r = self.r = self.res[PRIMARY]
        _, beta, mu0, mu1 = fixedk.fit(r.y[None], r.baseline, r.ell)
        self.mu0, self.mu1, (self.a, self.b) = mu0[0], mu1[0], beta[0, 2:]
        self.amp, self.phase = float(np.hypot(self.a, self.b)), float(np.arctan2(self.b, self.a))
        self.lo, self.hi, self.width = r.edges[0], r.edges[-1], r.edges[1] - r.edges[0]
        self.scan = {b: etv.observed_canonical(q)[0].deltaD.to_numpy() for b, q in self.res.items()}
        self.obs = {b: float(s.max()) for b, s in self.scan.items()}

    def crest(self, n):
        """ln(wavenumber) of crest n of the fitted harmonic."""
        return (self.phase + 2 * np.pi * np.asarray(n)) / K

    def background(self, ell):
        """Fitted smooth background, lines per unit ln(wavenumber)."""
        return np.exp(np.interp(ell, self.r.ell, np.log(self.mu0))) / self.width

    def relative_density(self, ell, sel=None, h=0.012):
        """Kernel line density over the smooth background (1 = background).

        Gaussian kernel, s.d. h in ln(wavenumber); lines are reflected at the two ends.
        """
        x = self.x if sel is None else self.x[sel]
        x = np.concatenate([x, 2 * self.lo - x, 2 * self.hi - x])
        x = np.sort(x[(x > self.lo - 6 * h) & (x < self.hi + 6 * h)])
        cells = np.arange(self.lo - 6 * h, self.hi + 6 * h, h / 12)
        count = np.histogram(x, cells)[0]
        g = np.exp(-0.5 * (np.arange(-60, 61) / 12) ** 2)
        dens = np.convolve(count, g / g.sum(), "same") / (h / 12)
        return np.interp(ell, 0.5 * (cells[1:] + cells[:-1]), dens) / self.background(ell)


def quasi_poisson(y, offset, X):
    """Poisson fit with an offset; covariance scaled by the Pearson dispersion (>= 1)."""
    beta = np.zeros(X.shape[1])
    beta[0] = np.log(max(y.sum(), 1e-9) / offset.sum())
    for _ in range(60):
        mu = offset * np.exp(X @ beta)
        step = np.linalg.solve((X * mu[:, None]).T @ X, X.T @ (y - mu))
        beta += step
        if np.abs(step).max() < 1e-11:
            break
    mu = offset * np.exp(X @ beta)
    phi = float(((y - mu) ** 2 / mu).sum() / (len(y) - X.shape[1]))
    return beta, np.linalg.inv((X * mu[:, None]).T @ X) * max(phi, 1.0), phi


def windows(S: Spectrum):
    """Amplitude and phase of the fixed-k harmonic in each full window of one step."""
    out = []
    r = S.r
    first = int(np.ceil((K * S.lo - S.phase) / (2 * np.pi) + 0.25))
    for n in range(first, 60):
        c = S.crest(n)
        if c + PERIOD / 4 > S.hi:
            break
        m = np.abs(r.ell - c) <= PERIOD / 2
        t = K * (r.ell[m] - c)
        beta, cov, phi = quasi_poisson(r.y[m], S.mu0[m], np.column_stack([np.ones(m.sum()), np.cos(t), np.sin(t)]))
        out.append(dict(n=n, crest=float(c), wavenumber=float(np.exp(c)), lines=int(r.y[m].sum()),
                        cos=beta[1], sin=beta[2], cov=cov[1:, 1:], dispersion=phi))
    return out
