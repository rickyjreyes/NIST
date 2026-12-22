"""Shared code for the extreme-tail validation: frozen inputs, kernel, joint null.

The canonical scanner is imported, never modified; every observed value and every
preprocessing step comes from it.
"""

from __future__ import annotations

import ctypes
import hashlib
import subprocess
import sys
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter1d

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import nist_wct_log_spectral_scan_FIXED as canon  # noqa: E402

DATA = ROOT / "data" / "Fe_lines.csv"
ION = 2
BINS = (120, 160, 200)
PRIMARY_BINS = 160
SIGMA = 6.0
DEGREE = 1
K_GRID = np.linspace(0.5, 80.0, 2500)
K_REF = 31.3265306122449
K_REF_INDEX = int(np.argmin(np.abs(K_GRID - K_REF)))
ENTROPY = 20261222
N_PRIMARY = 20_000_000


def sha256(path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def rng_for(stream: int, batch: int) -> np.random.Generator:
    seq = np.random.SeedSequence(entropy=ENTROPY, spawn_key=(stream, batch))
    return np.random.Generator(np.random.PCG64DXSM(seq))


def load_lines():
    return canon.clean_lines(canon.read_nist_csv(DATA), ion=ION)


def baseline_of(y: np.ndarray, sigma: float = SIGMA) -> np.ndarray:
    """Canonical Gaussian baseline; y may be [n] or [trials, n]."""
    return np.maximum(gaussian_filter1d(np.asarray(y, float), sigma=sigma, mode="nearest", axis=-1), canon.EPS)


class Resolution:
    """Everything frozen at one histogram resolution."""

    def __init__(self, lines, bins: int):
        binned = canon.build_binned(lines, bins, None, None)
        self.bins = bins
        self.y = binned["count"].to_numpy(float)
        self.ell = binned["ell"].to_numpy(float)
        self.edges = np.append(binned["edge_lo"].to_numpy(float), binned["edge_hi"].iloc[-1])
        self.baseline = baseline_of(self.y)
        X0 = canon.design_poly(self.ell, DEGREE)
        _, self.D0, self.mu0 = canon.fit_poisson_loglinear(self.y, self.baseline, X0)
        X1 = np.column_stack([X0, np.cos(K_REF * self.ell), np.sin(K_REF * self.ell)])
        _, self.D1, self.mu1 = canon.fit_poisson_loglinear(self.y, self.baseline, X1)


def observed_canonical(res: Resolution):
    """Observed scan with the unchanged canonical float64 code."""
    scan, best, _ = canon.scan_k(res.ell, res.y, res.baseline, K_GRID, DEGREE)
    return scan, best


# --------------------------------------------------------------------- kernel
LIB = HERE / "build" / "libscan.so"
CXXFLAGS = ["-O3", "-march=native", "-mprefer-vector-width=512", "-ffp-contract=fast",
            "-fno-math-errno", "-fPIC", "-shared", "-std=c++17"]


def build_kernel(force: bool = False) -> Path:
    src = HERE / "kernel" / "scan_kernel.cpp"
    if force or not LIB.exists() or LIB.stat().st_mtime < src.stat().st_mtime:
        LIB.parent.mkdir(exist_ok=True)
        subprocess.run(["g++", *CXXFLAGS, str(src), "-o", str(LIB)], check=True)
    return LIB


_dll = None


def _lib():
    global _dll
    if _dll is None:
        _dll = ctypes.CDLL(str(build_kernel()))
        dp = np.ctypeslib.ndpointer(np.float64, flags="C")
        _dll.ctx_new.restype = ctypes.c_void_p
        _dll.ctx_new.argtypes = [ctypes.c_int, dp, dp, ctypes.c_int]
        _dll.scan_batch.argtypes = [ctypes.c_void_p, ctypes.c_int, dp, dp, ctypes.c_int, ctypes.c_int,
                                    ctypes.c_int, dp, np.ctypeslib.ndpointer(np.int32, flags="C"), dp,
                                    ctypes.c_void_p]
        _dll.scan_batch.restype = None
        _dll.ctx_free.argtypes = [ctypes.c_void_p]
        _dll.ctx_free.restype = None
    return _dll


class Scanner:
    def __init__(self, ell: np.ndarray, k_grid: np.ndarray = K_GRID):
        self.n, self.K = len(ell), len(k_grid)
        self.handle = _lib().ctx_new(self.n, np.ascontiguousarray(ell, float),
                                     np.ascontiguousarray(k_grid, float), self.K)

    def __del__(self):
        if getattr(self, "handle", None) and _dll is not None:
            _dll.ctx_free(self.handle)
            self.handle = None

    def scan(self, Y, B, *, double=False, curves=False, chunk=64):
        """Return (max, argmax, value at reference k[, curves]) for each row of Y."""
        Y = np.ascontiguousarray(np.atleast_2d(Y), float)
        B = np.ascontiguousarray(B, float)
        T = len(Y)
        stride = 0 if B.ndim == 1 else self.n
        mx, arg, fx = np.empty(T), np.empty(T, np.int32), np.empty(T)
        cv = np.empty((T, self.K)) if curves else None
        for i in range(0, T, chunk):
            j = min(T, i + chunk)
            _lib().scan_batch(self.handle, j - i, Y[i:j], B if stride == 0 else B[i:j], stride, K_REF_INDEX,
                              int(double), mx[i:j], arg[i:j], fx[i:j],
                              cv[i:j].ctypes.data_as(ctypes.c_void_p) if curves else None)
        return (mx, arg, fx, cv) if curves else (mx, arg, fx)


# ----------------------------------------------------------------- joint null
class JointPoisson:
    """Canonical per-resolution Poisson(mu0) marginals on shared points.

    The partitions are refined into common atoms. In each atom the intensity of
    resolution b is mu0_b[bin] * (atom width / bin width). Sorting the three
    intensities gives nested layers with independent Poisson counts; resolution b
    receives every layer up to its own height. Extra fixed modulation factors can
    be applied by the caller (used by the alternative nulls).
    """

    def __init__(self, res: list[Resolution], mu: list[np.ndarray] | None = None):
        self.res = res
        mu = [r.mu0 for r in res] if mu is None else mu
        lo, hi = res[0].edges[0], res[0].edges[-1]
        # exact rational edges on the unit interval
        units = int(np.lcm.reduce([r.bins for r in res]))
        cuts = np.unique(np.concatenate([np.arange(r.bins + 1) * (units // r.bins) for r in res]))
        width = np.diff(cuts)
        self.atoms = len(width)
        self.centers = lo + (hi - lo) * (cuts[:-1] + cuts[1:]) / (2.0 * units)
        self.starts, lam = [], []
        for r, m in zip(res, mu):
            step = units // r.bins
            idx = cuts[:-1] // step
            lam.append(m[idx] * width / step)
            self.starts.append(np.searchsorted(cuts[:-1], np.arange(r.bins) * step))
        lam = np.array(lam)                                   # [R, atoms]
        order = np.argsort(lam, axis=0, kind="stable")
        srt = np.take_along_axis(lam, order, axis=0)
        self.layers = np.maximum(np.diff(srt, axis=0, prepend=0.0), 0.0)  # [R, atoms]
        self.rank = np.argsort(order, axis=0, kind="stable")  # rank of resolution b in atom a
        self.lam = lam

    def draw(self, rng: np.random.Generator, T: int) -> list[np.ndarray]:
        layer = rng.poisson(self.layers, size=(T, *self.layers.shape))
        cum = np.cumsum(layer, axis=1)                        # [T, R, atoms]
        out = []
        cols = np.arange(self.atoms)
        for b in range(len(self.res)):
            atom = cum[:, self.rank[b], cols]                 # [T, atoms]
            out.append(np.add.reduceat(atom, self.starts[b], axis=1).astype(float))
        return out
