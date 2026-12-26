"""Double-precision simulation engine for the high-precision runs. See PROTOCOL.md.

The scan statistic is that of the canonical scanner. To make 20,000,000 trials affordable each trial is first scanned at
every 8th frequency (a grid that contains the reference) and at every frequency below 3 and above 79.7. Only trials whose coarse maximum lies between MARGIN * observed and
observed can change status, and those are rescanned at all 2,500 frequencies.
"""
import ctypes
import json
import subprocess
import sys
from os import environ
from pathlib import Path

environ.setdefault("OMP_NUM_THREADS", "1")
environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np  # noqa: E402

HP = Path(__file__).resolve().parent
CS, SIG = HP.parent / "configuration_selection", HP.parent / "atomic_signatures"
sys.path[:0] = [str(CS)]
import blind  # noqa: E402
import config  # noqa: E402
from core import KG, alt_nulls, etv, scan, setup  # noqa: E402

TARGETS = ["Fe_II", "Co_I", "Cu_II", "Ag_II", "Co_II", "Ti_I"]
NULLS = ("cox", "levels", "poisson")
STEP, MARGIN, BATCH = 8, 0.96, 5000
ENTROPY = 20261223
SD = 2000.0
B = 160


def rng(*key):
    return np.random.Generator(np.random.PCG64DXSM(np.random.SeedSequence(entropy=ENTROPY, spawn_key=key)))


def names():
    """All 94 evaluated spectra."""
    r = json.loads((CS / "blind_result.json").read_text())
    return list(config.spectra()) + r["eligible"]


def lines_of(name):
    p = SIG / "results" / f"{name}.json"
    return config.load(name) if p.exists() else blind.raw(name)


def record(name):
    """Frozen frequency and Cox background from the published results."""
    p = SIG / "results" / f"{name}.json"
    if p.exists():
        d = json.loads(p.read_text())
        return dict(k=d["k"], k_by_bins=d["k_by_bins"], cox=d["cox_settings"][0][1:], source=f"atomic_signatures/results/{name}.json")
    d = json.loads((CS / "blind_targets.json").read_text())[name]
    return dict(k=d["k"], k_by_bins=d["k_by_bins"], cox=d["cox"], source="configuration_selection/blind_targets.json")


_dll = None


def lib():
    global _dll
    if _dll is None:
        so, src = HP / "build" / "liblevels.so", HP / "levels.cpp"
        if not so.exists() or so.stat().st_mtime < src.stat().st_mtime:
            so.parent.mkdir(exist_ok=True)
            subprocess.run(["g++", "-O3", "-march=native", "-ffast-math", "-fPIC", "-shared", str(src), "-o", str(so), "-lmvec", "-lm"], check=True)
        _dll = ctypes.CDLL(str(so))
    return _dll


class Target:
    def __init__(self, name, lines=None, cox=None, k=None):
        self.name = name
        self.lines = lines_of(name) if lines is None else lines
        r = record(name) if cox is None or k is None else {}
        self.cox, self.k = cox or r["cox"], k or r["k"]
        self.S = S = setup(self.lines)
        self.r = r = S.res[1]
        self.iref = int(np.argmin(np.abs(KG - self.k)))
        self.grid = np.union1d(np.arange(self.iref % STEP, len(KG), STEP), np.flatnonzero((KG < 3) | (KG > 79.7)))
        self.jref = int(np.flatnonzero(self.grid == self.iref)[0])
        self.full, self.coarse = etv.Scanner(r.ell), etv.Scanner(r.ell, KG[self.grid])
        c = scan(self.full, r.y, r.baseline, curves=True)[3][0]
        self.obs, self.obs_fixed, self.kbest = float(c.max()), float(c[self.iref]), float(KG[c.argmax()])
        self.curve = c
        self.x = S.wn
        key = lambda a, b: (self.lines[a].fillna("").astype(str).str.strip() + "|" + self.lines[b].fillna("").astype(str).str.strip()).to_numpy()
        self._terms(key("conf_i", "term_i"), key("conf_k", "term_k"))

    def _terms(self, lo, up):
        """Level labels to indices. A line with an unlabelled level is not moved."""
        ok = np.array([not a.startswith("|") and not b.startswith("|") for a, b in zip(lo, up)])
        ids = np.unique(np.concatenate([lo[ok], up[ok]])) if ok.any() else np.array([], str)
        self.labelled, self.terms = float(ok.mean()), len(ids) + 1  # the last index never moves
        z = np.full((2, len(lo)), len(ids), np.int32)
        if ok.any():
            z[0, ok], z[1, ok] = np.searchsorted(ids, lo[ok]), np.searchsorted(ids, up[ok])
        self.lo_id, self.up_id = np.ascontiguousarray(z[0]), np.ascontiguousarray(z[1])

    def draw(self, null, g, T):
        """Counts [T, 160] and baseline."""
        S = self.S
        if null == "poisson":  # canonical bootstrap: fixed baseline
            return g.poisson(self.r.mu0, (T, B)).astype(float), self.r.baseline
        if null == "levels":
            sh = g.normal(0, SD, (T, self.terms))
            sh[:, -1] = 0
            Y = self.shifted(sh)
        else:
            s, L = self.cox if null == "cox" else null
            Y = cox(S.envelope, S.cell, g, T, s, L)
        return Y, etv.baseline_of(Y)

    def shifted(self, sh):
        Y = np.empty((len(sh), B))
        v = lambda a: a.ctypes.data_as(ctypes.c_void_p)
        sh = np.ascontiguousarray(sh)
        lib().level_counts(len(sh), len(self.x), self.terms, B, v(self.x), v(self.lo_id), v(self.up_id), v(sh),
                           ctypes.c_double(self.r.edges[0]), ctypes.c_double(self.r.edges[-1]), v(Y))
        return Y

    def evaluate(self, Y, base):
        """Coarse maximum, value at the reference, exceedance flags, number rescanned, invalid flags."""
        C = self.coarse.scan(Y, base, double=True, curves=True)[3]
        bad = ~np.isfinite(C)
        C[bad] = -np.inf  # a frequency with a singular fit is not a candidate peak
        m, f = C.max(1), C[:, self.jref]
        invalid = bad.all(1) | bad[:, self.jref]
        hit = m >= self.obs
        again = np.flatnonzero((~hit & (m >= MARGIN * self.obs)) | bad.any(1))
        if len(again):
            D = self.full.scan(Y[again], base if base.ndim == 1 else base[again], double=True, curves=True)[3]
            D[~np.isfinite(D)] = -np.inf
            m[again] = D.max(1)
            hit[again] = m[again] >= self.obs
        return m, f, hit, len(again), invalid


def cox(envelope, cell, g, T, s, L):
    """Log-Gaussian Cox counts. Poisson counts of the 15 cells of a bin add up to one Poisson count of the summed rate."""
    e, lam = g.standard_normal((T, alt_nulls.FINE)), np.empty((T, B))
    v = lambda a: a.ctypes.data_as(ctypes.c_void_p)
    env = np.ascontiguousarray(envelope, float)
    lib().cox_rates(T, alt_nulls.FINE, B, v(e), v(env), ctypes.c_double(np.exp(-cell / L)), ctypes.c_double(s), v(lam))
    return g.poisson(lam).astype(float)
