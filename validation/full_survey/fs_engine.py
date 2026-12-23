"""Engine of the full survey. See PROTOCOL.md. Double precision throughout."""
import json
import sys
from pathlib import Path

FS = Path(__file__).resolve().parent
sys.path[:0] = [str(FS.parent / "high_precision")]
from hp_engine import *  # noqa: E402,F403
from hp_engine import KG, alt_nulls, ctypes, etv, lib, np  # noqa: E402
from core import fit, phi_of  # noqa: E402

UNIT = np.log(10) / 40  # 3, 4 and 5 bins of the 120, 160 and 200 bins-per-decade histograms
PER, MAIN, CELLS = (3, 4, 5), 1, 60
K_STAR = 4 * np.pi / np.log(1.5)
SEED = 20261224
S_GRID = np.append(np.arange(1, 17) / 10, 2.0)
L_GRID = [.0015, .003, .005, .0075, .01, .015, .02, .03, .045, .07, .1, .15, .3]
SHIFT = .08  # sd of a term shift, as a share of the median wavenumber
MODELS = ("cox", "levels", "sources", "poisson", "resmooth")
CYCLES = 3
BANDS = ((8, 20), (20, 35), (35, 55), (55, 80.01))


def gen(name, *key):
    return np.random.Generator(np.random.PCG64DXSM(np.random.SeedSequence(entropy=SEED, spawn_key=(int.from_bytes(name.encode(), "big") % 2 ** 61, *key))))


def smooth(y, sigma=etv.SIGMA):
    return etv.baseline_of(y, sigma)


class Spectrum:
    """One line list x (1/cm) binned in ln x at 120, 160 and 200 bins per decade."""

    def __init__(self, name, x, lo_term=None, up_term=None, source=None, step=None, cycles=CYCLES):
        self.name, self.x = name, np.sort(np.asarray(x, float))
        l = np.log(self.x)
        self.m = max(4, int(np.ceil((l[-1] - l[0]) / UNIT - 1e-9)))
        self.R = self.m * UNIT
        self.lo = (l[0] + l[-1]) / 2 - self.R / 2
        self.cell, self.cells = UNIT / CELLS, self.m * CELLS
        self.N, self.k_min = len(l), max(KG[0], 2 * np.pi * cycles / self.R)
        self.K = KG[KG >= self.k_min]
        self.ells = [self.lo + self.R * (np.arange(q * self.m) + .5) / (q * self.m) for q in PER]
        self.ys = [self.hist(l, q * self.m) for q in PER]
        self.ell, self.y, self.n = self.ells[MAIN], self.ys[MAIN], PER[MAIN] * self.m
        self.base = smooth(self.y)
        self.scans = [etv.Scanner(e, self.K) for e in self.ells]
        self.curves = [self.curve(i, y)[0] for i, y in enumerate(self.ys)]
        self.kb = [float(self.K[c.argmax()]) for c in self.curves]
        self.curve_main = self.curves[MAIN]
        self.obs, self.k = float(self.curve_main.max()), self.kb[MAIN]
        c, s, self.mu0, self.mu1, _ = fit(self.y, self.base, self.ell, self.k)
        self.A, self.phi = float(np.hypot(c, s)[0]), float(phi_of(c, s)[0])
        self.mu0 = self.mu0[0]
        # coarse grid: resolves peaks of width 2 pi / R; both ends kept in full
        st = step or max(1, min(8, int(8 * np.log(10) / self.R)))
        i, n = int(self.curve_main.argmax()), len(self.K)
        self.jstar = int(np.argmin(np.abs(self.K - K_STAR)))
        self.grid = np.unique(np.r_[np.arange(i % st, n, st), np.arange(min(n, 9)), np.arange(max(0, n - 10), n), self.jstar])
        self.coarse = etv.Scanner(self.ell, self.K[self.grid])
        self.j_obs, self.j_star = int(np.flatnonzero(self.grid == i)[0]), int(np.flatnonzero(self.grid == self.jstar)[0])
        self.obs_star = float(self.curve_main[self.jstar])
        c = self.lo + self.cell * (np.arange(self.cells) + .5)
        env = np.exp(np.interp(c, self.ell, np.log(np.maximum(self.mu0, 1e-300))))
        self.envelope = np.ascontiguousarray(env * self.mu0.sum() / env.sum())
        self.lo_term, self.up_term, self.source = lo_term, up_term, source
        self.order = np.argsort(np.asarray(x, float), kind="stable")
        self.cox = None

    def hist(self, l, bins):
        return np.histogram(np.clip(l, self.lo, self.lo + self.R), bins, (self.lo, self.lo + self.R))[0].astype(float)

    def curve(self, i, Y, base=None):
        D = self.scans[i].scan(Y, smooth(Y) if base is None else base, double=True, curves=True)[3]
        D[~np.isfinite(D)] = -np.inf
        return D

    # ------------------------------------------------------------ null models
    def rates(self, g, T, s, L, bins):
        e, lam = g.standard_normal((T, self.cells)), np.empty((T, bins))
        v = lambda a: a.ctypes.data_as(ctypes.c_void_p)
        lib().cox_rates(T, self.cells, bins, v(e), v(self.envelope), ctypes.c_double(np.exp(-self.cell / L)), ctypes.c_double(s), v(lam))
        return lam

    def all_bins(self, fine):
        return [fine.reshape(len(fine), q * self.m, -1).sum(2).astype(float) for q in PER]

    def tuning_stats(self, Y3):
        """Log dispersion at three resolutions with each catalogue's own peak removed, log median deviance in four bands away from it; highest peak."""
        D = self.half.scan(Y3[MAIN], smooth(Y3[MAIN]), double=True, curves=True)[3]
        D[~np.isfinite(D)] = -np.inf
        K = self.K[::2]
        kb = K[D.argmax(1)]
        out = np.zeros((len(D), 3 + len(BANDS)))
        for i, (y, e) in enumerate(zip(Y3, self.ells)):
            u = np.maximum(fit(y, smooth(y), e, kb, iters=12)[3], 1e-9)
            out[:, i] = ((y - u) ** 2 / u).sum(1) / (y.shape[1] - 4)
        far = np.abs(K[None] - kb[:, None]) >= 2 * np.pi / self.R
        for i, (a, b) in enumerate(BANDS):
            w = np.flatnonzero((K >= a) & (K < b))
            for r in np.flatnonzero(far[:, w].any(1)) if len(w) else ():
                out[r, 3 + i] = np.median(D[r, w][far[r, w]])
        return np.log(np.maximum(out, 1e-3)), D.max(1)

    def tune(self, reps=100):
        """Cox strength s and range L. Every second grid point first, then the neighbours of the best."""
        self.half = etv.Scanner(self.ell, self.K[::2])
        tg = self.tuning_stats([y[None] for y in self.ys])[0][0]
        done = {}

        def loss(i, j):
            if (i, j) not in done:
                g = gen(self.name, 1, i, j)
                q, top = self.tuning_stats(self.all_bins(g.poisson(self.rates(g, reps, S_GRID[i], L_GRID[j], self.cells))))
                sd = np.maximum(q.std(0), .02)
                d, C = tg - q.mean(0), np.cov(q.T) + 4e-4 * np.eye(q.shape[1])
                done[i, j] = (float((((tg - q.mean(0)) / sd) ** 2).sum() + 2 * np.log(sd).sum()), float(-.5 * (d @ np.linalg.solve(C, d) + np.linalg.slogdet(C)[1])), float((np.sum(top >= self.obs) + 1) / (reps + 1)))
            return done[i, j][0]

        coarse = [(i, j) for i in range(0, len(S_GRID), 2) for j in range(0, len(L_GRID), 2)]
        i, j = min(coarse, key=lambda q: loss(*q))
        W = np.array([done[q][1] for q in coarse])
        W = np.exp(W - W.max())
        self.p_averaged = float((W * [done[q][2] for q in coarse]).sum() / W.sum())  # flat prior on the settings
        near = [(a, b) for a in range(max(0, i - 1), min(len(S_GRID), i + 2)) for b in range(max(0, j - 1), min(len(L_GRID), j + 2))]
        i, j = min(near, key=lambda q: loss(*q))
        self.cox, self.cox_loss = (float(S_GRID[i]), float(L_GRID[j])), done[i, j][0]
        return self.cox

    def _levels(self):
        lo, up = (np.asarray(q, str)[self.order] for q in (self.lo_term, self.up_term))
        ok = np.array([bool(a.strip("| ")) and bool(b.strip("| ")) for a, b in zip(lo, up)])
        ids = np.unique(np.r_[lo[ok], up[ok]]) if ok.any() else np.array([], str)
        self.labelled, self.terms = float(ok.mean()), len(ids) + 1
        z = np.full((2, len(lo)), len(ids), np.int32)
        if ok.any():
            z[0, ok], z[1, ok] = np.searchsorted(ids, lo[ok]), np.searchsorted(ids, up[ok])
        self.lo_id, self.up_id = np.ascontiguousarray(z[0]), np.ascontiguousarray(z[1])

    def source_mean(self):
        """Every source of lines keeps its own smooth density and its own sharp ends."""
        src, l = np.asarray(self.source, str)[self.order], np.log(self.x)
        big = {a for a in np.unique(src) if (src == a).sum() >= 20}
        src = np.array([a if a in big else "" for a in src])
        mu = np.zeros(self.n)
        for a in np.unique(src):
            h = self.hist(l[src == a], self.n)
            i = np.flatnonzero(h)
            u = smooth(h)
            u[: i[0]] = u[i[-1] + 1:] = 0
            mu += u * h.sum() / u.sum()
        return mu

    def draw(self, model, g, T):
        """Counts [T, n] at 160 bins per decade and the baseline."""
        if model == "poisson":
            return g.poisson(self.mu0, (T, self.n)).astype(float), self.base
        if model == "sources":
            if not hasattr(self, "mu_src"):
                self.mu_src = self.source_mean()
            Y = g.poisson(self.mu_src, (T, self.n)).astype(float)
        elif model == "levels":
            if not hasattr(self, "terms"):
                self._levels()
            sh = np.ascontiguousarray(g.normal(0, SHIFT * np.median(self.x), (T, self.terms)))
            sh[:, -1] = 0
            Y = np.empty((T, self.n))
            v = lambda a: a.ctypes.data_as(ctypes.c_void_p)
            lib().level_counts(T, self.N, self.terms, self.n, v(self.x), v(self.lo_id), v(self.up_id), v(sh), ctypes.c_double(self.lo), ctypes.c_double(self.lo + self.R), v(Y))
        else:
            s, L = self.cox if model == "cox" else model
            Y = g.poisson(self.rates(g, T, s, L, self.n)).astype(float)
        return Y, smooth(Y)

    def evaluate(self, Y, base, full=False):
        """Highest peak, value at the observed k and at K_STAR, exceedance flags, invalid flags."""
        C = self.coarse.scan(Y, base, double=True, curves=True)[3]
        bad = ~np.isfinite(C)
        C[bad] = -np.inf
        top, own, star = C.max(1), C[:, self.j_obs], C[:, self.j_star]
        invalid = bad.all(1) | bad[:, self.j_obs] | bad[:, self.j_star]
        again = np.arange(len(Y)) if full else np.flatnonzero(((top < self.obs) & (top >= MARGIN * self.obs)) | bad.any(1))  # noqa: F405
        if len(again):
            top[again] = self.curve(MAIN, Y[again], base if base.ndim == 1 else base[again]).max(1)
        return top, own, star, top >= self.obs, invalid


def note(x, edges, k):
    """Amplitude and phase (for ln x) of the harmonic at k."""
    y = np.histogram(np.log(x), edges)[0].astype(float)
    c, s, *_ = fit(y, smooth(y), (edges[1:] + edges[:-1]) / 2, k)
    return float(np.hypot(c, s)[0]), float(phi_of(c, s)[0])


def interference(x, groups, R):
    """Expected highest amplitude if the groups of lines add with random phases. No fitted constant.

    <A^2> = (4/N^2) sum_groups |sum_lines exp(i k ln x)|^2, averaged over k from 5 to 80; the median highest of
    K = 75 R / (2 pi) independent frequencies is larger by sqrt(ln(K / ln 2)).
    """
    l, g = np.log(x), np.unique(np.asarray(groups, str), return_inverse=True)[1]
    P = [(np.bincount(g, np.cos(k * l)) ** 2 + np.bincount(g, np.sin(k * l)) ** 2).sum() for k in np.linspace(5, 80, 76)]
    return float(2 / len(l) * np.sqrt(np.mean(P)) * np.sqrt(np.log(max(2, 75 * R / (2 * np.pi)) / np.log(2))))
