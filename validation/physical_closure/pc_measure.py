"""Frequencies, harmonics and phases of every list (PROTOCOL.md, A2 and A3): python pc_measure.py [workers]. Writes spectra.csv; curves go to cache/."""
import sys
import time
from concurrent.futures import ProcessPoolExecutor

from pc_lists import PC, lines, np, pd, table
from fs_engine import KG, UNIT, etv, fit, phi_of
from scipy.special import erf

DEC, QBG = np.log(10), 6 * np.log(10) / 160  # width of the background in ln E, the survey's at 160 bins per decade
BINS, SHIFTS, REF = (60, 80, 120, 160, 200, 320, 640), (0, .25, .5, .75), 160
NEAR, NEEDED, BOOT, M = .03, 26, 100, 4
CACHE = PC / "cache"


def kmin(R):
    return max(KG[0], 6 * np.pi / R)


class Scan:
    """The survey's scan at 160 bins per decade: same bins, same background, same statistic (fs_engine.Spectrum, main histogram)."""

    def __init__(self, x):
        self.l = l = np.log(np.sort(np.asarray(x, float)))
        self.N, self.R = len(l), max(4, int(np.ceil((l[-1] - l[0]) / UNIT - 1e-9))) * UNIT
        self.lo, self.n = (l[0] + l[-1]) / 2 - self.R / 2, int(round(self.R / UNIT)) * 4
        self.w = self.R / self.n
        self.K = KG[KG >= kmin(self.R)]
        self.ell = self.lo + self.w * (np.arange(self.n) + .5)
        self.y = np.histogram(np.clip(l, self.lo, self.lo + self.R), self.n, (self.lo, self.lo + self.R))[0].astype(float)
        self.base = etv.baseline_of(self.y, 6)
        self.scanner = etv.Scanner(self.ell, self.K)
        self.D = clean(self.scanner.scan(self.y[None], self.base, double=True, curves=True)[3][0])
        self.k, self.top = float(self.K[self.D.argmax()]), float(self.D.max())

    def curve(self):
        """D(k) on the full grid, nan below three cycles"""
        c = np.full(len(KG), np.nan, np.float32)
        c[len(KG) - len(self.K):] = self.D
        return c

    def notes(self, k=None, m=M):
        return coefficients(self.l, self.background(), k or self.k, m)

    def background(self):
        if not hasattr(self, "bg"):
            self.bg = smooth_density(self.l)
        return self.bg


def clean(D):
    return np.where(np.isfinite(D), D, 0)


def smooth_density(l, step=QBG / 12):
    """Gaussian background without bins, mirrored at both ends so that no line is lost: positions and weights (sum = number of lines)."""
    n = max(8, int(np.ceil((l[-1] - l[0]) / step)))
    e = np.linspace(l[0], l[-1], n + 1)
    c = np.zeros(n + 1)
    for q in (l, 2 * l[0] - l, 2 * l[-1] - l):
        q = np.sort(q)
        q = q[(q > l[0] - 6 * QBG) & (q < l[-1] + 6 * QBG)]
        for i in range(0, len(q), 4000):
            c += .5 * erf((e[:, None] - q[None, i:i + 4000]) / (np.sqrt(2) * QBG)).sum(1)
    return (e[1:] + e[:-1]) / 2, np.diff(c)


def transform(l, bg, k):
    """[sum over lines - background] exp(ikl) / N"""
    k = np.atleast_1d(k)
    p, w = bg
    out = np.empty(len(k), complex)
    for i in range(0, len(k), 200):
        q = k[i:i + 200, None]
        out[i:i + 200] = np.exp(1j * q * l[None]).sum(1) - (np.exp(1j * q * p[None]) * w).sum(1)
    return out / len(l)


def coefficients(l, bg, k, m=M):
    return transform(l, bg, k * np.arange(1, m + 1))


def unbinned(l, bg, K):
    """Score statistic 2 N |c(k)|^2, the limit of the scan for infinitely narrow bins and small amplitudes"""
    return 2 * len(l) * np.abs(transform(l, bg, K)) ** 2


def binned(l, bins, shift, K):
    """k of the highest peak for a histogram with the given number of bins per decade, shifted by part of a bin"""
    w = DEC / bins
    n = int(np.ceil((l[-1] - l[0]) / w)) + 1
    lo = l[0] - w * (1 - shift) if shift else l[0] - 1e-9
    n += bool(shift)
    y = np.histogram(l, n, (lo, lo + n * w))[0].astype(float)
    while y[-1] == 0:
        y = y[:-1]
    ell = lo + w * (np.arange(len(y)) + .5)
    D = clean(etv.Scanner(ell, K).scan(y[None], etv.baseline_of(y, QBG / w), double=True, curves=True)[3][0])
    return float(K[D.argmax()])


def reweighted(S, g, reps=BOOT):
    """k when every line gets a random exponential weight"""
    i = np.minimum(((S.l - S.lo) / S.w).astype(int), S.n - 1)
    Y = np.array([np.bincount(i, g.exponential(size=S.N), S.n) for _ in range(reps)])
    D = clean(S.scanner.scan(Y, etv.baseline_of(Y, 6), double=True, curves=True)[3])
    return S.K[D.argmax(1)]


def peaks(S, count=3):
    """The next highest separate peaks"""
    d, K = S.D, S.K
    p = [i for i in range(1, len(d) - 1) if d[i] >= d[i - 1] and d[i] > d[i + 1]]
    out, taken = [], [S.k]
    for i in sorted(p, key=lambda i: -d[i]):
        if all(abs(K[i] - t) > 2 * np.pi / S.R for t in taken):
            out.append((float(K[i]), float(d[i] / S.top)))
            taken.append(K[i])
        if len(out) == count:
            break
    return out + [(np.nan, np.nan)] * (count - len(out))


def profile(S, k=None, per=16):
    """Density against cycles u = (k l + phase) / 2 pi with the background divided out and the fundamental subtracted; 16 points per cycle, u = 0 at a crest"""
    k = k or S.k
    c = S.notes(k)[0]
    phi = np.angle(c)
    u = (k * S.l - phi) / (2 * np.pi)
    p, w = S.background()
    v = (k * p - phi) / (2 * np.pi)
    a, b = int(np.floor(v[0])), int(np.ceil(v[-1]))
    n = (b - a) * per
    y, m = np.histogram(u, n, (a, b))[0], np.histogram(v, n, (a, b), weights=w)[0]
    z = np.where(m > 0, y - m, 0) - m * 2 * np.abs(c) * np.cos(2 * np.pi * (a + (np.arange(n) + .5) / per))
    return z / np.sqrt(np.maximum(m, .5)), a


def one(job):
    name, group = job
    t = time.time()
    l = lines(name, group)[0].wavenumber_cm.to_numpy(float)
    S = Scan(l)
    g = np.random.default_rng([20261225, int.from_bytes(name.encode(), "big") % 2 ** 61])
    bg = S.background()
    V = {f"k_{b}_{int(100 * s)}": binned(S.l, b, s, S.K) for b in BINS for s in SHIFTS}
    U = unbinned(S.l, bg, S.K)
    V["k_unbinned"] = float(S.K[U.argmax()])
    v = np.array(list(V.values()))
    B = reweighted(S, g)
    c = S.notes()
    r, psi = np.abs(c) / np.abs(c[0]), np.angle(c * np.exp(-1j * np.angle(c[0]) * np.arange(1, M + 1)))
    q = dict(spectrum=name, lines=S.N, length=S.R, k=S.k, recurrence_ratio=float(np.exp(2 * np.pi / S.k)), cycles=S.k * S.R / (2 * np.pi), top=S.top, amplitude=2 * float(np.abs(c[0])), phase=float(np.angle(c[0])),
             agree=int((np.abs(np.log(v / S.k)) < NEAR).sum()), of=len(v), k_low=float(np.quantile(B, .16)), k_high=float(np.quantile(B, .84)), kept=float((np.abs(np.log(B / S.k)) < NEAR).mean()))
    q["steady"] = q["agree"] >= NEEDED
    q |= {f"r{m}": float(r[m - 1]) for m in range(2, M + 1)} | {f"psi{m}": float(psi[m - 1]) for m in range(2, M + 1)}
    for i, (a, b) in enumerate(peaks(S), 2):
        q |= {f"k_second_{i - 1}": a, f"height_second_{i - 1}": b}
    z, a = profile(S)
    CACHE.mkdir(exist_ok=True)
    np.savez_compressed(CACHE / f"{name}.npz", curve=S.curve(), notes=c, profile=z.astype(np.float32), first=a, unbinned=U.astype(np.float32), boot=B, k=S.k, R=S.R, N=S.N)
    return q | V | dict(seconds=time.time() - t)


def main(workers=4):
    T = table()
    T = T[T.scanned.astype(str) == "True"]
    J = sorted(zip(T.spectrum, T.set, T.usable, T.range), key=lambda j: -j[2] * j[3])
    with ProcessPoolExecutor(workers) as ex:
        R = pd.DataFrame(list(ex.map(one, [j[:2] for j in J])))
    print("seconds in total", R.pop("seconds").sum())
    R = T[["spectrum", "element", "Z", "charge", "electrons", "set"]].merge(R, on="spectrum")
    R.to_csv(PC / "spectra.csv", index=False, float_format="%.6g")
    print(len(R), "lists; steady", int(R.steady.sum()), "; all settings agree", int((R.agree == R.of).sum()), "; k kept in 90% of the reweightings", int((R.kept >= .9).sum()))


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 4)
