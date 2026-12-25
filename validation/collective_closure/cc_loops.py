"""Collective spectrum of one closed loop (PROTOCOL.md, A4): python cc_loops.py. Writes results/loops.json, loops.npz.

H = -d2/ds2 + 2/3 (kappa^2 + tau^2) on a closed curve, E ~ sqrt(lambda). Only ratios of E enter, so size and units drop out.
The template of a loop is the scan of its modes, or of the differences of its modes, over the range of a list. Nothing is adjusted."""
import json
import sys
from concurrent.futures import ProcessPoolExecutor

from cc_law import CC, FILTER, KG, NEAR, OLD, PC, RES, np, pd
from pc_measure import kmin

WEIGHT = 2 / 3
KNOTS = {"circle": None, "torus knot (2,3)": (2, 3), "torus knot (3,2)": (3, 2)}


def curve(p, q, ratio=1 / np.sqrt(2), n=4096):
    """kappa^2 + tau^2 on equal steps of arc length, and the length; p turns around the axis, q around the tube; tube / torus radius = ratio"""
    t = 2 * np.pi * np.arange(n) / n
    rho = 1 + ratio * np.cos(q * t)
    X = np.array([rho * np.cos(p * t), rho * np.sin(p * t), ratio * np.sin(q * t)])
    f = np.fft.fftfreq(n, 1 / n)
    d = lambda Y, m: np.fft.ifft((1j * f) ** m * np.fft.fft(Y, axis=1), axis=1).real
    a, b, c = d(X, 1), d(X, 2), d(X, 3)
    x = np.cross(a, b, axis=0)
    v, y = np.linalg.norm(a, axis=0), np.linalg.norm(x, axis=0)
    kappa, tau = y / v ** 3, (x * c).sum(0) / y ** 2
    V = np.fft.fft(kappa ** 2 + tau ** 2) / n
    s1 = np.fft.fft(v) / n  # arc length: mean speed plus periodic part
    L = 2 * np.pi * s1[0].real
    s = s1[0].real * t + np.fft.ifft(np.where(f != 0, np.fft.fft(v) / np.where(f != 0, 1j * f, 1), 0)).real
    s -= s[0]
    u = L * np.arange(n) / n
    tt = np.interp(u, np.r_[s, L], np.r_[t, 2 * np.pi])
    return (V[None] * np.exp(1j * tt[:, None] * f[None])).sum(1).real, L


def modes(knot, count=200):
    """sqrt(lambda_j), lowest first"""
    if knot is None:
        j = np.arange(count)
        return np.sort(np.sqrt(np.r_[j, j[1:]] ** 2 + WEIGHT))
    U, L = curve(*knot)
    m = 2 * count
    U = np.fft.fft(U) / len(U)
    j = np.arange(-m, m + 1)
    H = WEIGHT * U[(j[:, None] - j[None]) % len(U)] + np.diag((2 * np.pi * j / L) ** 2)
    return np.sqrt(np.linalg.eigvalsh(H)[:2 * count - 1])


def values(E, kind):
    """Observables of a loop: modes, or differences of modes"""
    if kind == "modes":
        return E[np.r_[True, np.diff(E) > 1e-9 * E[-1]]]
    d = np.abs(E[:, None] - E[None])[np.triu_indices(len(E), 1)]
    return d[d > .1 * E[0]]  # splittings of the pairs +-j are left out


def template(E, kind, R):
    """P(k) of A1 for the values within a factor e^R of the lowest one. Equal weights, or weights 1/E (modes only), which spread them evenly over ln E"""
    x = np.sort(values(E, kind.split(",")[0]))
    l = np.log(x / x[0])
    l = l[l <= R + 1e-9]
    w = np.exp(-l) if "even" in kind else np.ones(len(l))
    a = np.exp(1j * np.outer(KG, l)) @ (w / w.sum())
    return (np.abs(a) * FILTER) ** 2, len(l)


def match(P, D):
    """Correlation of the square roots of two curves where both exist"""
    ok = np.isfinite(D) & np.isfinite(P)
    a, b = np.sqrt(np.maximum(P[ok], 0)), np.sqrt(np.maximum(D[ok], 0))
    return float(np.corrcoef(a, b)[0, 1])


def scores(C, grid, R, curves, k):
    """Mean match and share of hits of one template for lists with ranges R, curves and frequencies k"""
    j = np.abs(np.asarray(R)[:, None] - grid[None]).argmin(1)
    low = np.array([kmin(r) for r in R]) - 1e-9
    P = np.where(KG[None] >= low[:, None], C[j], np.nan)
    ok = np.isfinite(curves) & np.isfinite(P)
    a, b = (np.where(ok, np.sqrt(np.maximum(np.nan_to_num(x), 0)), 0) for x in (P, curves))
    n = ok.sum(1)
    a, b = (np.where(ok, x - (x.sum(1) / n)[:, None], 0) for x in (a, b))
    r = (a * b).sum(1) / np.sqrt((a ** 2).sum(1) * (b ** 2).sum(1))
    return float(np.nanmean(r)), float((np.abs(np.log(KG[np.nanargmax(P, 1)] / k)) < NEAR).mean())


STRETCH = (.8, .9, 1.1, 1.2)


def one(job):
    """One template: match, hits, and the part of the match that is lost when its k axis is stretched, for the real lists and 20 null catalogues"""
    n, kind = job
    E, (S, seen, null) = modes(KNOTS[n]), one.data
    grid = np.round(np.arange(.3, 6.6, .1), 1)
    C = [template(E[:60] if kind == "differences" else E, kind, R) for R in grid]
    m = np.array([c[0] for c in C])
    near = [np.array([np.interp(KG / s, KG, x) for x in m]) for s in STRETCH]
    q = []
    for R, c, k in [(S.length.to_numpy(), seen, S.k.to_numpy())] + null:
        r, h = scores(m, grid, R, c, k)
        q.append((r, r - np.mean([scores(x, grid, R, c, k)[0] for x in near]), h))
    q = np.array(q)
    out = {}
    for i, t in enumerate(("match", "specific", "hits")):
        v, u, d = q[0, i], q[1:, i].mean(), q[1:, i].std(ddof=1)
        out |= {t: float(v), f"{t}_null": float(u), f"{t}_sd": float(d), f"{t}_p": float(t_tail((v - u) / d, 20))}
    return f"{n}, {kind}", out | dict(lines_at_4_6=C[43][1], k_at_3=float(KG[np.argmax(np.where(KG >= 6.3, m[27], 0))])), m.astype(np.float32)


def main(source="cox"):
    from pc_ratios import holm
    S = pd.read_csv(PC / "spectra.csv")
    seen = np.array([np.load(OLD / f"{n}.npz")["curve"] for n in S.spectrum], float)
    null = [(z["R"], z["curve"].astype(float), z["k"]) for i in range(20) for z in [np.load(OLD / f"null_{source}_{i}.npz")]]
    one.data = S, seen, null
    with ProcessPoolExecutor(4) as ex:
        q = list(ex.map(one, [(n, k) for n in KNOTS for k in ("modes", "modes, even", "differences")]))
    out = {t: v for t, v, _ in q}
    A = [(v, f"{t}_p") for v in out.values() for t in ("match", "specific", "hits")]
    for (v, t), p in zip(A, holm(np.array([v[t] for v, t in A]))):
        v[f"{t}_corrected"] = float(p)
    for t, v in out.items():
        print(f"{t:32s}", {a: round(b, 4) for a, b in v.items() if not a.endswith("_sd")})
    np.savez_compressed(CC / "loops.npz", grid=np.round(np.arange(.3, 6.6, .1), 1), **{t.replace(", ", "~", 1): m for t, _, m in q})
    (RES / f"loops{'' if source == 'cox' else '_' + source}.json").write_text(json.dumps(dict(ratios={n: [float(x) for x in modes(k)[:9] / modes(k)[0]] for n, k in KNOTS.items()}, templates=out), indent=1) + "\n")


def t_tail(z, n):
    """One new value against n simulated ones"""
    from scipy.stats import t
    return t.sf(z / np.sqrt(1 + 1 / n), n - 1)


if __name__ == "__main__":
    main(*sys.argv[1:])
