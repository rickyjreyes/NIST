"""Black hole masses: does a population make k = 9.7 together? (PROTOCOL.md, A5)

python cc_population.py ladder      closed form for all pairings of generations -> results/ladder.json
python cc_population.py simulate    clusters with repeated mergers -> simulation.csv, results/simulation.json
python cc_population.py compare     models fitted to 173 events, scored on 104 and 67 later ones -> results/models.json, models.npz
python cc_population.py calibrate   scores of the models when each of them is true -> results/calibration.json
python cc_population.py folds       cross-validation with all 344 events -> results/folds.json
python cc_population.py spin        spin of the upper rungs -> results/spin.json"""
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from itertools import product

import cc_gw as G
from cc_gw import DATA, ETA, chirp
from cc_law import CC, RES, np, pd
from scipy.optimize import minimize

F = json.loads((DATA / "frozen.json").read_text())
H, TRAIN = F["bandwidth"], np.array(F["train_ell"])
LG = np.arange(-1., 6.5, .005)  # ln(chirp mass)
KM = np.linspace(5, 40, 1751)
CUT = np.log(4)  # below this all models share the frozen smooth density (neutron stars)
RUNG = 2 * ETA


def norm(x, m, s):
    return np.exp(-(x - m) ** 2 / (2 * s * s)) / (s * np.sqrt(2 * np.pi))


def kde(l, centres=TRAIN, h=H):
    return norm(np.asarray(l)[..., None], centres, h).mean(-1)


def wave(l):
    return kde(l) * np.exp(G.A_COS * np.cos(G.K * l) + G.B_SIN * np.sin(G.K * l)) / G.NORM


def power(l, w=None, k=KM):
    """Collective power with the smooth background of the GWTC study (Gaussian, h = 0.197); complex sum and P"""
    w = np.ones(len(l)) if w is None else w
    S = np.array([(w * np.exp(1j * q * l)).sum() for q in np.atleast_1d(k)]) / w.sum()
    f = 1 - np.exp(-(np.atleast_1d(k) * H) ** 2 / 2)
    return S * f


def summary(l, w=None):
    """k, amplitude and second harmonic of masses above the cut"""
    ok = l > CUT
    l, w = l[ok], None if w is None else w[ok]
    c = power(l, w)
    k = float(KM[np.argmax(np.abs(c))])
    a = power(l, w, np.array([k, 2 * k, G.K, 2 * G.K]))
    return dict(k=k, amplitude=2 * abs(a[0]), second=abs(a[1]) / abs(a[0]), at_9_7=2 * abs(a[2]), second_at_9_7=abs(a[3]) / abs(a[2]), phase_9_7=float(np.angle(a[2])))


# ------------------------------------------------------------------ all pairings of generations
def position(g, h, r):
    """ln of the chirp mass of generations g and h, in units of the first generation with itself"""
    return np.log(chirp(r ** (g - 1), r ** (h - 1)) / chirp(1., 1.))


def ladder():
    r = RUNG
    d = position(1, 2, r)
    k1 = 2 * np.pi / np.log(r)
    out = dict(r=r, k=k1, step=float(np.log(r)), mixed_step=float(d), k_of_mixed_step=2 * np.pi / d, phase_of_mixed=float(k1 * d), phase_in_half_turns=float(k1 * d / np.pi), equal_mass_positions={f"{g}+{h}": float(np.exp(position(g, h, r))) for g in range(1, 5) for h in range(g, 5)})
    # rungs with weights p^(g-1), mixed neighbours with weight c relative to the lower equal rung
    k = np.linspace(5, 40, 7001)
    rows = []
    for p, c, s in product((.1, .3, .5, .7), (0, .25, .5, .75, 1, 1.5, 2, 3), (.05, .1)):
        g = np.arange(4)
        S = (p ** g[:, None] * np.exp(1j * k * np.log(r) * g[:, None]) * (1 + c * np.exp(1j * k * d))).sum(0) * np.exp(-(k * s) ** 2 / 2) * (1 - np.exp(-(k * H) ** 2 / 2))
        rows.append(dict(p=p, c=c, width=s, k=float(k[np.argmax(np.abs(S))])))
    out["grid"] = rows
    out["largest_c_with_k_within_5_percent"] = {f"p {p}, width {s}": max([q["c"] for q in rows if q["p"] == p and q["width"] == s and abs(np.log(q["k"] / k1)) < .05], default=None) for p in (.1, .3, .5, .7) for s in (.05, .1)}
    (RES / "ladder.json").write_text(json.dumps(out, indent=1) + "\n")
    print({a: b for a, b in out.items() if a != "grid"})


# ------------------------------------------------------------------ clusters
def directions(n, g):
    c, p = g.uniform(-1, 1, n), g.uniform(0, 2 * np.pi, n)
    s = np.sqrt(1 - c * c)
    return np.stack([s * np.cos(p), s * np.sin(p), c], -1)


def first_generation(kind, shape, g):
    m = np.abs(g.normal(7.8, 1.2, shape))  # X-ray binaries
    if kind == "peak and power law":
        a, b, x = 5., 45., 1.35
        t = (a ** -x - g.random(shape) * (a ** -x - b ** -x)) ** (-1 / x)
        m = np.where(g.random(shape) < .5, m, t)
    return np.maximum(m, 3.)


def clusters(kind, beta, escape, seed, count=300, size=100, spin=.2):
    """Black holes in clusters: the first partner is drawn at random, the second with weight (m2/m1)^beta. Remnants slower than the escape speed return.
    Until half of the original number has merged. Returns masses, generations, chi_eff"""
    g = np.random.default_rng([77, seed])
    n = size + size // 2
    m, a, e = np.zeros((count, n)), np.zeros((count, n)), np.zeros((count, n), int)
    m[:, :size], a[:, :size], e[:, :size] = first_generation(kind, (count, size), g), g.uniform(0, spin, (count, size)), 1
    row, out = np.arange(count), []
    for t in range(size // 2):
        on = m > 0
        i = (on * g.random(m.shape)).argmax(1)
        q = np.where(on, np.minimum(m, m[row, i][:, None]) / np.maximum(np.maximum(m, m[row, i][:, None]), 1e-9), 0)
        q[row, i] = 0
        w = np.where(q > 0, q ** beta, 0)
        j = (w.cumsum(1) > (g.random(count) * w.sum(1))[:, None]).argmax(1)
        s = m[row, i] < m[row, j]
        i, j = np.where(s, j, i), np.where(s, i, j)
        m1, m2, a1, a2 = m[row, i], m[row, j], a[row, i], a[row, j]
        u, v = directions(count, g), directions(count, g)
        eff = (m1 * a1 * u[:, 2] + m2 * a2 * v[:, 2]) / (m1 + m2)
        out.append(np.array([m1, m2, e[row, i], e[row, j], eff]))
        mf, af = G.final_mass(m1, m2, a1, a2, u[:, 2], v[:, 2]), G.final_spin(m1, m2, a1, a2, u[:, 2], v[:, 2], (u * v).sum(1))
        kept = G.recoil(m1, m2, a1[:, None] * u, a2[:, None] * v, g) < escape
        ef = np.maximum(e[row, i], e[row, j]) + 1
        m[row, i] = m[row, j] = 0
        m[:, size + t], a[:, size + t], e[:, size + t] = np.where(kept, mf, 0), af, ef
    return np.concatenate(out, 1)


def blur():
    """Relative error of the chirp mass of the events, as a line in ln(chirp mass)"""
    T = pd.read_csv(DATA / "events.csv")
    T = T[(T.error > 0) & (T.M_chirp > 4)]
    return np.polyfit(np.log(T.M_chirp), np.log(T.error), 1)


BLUR = None


def error(l):
    global BLUR
    BLUR = blur() if BLUR is None else BLUR
    return np.exp(np.polyval(BLUR, np.clip(l, np.log(5), np.log(80))))


def simulate_one(job):
    kind, beta, escape, i = job
    m1, m2, a, b, eff = clusters(kind, beta, escape, i)
    l, q = np.log(chirp(m1, m2)), m2 / m1
    w = np.exp(G.found(l, q))
    g = np.random.default_rng([78, i])
    x = l + g.normal(0, error(l))
    o = summary(x, w)
    low, high = np.minimum(a, b), np.maximum(a, b)
    share = {t: float(w[c].sum() / w.sum()) for t, c in {"1+1": high == 1, "1+2": (low == 1) & (high == 2), "2+2": (low == 2) & (high == 2), "1+3 and more": (low == 1) & (high > 2), "others": (low > 1) & (high > 2)}.items()}
    born = {t: float(c.mean()) for t, c in {"born 1+1": high == 1, "born 1+2": (low == 1) & (high == 2), "born 2+2": (low == 2) & (high == 2)}.items()}
    # catalogues as large as the real one: how often is their k near 9.76?
    p = w / w.sum()
    r = np.array([summary(x[g.choice(len(x), 344, p=p)])["k"] for _ in range(100)])
    parts = {}
    for t, c in {"1+1": high == 1, "1+2": (low == 1) & (high == 2), "2+2": (low == 2) & (high == 2)}.items():
        parts[f"phase {t}"] = float(np.angle((w[c] * np.exp(1j * G.K * x[c])).sum())) if c.any() else np.nan
    return dict(first=kind, beta=beta, escape=escape) | o | share | born | parts | dict(share_near=float((np.abs(np.log(r / (2 * np.pi / np.log(RUNG)))) < .05).mean()), k_median=float(np.median(r)), k_16=float(np.quantile(r, .16)), k_84=float(np.quantile(r, .84)))


def simulate():
    J = [(k, b, v, i) for i, (k, b, v) in enumerate(product(("peak", "peak and power law"), (0, 2, 5, 10), (50, 200, 500, 1000)))]
    with ProcessPoolExecutor(3) as ex:
        T = pd.DataFrame(list(ex.map(simulate_one, J)))
    T.to_csv(CC / "simulation.csv", index=False, float_format="%.4g")
    E = pd.read_csv(DATA / "events.csv")
    l = np.log(E.M_chirp.to_numpy())
    real = summary(l)
    g = np.random.default_rng(5)
    B = pd.DataFrame([summary(l[g.integers(0, len(l), len(l))]) for _ in range(500)])
    o = dict(events=real | {f"{c}_{q}": float(B[c].quantile(q / 100)) for c in ("k", "amplitude", "second", "second_at_9_7") for q in (16, 84)}, grid=len(T), k_within_5_percent_of_9_76=int((np.abs(np.log(T.k / (2 * np.pi / np.log(RUNG)))) < .05).sum()), k_range=[float(T.k.min()), float(T.k.max())], mean_share_near=float(T.share_near.mean()), blur=[float(x) for x in blur()])
    (RES / "simulation.json").write_text(json.dumps(o, indent=1) + "\n")
    print(json.dumps(o, indent=1))
    print(T[["first", "beta", "escape", "k", "amplitude", "second", "1+1", "1+2", "2+2", "share_near", "k_median"]].round(3).to_string())


# ------------------------------------------------------------------ models of the detected masses
P0 = np.trapezoid(np.where(LG <= CUT, kde(LG), 0), LG)
CELL = LG[1] - LG[0]


def complete(p):
    """Density on LG: the frozen smooth density below the cut, the model above it"""
    p = np.where(LG > CUT, p, 0)
    return np.where(LG > CUT, (1 - P0) * p / np.trapezoid(p, LG), kde(LG))


def at(p, l):
    return np.interp(l, LG, p)


def blurred(p):
    """Density after the measurement error of the chirp mass"""
    e = error(LG)
    K = blurred.K if hasattr(blurred, "K") else None
    if K is None:
        K = norm(LG[:, None], LG[None], e[None]) * CELL
        blurred.K = K = np.where(K > 1e-12, K, 0)
    return K @ p


def fit(density, x0, train, bounds=None, prior=lambda x: 0., tries=4, seed=0):
    """Highest likelihood of the training events above the cut"""
    l = train[train > CUT]
    g = np.random.default_rng(seed)

    def loss(x):
        p = density(x)
        if p is None:
            return 1e6
        p = np.where(LG > CUT, p, 0)
        t = np.trapezoid(p, LG)
        v = at(p, l) / t
        return 1e6 if not np.isfinite(t) or t <= 0 or (v <= 0).any() else -np.log(v).sum() - prior(x)

    best = None
    for i in range(tries):
        x = np.array(x0) if i == 0 else np.array(x0) + g.normal(0, .3, len(x0)) * np.maximum(np.abs(x0), .3)
        if bounds is not None:
            x = np.clip(x, *np.array(bounds).T)
        r = minimize(loss, x, method="Nelder-Mead", bounds=bounds, options=dict(maxiter=4000, maxfev=4000, xatol=1e-3, fatol=1e-3, adaptive=True))
        best = r if best is None or r.fun < best.fun else best
    return best.x


def softmax(x):
    e = np.exp(np.r_[0., x] - np.max(np.r_[0., x]))
    return e / e.sum()


def peaks(centres, width, w):
    return sum(a * norm(LG, c, width) for a, c in zip(w, centres))


# two peaks and a broken power law: intrinsic masses, times the share found, with measurement error
M1 = np.exp(np.arange(np.log(3), np.log(200), .01))
QQ = np.linspace(.05, 1, 39)
LC = np.log(chirp(M1[:, None], M1[:, None] * QQ))
FOUND = np.exp(G.found(LC, QQ[None]))
BINS = np.clip(((LC - LG[0]) / CELL).round().astype(int), 0, len(LG) - 1)


def two_peaks(x):
    """x: slopes, break, low edge, peaks (centre, width), logits of the shares, slope of the mass ratio. The LVK model of GWTC-4"""
    a1, a2, br, low, c1, s1, c2, s2, t1, t2, beta = x
    if not (0 < s1 < 10 and 0 < s2 < 25 and 15 < br < 60 and 3 <= low < 8 and c1 < c2):
        return None
    f = softmax([t1, t2])
    bp = np.where(M1 < br, (M1 / br) ** -a1, (M1 / br) ** -a2)
    taper = 1 / (1 + np.exp(np.clip(4 / np.maximum(M1 - low, 1e-6) + 4 / (np.minimum(M1 - low, 4 - 1e-6) - 4), -50, 50)))
    taper = np.where(M1 <= low, 0, np.where(M1 >= low + 4, 1, taper))
    n = lambda p: p / np.trapezoid(p, M1)
    p = (f[0] * n(bp * taper) + f[1] * n(norm(M1, c1, s1) * taper) + f[2] * n(norm(M1, c2, s2) * taper)) * M1
    q = QQ[None] ** beta * (M1[:, None] * QQ > low)
    q = q / np.maximum(q.sum(1, keepdims=True), 1e-30)
    y = np.bincount(BINS.ravel(), (p[:, None] * q * FOUND).ravel(), len(LG))
    return blurred(y)


LVK = np.array([1.7, 4.5, 34.1, 5., 9.8, .6, 32.7, 4., 1., -1., 1.2])  # published medians where given (arXiv 2508.18083), otherwise plausible starting values
SD = np.array([.9, .9, 2.2, 1., .3, .4, 2.8, 2., 1.5, 1.5, .7])


def mixture(l, K, seed=0):
    """Gaussian mixture in ln(chirp mass) by EM; smallest width 0.05"""
    g, best = np.random.default_rng(seed), None
    for _ in range(20):
        m, s, w = g.choice(l, K, replace=False), np.full(K, .25), np.full(K, 1 / K)
        for _ in range(300):
            r = w * norm(l[:, None], m, s)
            t = r.sum(1, keepdims=True)
            r = r / t
            n = r.sum(0) + 1e-9
            m, w = (r * l[:, None]).sum(0) / n, n / n.sum()
            s = np.sqrt((r * (l[:, None] - m) ** 2).sum(0) / n + .05 ** 2)
        v = np.log((w * norm(l[:, None], m, s)).sum(1)).sum()
        if best is None or v > best[0]:
            best = v, m, s, w
    return best[1:]


def choose(l, most=8, folds=5):
    """Number of peaks with the best cross-validated likelihood in the training events"""
    i = np.random.default_rng(3).permutation(len(l)) % folds
    v = [sum(np.log((w * norm(l[i == f][:, None], m, s)).sum(1)).sum() for f in range(folds) for m, s, w in [mixture(l[i != f], K, f)]) for K in range(1, most + 1)]
    return int(np.argmax(v)) + 1, v


PAIRS = ((1, 1), (1, 2), (2, 2), (2, 3), (3, 3), (3, 4), (4, 4))


def rungs(x, r=None):
    """Ladder: x = ln of the lowest rung, width, logits of the shares of PAIRS and of a broad part (centre 3, width 0.8)[, ln r]"""
    r = np.exp(x[-1]) if r is None else r
    n = len(PAIRS)
    if not (.02 < x[1] < .4 and 1.3 < r < 3):
        return None
    w = softmax(x[2:2 + n])
    return peaks([x[0] + position(a, b, r) for a, b in PAIRS] + [], x[1], w[1:]) + w[0] * norm(LG, 3., .8)


def fitted(train, quick=False):
    """All models, fitted to the training events"""
    l = train[train > CUT]
    out, par = {}, {}
    out["smooth density"], out["frozen wave"] = kde(LG), wave(LG)
    t = 1 if quick else 3
    x = fit(two_peaks, LVK, train, prior=lambda x: -(((x - LVK) / SD) ** 2).sum() / 2, tries=t)
    par["two peaks and broken power law"], out["two peaks and broken power law"] = x, complete(two_peaks(x))
    K, cv = choose(l)
    m, s, w = mixture(l, K)
    par["Gaussian mixture"], out["Gaussian mixture"] = dict(peaks=K, cv=cv, centres=np.exp(m), widths=s, shares=w), complete((w * norm(LG[:, None], m, s)).sum(1))
    P = np.log([8, 14, 26, 45])
    out["published peaks, equal"] = complete(peaks(P, .09, np.full(4, .25)))
    f = lambda x: softmax(x)[0] * norm(LG, 3., .8) + peaks(P, .09, softmax(x)[1:])
    x = fit(f, np.zeros(4), train, tries=t)
    par["published peaks, fitted heights"], out["published peaks, fitted heights"] = softmax(x), complete(f(x))
    x0 = np.r_[np.log(8.), .12, np.zeros(len(PAIRS))]
    x = fit(lambda x: rungs(x, RUNG), x0, train, tries=t)
    par["ladder, r = 1.9032"], out["ladder, r = 1.9032"] = dict(first=np.exp(x[0]), width=x[1], shares=softmax(x[2:])), complete(rungs(x, RUNG))
    x = fit(rungs, np.r_[x, np.log(RUNG)], train, tries=t)
    par["ladder, free r"], out["ladder, free r"] = dict(first=np.exp(x[0]), width=x[1], shares=softmax(x[2:-1]), r=np.exp(x[-1])), complete(rungs(x))
    # WCT loop: masses proportional to sqrt(lambda_j) of a circle, heights from the smooth density; ln of the lowest mass, width and share of the broad part are fitted
    e = np.log(np.sqrt((np.arange(12) ** 2 + 2 / 3) / (2 / 3)))
    f = lambda x: None if not .02 < x[1] < .4 else (lambda w: softmax([x[2]])[0] * norm(LG, 3., .8) + softmax([x[2]])[1] * peaks(x[0] + e, x[1], w / w.sum()))(np.interp(x[0] + e, LG, kde(LG)))
    q = [(-np.log(at(complete(f(x)), l)).sum(), x) for a in np.log([1.5, 2, 3, 5, 8]) for x in [fit(f, [a, .1, 0.], train, tries=1)]]
    x = min(q, key=lambda v: v[0])[1]
    par["one loop (circle)"], out["one loop (circle)"] = dict(lowest=np.exp(x[0]), width=x[1], broad=softmax([x[2]])[0]), complete(f(x))
    # smooth density times one wave, everything free
    b, c = KM[KM <= 25], np.array([kde(LG)])
    best = None
    for k in b[::5]:
        z = lambda x: kde(LG) * np.exp(x[0] * np.cos(k * LG) + x[1] * np.sin(k * LG))
        r = minimize(lambda x: -(np.log(at(z(x), train) / np.trapezoid(z(x), LG))).sum(), [0., 0.], method="BFGS")
        if best is None or r.fun < best[0]:
            best = r.fun, k, r.x
    z = kde(LG) * np.exp(best[2][0] * np.cos(best[1] * LG) + best[2][1] * np.sin(best[1] * LG))
    par["wave refitted"], out["wave refitted"] = dict(k=best[1], amplitude=np.hypot(*best[2])), z / np.trapezoid(z, LG)
    # does the wave add anything to the conventional models? Frozen amplitude and phase, and both fitted to the training events at k = 9.7
    for t in ("two peaks and broken power law", "Gaussian mixture"):
        f = lambda x, t=t: out[t] * np.exp(x[0] * np.cos(G.K * LG) + x[1] * np.sin(G.K * LG))
        out[f"{t} x frozen wave"] = complete(f([G.A_COS, G.B_SIN]))
        r = minimize(lambda x: -np.log(at(complete(f(x)), l)).sum(), [0., 0.], method="BFGS").x
        out[f"{t} x fitted wave"], par[f"{t} x fitted wave"] = complete(f(r)), dict(amplitude=np.hypot(*r), phase=np.arctan2(r[1], r[0]))
    return out, par


def curve_of(p):
    """k, amplitude and second harmonic of a density above the cut"""
    ok = LG > CUT
    return summary(LG[ok], p[ok])


def compare():
    E = pd.read_csv(DATA / "events.csv")
    l = np.log(E.M_chirp.to_numpy())
    P, par = fitted(TRAIN)
    base = kde(LG)
    T = dict(training=E.set == "training", GWTC5=E.set == "GWTC-5", GWTC6=E.set == "GWTC-6", later=E.set != "training")
    out = {}
    d = {t: 2 * np.log(at(p, l) / at(base, l)) for t, p in P.items()}
    g = np.random.default_rng(9)
    i = g.integers(0, int(T["later"].sum()), (4000, int(T["later"].sum())))
    for t, p in P.items():
        v = d[t][T["later"].to_numpy()]
        b = v[i].sum(1)
        w = (v - d["frozen wave"][T["later"].to_numpy()])[i].sum(1)
        out[t] = {n: float(d[t][m.to_numpy()].sum()) for n, m in T.items()} | dict(later_16=float(np.quantile(b, .16)), later_84=float(np.quantile(b, .84)), beats_frozen_wave=float((w > 0).mean())) | curve_of(p)
        print(f"{t:34s}", {a: round(b, 3) for a, b in out[t].items()})
    clean = lambda v: {a: clean(b) for a, b in v.items()} if isinstance(v, dict) else [clean(b) for b in v] if isinstance(v, (list, tuple, np.ndarray)) else float(v)
    (RES / "models.json").write_text(json.dumps(dict(events={n: int(m.sum()) for n, m in T.items()}, models=out, parameters=clean(par)), indent=1) + "\n")
    np.savez_compressed(CC / "models.npz", grid=LG, **{t: p.astype(np.float32) for t, p in P.items()})
    print(json.dumps(clean(par), indent=None)[:2500])


def draw(p, n, g):
    c = np.cumsum(p)
    return np.interp(g.random(n) * c[-1], c, LG)


def calibrate(B=2000):
    """What the frozen wave and its rivals score when each of them is true; and k of catalogues as large as the real one"""
    z = np.load(CC / "models.npz")
    base = kde(LG)
    now = json.loads((RES / "models.json").read_text())["models"]
    use = ["smooth density", "frozen wave", "two peaks and broken power law", "Gaussian mixture", "ladder, r = 1.9032"]
    s = {t: 2 * np.log(np.maximum(z[t], 1e-30) / base) for t in use}
    g, out = np.random.default_rng(12), {}
    for t in use:
        X = draw(z[t].astype(float), B * 171, g).reshape(B, 171)
        T = {u: np.interp(X, LG, s[u]).sum(1) for u in use[1:]}
        k = np.array([summary(x)["k"] for x in draw(z[t].astype(float), 500 * 344, g).reshape(500, 344)])
        o = dict(frozen_score=[float(v) for v in np.quantile(T["frozen wave"], (.16, .5, .84))], p_frozen_score=float((np.sum(T["frozen wave"] >= now["frozen wave"]["later"]) + 1) / (B + 1)), k=[float(v) for v in np.quantile(k, (.16, .5, .84))], k_9_2_to_10_7=float(((k > 9.2) & (k < 10.7)).mean()))
        for u in use[2:]:
            d, seen = T[u] - T["frozen wave"], now[u]["later"] - now["frozen wave"]["later"]
            o[f"lead of {u}"] = dict(median=float(np.median(d)), seen=float(seen), p_at_least=float((np.sum(d >= seen) + 1) / (B + 1)), p_at_most=float((np.sum(d <= seen) + 1) / (B + 1)))
        if f"{t} x frozen wave" in z.files:  # what the frozen wave adds to this model
            q = 2 * np.log(np.maximum(z[f"{t} x frozen wave"], 1e-30) / np.maximum(z[t], 1e-30))
            d, seen = np.interp(X, LG, q).sum(1), now[f"{t} x frozen wave"]["later"] - now[t]["later"]
            o["gain by the frozen wave"] = dict(median=float(np.median(d)), seen=float(seen), p_at_least=float((np.sum(d >= seen) + 1) / (B + 1)))
        out[t] = o
        print(t, {a: (b if not isinstance(b, dict) else {c: round(e, 4) for c, e in b.items()}) for a, b in o.items()})
    (RES / "calibration.json").write_text(json.dumps(out, indent=1) + "\n")


def fold(job):
    """Models fitted to nine tenths of all events, scored on the rest"""
    f, folds = job
    l = np.log(pd.read_csv(DATA / "events.csv").M_chirp.to_numpy())
    i = np.random.default_rng(6).permutation(len(l)) % folds
    train, test = l[i != f], l[i == f]
    a, b = train[train > CUT], test[test > CUT]
    hs = np.arange(.08, .31, .02)
    loo = [np.log((norm(a[:, None], train[None], h).sum(1) - norm(0., 0., h)) / (len(train) - 1)).sum() for h in hs]
    D = {}
    D["smooth density"] = kde(LG, train, H)
    D["smooth density, best width"] = kde(LG, train, hs[int(np.argmax(loo))])
    D["two peaks and broken power law"] = two_peaks(fit(two_peaks, LVK, train, prior=lambda x: -(((x - LVK) / SD) ** 2).sum() / 2, tries=1))
    for K in (3, 4, 5, 6):
        m, s, w = mixture(a, K, f)
        D[f"Gaussian mixture, {K}"] = (w * norm(LG[:, None], m, s)).sum(1)
    D["ladder, r = 1.9032"] = rungs(fit(lambda x: rungs(x, RUNG), np.r_[np.log(8.), .12, np.zeros(len(PAIRS))], train, tries=1), RUNG)
    out = {}
    for t in list(D):
        g = lambda x, t=t: complete(D[t] * np.exp(x[0] * np.cos(G.K * LG) + x[1] * np.sin(G.K * LG)))
        r = minimize(lambda x: -np.log(at(g(x), a)).sum(), [0., 0.], method="BFGS").x
        out[t], out[t + " x wave"] = (np.log(at(p, b)) for p in (g([0., 0.]), g(r)))
    return out


def folds(n=10):
    """Tenfold cross-validation with all 344 events; the wave has the fixed k = 9.7, amplitude and phase are fitted"""
    with ProcessPoolExecutor(3) as ex:
        q = list(ex.map(fold, [(f, n) for f in range(n)]))
    base = np.concatenate([a["smooth density"] for a in q])
    out, g = {}, np.random.default_rng(2)
    i = g.integers(0, len(base), (4000, len(base)))
    for t in q[0]:
        d = 2 * (np.concatenate([a[t] for a in q]) - base)
        out[t] = dict(score=float(d.sum()), sd=float(d[i].sum(1).std()))
        if t.endswith(" x wave"):
            e = 2 * np.concatenate([a[t] - a[t[:-7]] for a in q])
            out[t] |= dict(gain=float(e.sum()), gain_sd=float(e[i].sum(1).std()))
        print(f"{t:42s}", {a: round(b, 2) for a, b in out[t].items()})
    (RES / "folds.json").write_text(json.dumps(out, indent=1) + "\n")


# ------------------------------------------------------------------ spin
def spin():
    """Share f of repeated mergers in each rung from the spread of chi_eff; limits one-sided 95%. Remnants spin with about 0.69 in any direction; everything else is a normal
    distribution with free mean and width (0.05 to 0.25, errors included). Errors of 0.12 are added to the repeated mergers"""
    E = pd.read_csv(DATA / "events.csv")
    E = E[E.chi_eff.notna() & (E.M_chirp > 4)]
    l, x = np.log(E.M_chirp.to_numpy()), E.chi_eff.to_numpy()
    _, _, a, b, eff = clusters("peak", 5, 1e9, 5, count=2000, size=100, spin=.2)
    kinds = {"1+2": eff[(np.minimum(a, b) == 1) & (np.maximum(a, b) == 2)], "2+2": eff[(a == 2) & (b == 2)], "3+3": eff[(a == 3) & (b == 3)]}
    grid = np.linspace(-1.2, 1.2, 481)
    dens = {t: np.maximum(np.interp(x, grid, norm(grid[:, None], (v[:4000])[None], .12).mean(1)), 1e-12) for t, v in kinds.items()}
    out = dict(spread_expected={t: float(np.sqrt(v.var() + .12 ** 2)) for t, v in kinds.items()}, rungs={})
    first = np.log(json.loads((RES / "models.json").read_text())["parameters"]["ladder, r = 1.9032"]["first"])
    for t, (u, v), kind in (("rung 1", (first - .25, first + .15), "2+2"), ("between, 1+2", (first + .16, first + .46), "1+2"), ("rung 2", (first + .47, first + .82), "2+2"), ("rung 3", (first + 1.05, first + 1.55), "3+3"), ("above", (first + 1.55, 9.), "3+3")):
        m = (l > u) & (l < v)
        f = np.linspace(0, 1, 101)
        L = np.full(len(f), -np.inf)
        for mu in np.linspace(-.1, .3, 21):
            for s in np.linspace(.05, .25, 21):
                L = np.maximum(L, np.log((1 - f)[:, None] * norm(x[m], mu, s)[None] + f[:, None] * dens[kind][m][None]).sum(1))
        ok = f[2 * (L.max() - L) < 2.71]
        out["rungs"][t] = dict(chirp_mass=[float(np.exp(u)), float(np.exp(min(v, 5.3)))], events=int(m.sum()), mean=float(x[m].mean()), spread=float(x[m].std(ddof=1)), compared_with=kind, share=float(f[L.argmax()]), share_low=float(ok.min()), share_high=float(ok.max()), loss_if_all=float(2 * (L.max() - L[-1])))
    (RES / "spin.json").write_text(json.dumps(out, indent=1) + "\n")
    print(out["spread_expected"])
    for t, v in out["rungs"].items():
        print(t, {a: np.round(b, 3) if not isinstance(b, str) else b for a, b in v.items()})


if __name__ == "__main__":
    a = sys.argv[1:]
    {"ladder": ladder, "simulate": simulate, "compare": lambda: compare(), "calibrate": lambda: calibrate(), "folds": lambda: folds(), "spin": lambda: spin()}[a[0]]()
