"""Checks on the frozen predictions, written after their result was known: python fs_checks.py [scaling|power1|power2]. Writes checks/<name>.json.

scaling  P4 again on the wave-free twins, on labels shuffled only among ions with similar windows, and for neighbouring sequences
power1   how often P1 would have passed if every unseen spectrum carried a wave at k* with a random phase
power2   how often P2 would have passed if every frozen note went on beyond 50,000 per cm, at full or half strength
"""
import sys
from concurrent.futures import ProcessPoolExecutor

import pandas as pd

from fs_engine import *  # noqa: F403
from core import frozen_score
from fs_data import lines
from fs_prospective import load, z_of
from fs_twins import Twin

OUT = FS / "checks"
rng = np.random.default_rng(20261226)


def built(name, cox, window="full"):
    S = Spectrum(name, lines(name, window)[0]["wavenumber_cm"])
    S.cox = tuple(cox)
    return S


def waved(S, g, n, A, k, phi):
    c = S.lo + S.cell * (np.arange(S.cells) + .5)
    h = np.exp(A * np.cos(k * c + np.reshape(phi, (-1, 1))))
    lam = S.rates(g, n, *S.cox, S.cells) * h / ((S.envelope * h).sum(1, keepdims=True) / S.envelope.sum())
    Y = g.poisson(lam).reshape(n, S.n, -1).sum(2).astype(float)
    return Y, smooth(Y)


# ------------------------------------------------------------------ P4
KS = np.arange(20, 78.1, .25)


def twin_curves(a):
    S = built(*a)
    return [np.interp(KS, T.K, np.log1p(np.maximum(T.curve_main, 0))) for T in (Twin(S, gen(a[0], 20, i)) for i in range(2))]


def scaling():
    I = [d for d in load() if d["charge"] >= 3 and d["lines"] >= 200]
    e, u, R = np.array([d["electrons"] for d in I]), np.array([d["unseen"] for d in I]), np.array([d["decades"] for d in I])
    X = []
    for d in I:
        c = np.load(FS / "curves" / f"{d['spectrum']}.npz")
        X.append(np.interp(KS, c["k"], np.log1p(np.maximum(c["d160"], 0))))
    with ProcessPoolExecutor(3) as ex:
        W = list(ex.map(twin_curves, [(d["spectrum"], d["cox"]) for d in I]))
    a, b = np.triu_indices(len(I), 1)
    w = u[a] | u[b]
    a, b = a[w], b[w]
    order = np.argsort(R)
    blocks = [order[i:i + 10] for i in range(0, len(order), 10)]

    def near(v):
        v = v.copy()
        for q in blocks:
            v[q] = v[rng.permutation(q)]
        return v

    def test(X):
        C = np.corrcoef(X)[a, b]
        f = lambda v: C[v[a] == v[b]].mean()
        o, z, y = f(e), np.array([f(rng.permutation(e)) for _ in range(5000)]), np.array([f(near(e)) for _ in range(5000)])
        return dict(same_electrons=float(o), neighbours=float(C[np.abs(e[a] - e[b]) == 1].mean()), shuffled=float(z.mean()), p=float((np.sum(z >= o) + 1) / 5001), shuffled_similar_windows=float(y.mean()), p_similar_windows=float((np.sum(y >= o) + 1) / 5001))
    C = np.corrcoef(X)
    out = dict(real=test(X), twins=[test([w[i] for w in W]) for i in range(2)], by_sequence=[])
    for v in np.unique(e):
        i = np.flatnonzero(e == v)
        if len(i) >= 2:
            c = C[np.ix_(i, i)][np.triu_indices(len(i), 1)]
            out["by_sequence"].append(dict(electrons=int(v), ions=[I[j]["spectrum"] for j in i], mean_similarity=float(c.mean())))
    C1 = np.corrcoef(X)[a, b]
    for v in ([2], list(range(60, 90))):  # does one family carry the result?
        q = ~np.isin(e[a], v) & ~np.isin(e[b], v)
        f = lambda s: C1[q & (s[a] == s[b])].mean()
        z = np.array([f(near(e)) for _ in range(5000)])
        out[f"without electrons {v[0]} to {v[-1]}"] = dict(same_electrons=float(f(e)), shuffled_similar_windows=float(z.mean()), p_similar_windows=float((np.sum(z >= f(e)) + 1) / 5001))
    return out


# ---------------------------------------------------------------- power
def flip_p(Z, cl, n=2000):
    """p of the clustered sign-flip test for every row of Z."""
    M = np.array([Z[:, cl == c].mean(1) for c in np.unique(cl)]).T
    s = rng.choice([-1.0, 1.0], (n, M.shape[1]))
    return ((M @ s.T / M.shape[1] >= M.mean(1)[:, None] - 1e-12).sum(1) + 1) / (n + 1)


def experiments(P, cl, runs=400):
    """P[spectrum][strength] = p-values of spectra with the wave. Twins have none, so their p-values are uniform."""
    out = {}
    for A in P[0]:
        Z = np.array([z_of(rng.choice(p[A], runs)) for p in P]).T - z_of(rng.uniform(size=(2, runs, len(P)))).mean(0)
        out[str(A)] = float((flip_p(Z, cl) < .01).mean())
    return out


def star(a):
    S, g = built(*a), gen(a[0], 50)
    j = [S.jstar]
    sc = etv.Scanner(S.ell, S.K[np.unique(np.clip(np.r_[S.jstar - 1:S.jstar + 2], 0, len(S.K) - 1))])
    m = int(np.flatnonzero(sc.k == S.K[j[0]])[0]) if hasattr(sc, "k") else 1
    f = lambda Y, b: sc.scan(Y, b, double=True, curves=True)[3][:, m]
    z = np.sort(f(*S.draw("cox", g, 1000)))
    return {A: (len(z) - np.searchsorted(z, f(*waved(S, g, 200, A, K_STAR, g.uniform(-np.pi, np.pi, 200)))) + 1) / (len(z) + 1) for A in (0., .05, .1, .15, .25)}


def go_on(a):
    name, cox, q = a
    S, g = built(name, cox, "beyond"), gen(name, 51)
    c, s = q["A"] * np.cos(q["phi"]), -q["A"] * np.sin(q["phi"])
    f = lambda Y, B: frozen_score(Y, fit(Y, B, S.ell, q["k"], iters=20)[2], np.full(len(Y), c), np.full(len(Y), s), np.full(len(Y), q["k"]), S.ell)
    z = np.sort(f(*S.draw("cox", g, 2000)))
    return {t: (len(z) - np.searchsorted(z, f(*waved(S, g, 200, t * q["A"], q["k"], np.full(200, q["phi"])))) + 1) / (len(z) + 1) for t in (0., .5, 1.)}


def power1():
    V = [d for d in load() if d["unseen"] and d["lines"] >= 200 and d["k_min"] <= K_STAR]
    with ProcessPoolExecutor(3) as ex:
        P = list(ex.map(star, [(d["spectrum"], d["cox"]) for d in V]))
    return dict(spectra=len(V), chance_to_pass_by_amplitude=experiments(P, np.array([d["electrons"] for d in V])))


def power2():
    own = json.loads((FS / "predictions" / "own_notes.json").read_text())
    W = [d for d in load() if d["beyond"]]
    with ProcessPoolExecutor(3) as ex:
        P = list(ex.map(go_on, [(d["spectrum"], d["beyond"]["cox"], own[d["spectrum"]]) for d in W]))
    return dict(spectra=len(W), median_frozen_amplitude=float(np.median([own[d["spectrum"]]["A"] for d in W])), chance_to_pass_by_share_of_frozen_amplitude=experiments(P, np.array([d["electrons"] for d in W])),
                observed=[dict(spectrum=d["spectrum"], p=d["beyond"]["p"], lines=d["beyond"]["lines"], k=d["beyond"]["k_frozen"], phase_shift_deg=d["beyond"]["phase_shift_deg"]) for d in W])


if __name__ == "__main__":
    lib()
    OUT.mkdir(exist_ok=True)
    for n in sys.argv[1:] or ("scaling", "power1", "power2"):
        r = globals()[n]()
        (OUT / f"{n}.json").write_text(json.dumps(r, indent=1) + "\n")
        print(n, json.dumps({k: v for k, v in r.items() if k not in ("observed", "by_sequence")}))
