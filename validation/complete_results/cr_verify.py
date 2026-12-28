"""Second implementation of the molecule test, written before the measured constants were read, with numpy and pandas only and no code of this project:
python cr_verify.py -> results/verify.json

Input: constants.csv (measured), predictions.npz (frozen levels), ../scale_relations/{molecules.npz, constants.csv}. Everything else is computed here from the definitions in the protocols.
The Poisson fit is solved with Newton steps for all k at once, permutations use another generator and another seed."""
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
K = np.linspace(.5, 80, 2500)
CELL = np.log(10) / 40  # the range is a whole number of these, 4 bins in each
N = 200000


def energies(w, wx, b, a, d):
    v, j = np.meshgrid(np.arange(4) + .5, np.arange(11.) * np.arange(1, 12), indexing="ij")
    return w * v - wx * v * v + b * j - a * v * j - d * j * j


def transitions(e):
    """all changes of v from 0 up, with N -> N - 1 and N -> N + 1, each line once"""
    s = set()
    out = []
    for v1 in range(4):
        for n1 in range(11):
            for v2 in range(4):
                for n2 in (n1 - 1, n1 + 1):
                    if 0 <= n2 <= 10 and ((v2, n2), (v1, n1)) not in s:
                        s.add(((v1, n1), (v2, n2)))
                        out.append(abs(e[v1, n1] - e[v2, n2]))
    out = np.array(out)
    return out[out > 1e-9 * out.max()]


def curve(x):
    """improvement of a Poisson fit by a wave in ln x, for every k; range; highest peak"""
    x = np.unique(x)
    c = int(.005 * len(x))
    l = np.log(x[c:len(x) - c])
    m = max(4, int(np.ceil((l[-1] - l[0]) / CELL - 1e-9)))
    R, lo = m * CELL, (l[0] + l[-1] - m * CELL) / 2
    y = np.bincount(np.clip(((l - lo) / R * 4 * m).astype(int), 0, 4 * m - 1), minlength=4 * m).astype(float)
    t = np.arange(-24, 25)
    g = np.exp(-t ** 2 / 72.)
    p = np.pad(y, 24, mode="edge")
    base = np.maximum(np.convolve(p, g / g.sum(), "valid"), 1e-12)
    u = lo + (np.arange(4 * m) + .5) * R / (4 * m)
    z = (u - u.mean()) / u.std()
    k = K[K >= max(K[0], 6 * np.pi / R)]

    def deviance(X):  # X: [cases, bins, terms]
        beta = np.zeros((len(X), X.shape[2]))
        beta[:, 0] = np.log(y.sum() / base.sum())
        for _ in range(80):
            mu = base * np.exp(np.clip(np.einsum("cbt,ct->cb", X, beta), -10, 10))
            H = np.einsum("cbt,cb,cbs->cts", X, mu, X) + 1e-8 * np.eye(X.shape[2])
            step = np.linalg.solve(H, (np.einsum("cbt,cb->ct", X, y - mu) - 1e-8 * beta)[..., None])[..., 0]
            beta += step
            if np.abs(step).max() < 1e-9:
                break
        mu = np.maximum(base * np.exp(np.clip(np.einsum("cbt,ct->cb", X, beta), -10, 10)), 1e-12)
        return 2 * (mu - y + np.where(y > 0, y * np.log(np.maximum(y, 1e-300) / mu), 0)).sum(1)
    one = np.ones_like(u)
    D0 = deviance(np.stack([one, z], 1)[None])[0]
    a = np.outer(k, u)
    D = D0 - deviance(np.stack([np.broadcast_to(one, a.shape), np.broadcast_to(z, a.shape), np.cos(a), np.sin(a)], 2))
    full = np.full(len(K), np.nan)
    full[len(K) - len(k):] = D
    return full, R, k[D.argmax()]


def root(c):
    return np.sqrt(np.maximum(c, 0))


def like(a, b):
    ok = np.isfinite(a) & np.isfinite(b)
    return np.corrcoef(root(a[ok]), root(b[ok]))[0, 1]


def loop(R, weight, stretch=1.):
    n = np.arange(200)
    E = np.sqrt(np.unique(n.astype(float)) ** 2 + weight)
    E = E[E > 0]
    l = np.log(E / E[0])
    l = l[l <= R + 1e-9]
    w = np.exp(-l)
    s = K / stretch
    q = np.interp(s, K, (np.abs(np.exp(1j * np.outer(K, l)) @ (w / w.sum())) * (1 - np.exp(-(K * 6 * np.log(10) / 160) ** 2 / 2))) ** 2)
    return np.where(K >= max(K[0], 6 * np.pi / R) - 1e-9, q, np.nan)


def partial(p, d, q):
    ok = np.isfinite(p) & np.isfinite(d) & np.isfinite(q)
    X = np.column_stack([np.ones(ok.sum()), root(q[ok])])
    r = [v - X @ np.linalg.lstsq(X, v, rcond=None)[0] for v in (root(p[ok]), root(d[ok]))]
    return np.corrcoef(*r)[0, 1]


def kind(a, b):
    if a == b:
        return "same"
    if a in "HD" or b in "HD":
        return "hydride"
    return {"Se": "S"}.get(b, b)


def swap(X, kinds, g):
    sets = [np.flatnonzero(kinds == u) for u in np.unique(kinds)]
    sets = [q for q in sets if len(q) > 2]
    n, tot, own = sum(map(len, sets)), np.zeros(N), 0
    for q in sets:
        own += np.diag(X)[q].sum()
        for i in range(0, N, 4000):
            P = g.permuted(np.tile(np.arange(len(q)), (4000, 1)), axis=1)
            tot[i:i + 4000] += X[np.ix_(q, q)][np.arange(len(q)), P].sum(1)
    return dict(n=n, value=own / n, chance=tot.mean() / n, exceedances=int((tot >= own - 1e-9).sum()), p=(int((tot >= own - 1e-9).sum()) + 1) / (N + 1))


def signs(d, g):
    d = np.asarray(d)
    hit = sum(int(((2 * g.integers(0, 2, (2000, len(d))) - 1) @ d >= d.sum() - 1e-12).sum()) for _ in range(N // 2000))
    return dict(n=len(d), value=d.mean(), exceedances=hit, p=(hit + 1) / (N + 1))


def main():
    g = np.random.default_rng(987654)
    C = pd.read_csv(HERE / "constants.csv", keep_default_na=False)
    z = np.load(HERE / "predictions.npz")
    row = {n: i for i, n in enumerate(z["molecule"])}
    names = [f"{a}-{b}" for a, b in zip(C.a, C.b)]
    col = {c: i for i, c in enumerate(z["columns"])}
    T = z["theory"][[row[n] for n in names]]
    lev = np.stack([[T[:, col[f"E{v}_{n}"]] for n in range(11)] for v in range(4)]).transpose(2, 0, 1)
    c5 = C[["omega", "omega_x", "B", "alpha", "D"]].to_numpy(float)
    M, P = [curve(transitions(energies(*c))) for c in c5], [curve(transitions(e)) for e in lev]
    D, R, k = np.array([m[0] for m in M]), np.array([m[1] for m in M]), np.array([m[2] for m in M])
    Q = np.array([p[0] for p in P])
    kinds = np.array([kind(a, b) for a, b in zip(C.a, C.b)])
    n = len(C)
    X = np.array([[like(q, d) for q in Q] for d in D])
    kq = np.array([[K[np.nanargmax(np.where(K >= max(K[0], 6 * np.pi / r) - 1e-9, q, np.nan))] for q in Q] for r in R])
    near = lambda q: (np.abs(np.log(q / k[:, None])) < .03).astype(float)
    # line groups by change of v: mean, width, number
    kp, k1 = np.full((n, n), np.nan), np.full((n, n), np.nan)
    for j, e in enumerate(lev):
        G = []
        for d in range(4):
            x = [abs(e[v + d, m] - e[v, m2]) for v in range(4 - d) for m in range(11) for m2 in (m - 1, m + 1) if 0 <= m2 <= 10 and (d or m > m2)]
            G.append((np.log(x).mean(), np.log(x).std(), len(x)))
        s = sorted(range(4), key=lambda i: -G[i][2])
        best = None
        pairs = [(a, b) for a in range(4) for b in range(a + 1, 4)]
        a, b = max(pairs, key=lambda p: G[p[0]][2] * G[p[1]][2])
        k1[:, j] = 2 * np.pi / abs(G[a][0] - G[b][0])
        cand = []
        for a, b in pairs:
            d = abs(G[a][0] - G[b][0])
            h = np.arange(1, int(80 * d / (2 * np.pi)) + 1)
            f = 2 * np.pi * h / d
            q = G[a][2] * G[b][2] * np.exp(-f ** 2 * (G[a][1] ** 2 + G[b][1] ** 2) / 2) * (1 - np.exp(-(f * 6 * np.log(10) / 160) ** 2 / 2)) ** 2
            cand += list(zip(f, q))
        cand = np.array(cand)
        for i in range(n):
            ok = cand[cand[:, 0] >= max(K[0], 6 * np.pi / R[i]) - 1e-9]
            kp[i, j] = ok[ok[:, 1].argmax(), 0] if len(ok) else np.nan
    old = np.load(HERE.parent / "scale_relations" / "molecules.npz")
    hyd = np.array([any(q in ("H", "D") for q in m.split("-")) for m in old["molecule"]])
    gen = {t: np.nanmean(root(old["curves"][s].astype(float)), 0) ** 2 for t, s in ((True, hyd), (False, ~hyd))}
    E = {"V1": swap(X, kinds, g), "V2": swap(near(kq), kinds, g), "V3": signs([X[i, i] - like(gen[kinds[i] == "hydride"], D[i]) for i in range(n)], g)}
    r, mu = np.log(T[:, col["omega"]] / T[:, col["B"]]), np.log(T[:, col["reduced_mass"]])
    fam = np.array([m.replace("D", "H") if "D" in m.split("-") else m for m in names])
    pick = []
    for i in range(n):
        o = np.flatnonzero(fam != fam[i])
        a, b = o[np.abs(r[o] - r[i]).argmin()], o[np.abs(mu[o] - mu[i]).argmin()]
        if a != b:
            pick.append(like(D[a], D[i]) - like(D[b], D[i]))
    E["V4"] = signs(pick, g)
    E["W1"], E["W2"] = swap(near(kp), kinds, g), swap(near(k1), kinds, g)
    S = (.8, .9, 1.1, 1.2)
    c = [loop(q, 2 / 3) for q in R]
    E["W3"] = signs([like(c[i], D[i]) - np.mean([like(loop(R[i], 2 / 3, s), D[i]) for s in S]) for i in range(n)], g)
    E["W4"] = signs([like(c[i], D[i]) - like(loop(R[i], 0.), D[i]) for i in range(n)], g)
    E["W5"] = signs([partial(c[i], D[i], Q[i]) - np.mean([partial(loop(R[i], 2 / 3, s), D[i], Q[i]) for s in S]) for i in range(n)], g)
    A = json.loads((HERE / "results" / "blind.json").read_text())["endpoints"]
    first = pd.read_csv(HERE / "molecules.csv", keep_default_na=False)
    out = dict(molecules=n, same_k=float((np.abs(np.log(first.k.to_numpy(float) / k)) < 1e-5).mean()), largest_difference_of_a_match=float(np.abs(first.match_direct.to_numpy(float) - np.diag(X)).max()), endpoints={})
    for q, e in E.items():
        f = next(v for t, v in A.items() if t.startswith(q + " "))
        out["endpoints"][q] = {a: (float(b) if isinstance(b, float) else b) for a, b in e.items()} | dict(first_value=f["value"], first_p=f["p"])
    (HERE / "results" / "verify.json").write_text(json.dumps(out, indent=1, default=float) + "\n")
    print(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main()
