"""All pairs of spectra, families, templates, null catalogues (PROTOCOL.md, A8 to A10).

python pc_pairs.py envelopes [workers]           smooth densities of the clumped-line null -> cache/env_<spectrum>.npz
python pc_pairs.py nulls <kind> <from> <to> [workers]   catalogues without a wave through the same chain -> cache/null_<kind>_<i>.npz; kind: cox, clusters
python pc_pairs.py                               pairs of the real lists, families, templates, comparison with the nulls -> results/pairs.json, pairs.npz, families.csv
"""
import ctypes
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor

from pc_closure import scans
from pc_lists import PC, SL, lines, np, pd
from pc_measure import CACHE, M, Scan, profile

sys.path.append(str(SL))
XG = np.exp(np.linspace(np.log(.3), np.log(3.), 160))  # k / k*
OUT = np.abs(np.log(XG)) > .15  # the fundamental is left out
LEN = 2048


# ------------------------------------------------------------- one structure
def structure(S):
    """k, harmonics, D(k/k*) without the fundamental, profile without the fundamental"""
    c = S.notes()
    h = (c / np.abs(c[0]) * np.exp(-1j * np.angle(c[0]) * np.arange(1, M + 1)))[1:]
    x = np.interp(XG * S.k, S.K, S.D, left=np.nan, right=np.nan) / S.top
    z, a = profile(S)
    p = np.zeros(LEN)
    n = min(LEN // 2, len(z))
    p[:n] = z[:n]
    return dict(k=S.k, R=S.R, N=S.N, amplitude=2 * abs(c[0]), harmonics=h, scaled=x.astype(np.float32), profile=p.astype(np.float32), curve=S.curve(), agree=0)


def stack(q):
    return {k: np.array([a[k] for a in q]) for k in q[0]}


def real_one(job):
    return structure(Scan(lines(*job)[0].wavenumber_cm.to_numpy(float)))


# ------------------------------------------------------------- similarities
def cosine(H):
    """Real part of the scalar product of the harmonic vectors, normalized"""
    H = H / np.sqrt((np.abs(H) ** 2).sum(1, keepdims=True))
    return (H @ H.conj().T).real


def scaled(X):
    from agreement import matrix
    X = np.where(OUT, X, np.nan)
    with np.errstate(all="ignore"):
        S = matrix(X, X, 1)
    ok = np.isfinite(X).astype(float)
    return np.where(ok @ ok.T >= 40, S, np.nan)


def shifted(P):
    """Highest correlation of two profiles over shifts by whole cycles"""
    P = P - P.mean(1, keepdims=True) * 0
    F = np.fft.rfft(P / np.sqrt((P ** 2).sum(1, keepdims=True)), axis=1).astype(np.complex64)
    S = np.empty((len(P), len(P)), np.float32)
    for i in range(len(P)):
        S[i] = np.fft.irfft(F * F[i].conj(), LEN, axis=1)[:, ::16].max(1)
    return S


def similarities(Q):
    return {"harmonics": cosine(Q["harmonics"]), "scaled curve": scaled(Q["scaled"]), "scaled density": shifted(Q["profile"])}


def clusters(S, cut):
    """Average linkage; sizes of all clusters of lists that are more alike than cut on average"""
    from scipy.cluster.hierarchy import fcluster, linkage
    from scipy.spatial.distance import squareform
    D = 1 - np.nan_to_num(S, nan=np.nanmean(S))
    D = np.maximum((D + D.T) / 2, 0)
    np.fill_diagonal(D, 0)
    return fcluster(linkage(squareform(D, checks=False), "average"), 1 - cut, "distance")


def summary(Q, info, cuts=None):
    """The numbers compared between the real and the null catalogues"""
    out, u = {}, np.triu_indices(len(Q["k"]), 1)
    seq, q, el = info["electrons"].to_numpy(), info["charge"].to_numpy(), info["element"].to_numpy(str)
    same = {"same number of electrons": (seq[u[0]] == seq[u[1]]) & (np.minimum(q[u[0]], q[u[1]]) >= 3), "same element": el[u[0]] == el[u[1]], "same charge": q[u[0]] == q[u[1]]}
    for t, S in similarities(Q).items():
        s = S[u]
        ok = np.isfinite(s)
        e = np.linalg.eigvalsh(np.nan_to_num(S - np.nanmean(S)))
        o = {"mean": float(np.nanmean(s)), "highest 1%": float(np.nanquantile(s, .99)), "largest eigenvalue": float(e[-1] / len(S))}
        o |= {k: float(s[m & ok].mean() - s[ok].mean()) for k, m in same.items()}
        for c in (.3, .5, .7):
            n = np.bincount(clusters(S, c))
            o |= {f"largest family at {c}": int(n.max()), f"lists in families of 5 at {c}": int(n[n >= 5].sum())}
        out[t] = o
    a = np.abs(np.log(Q["k"][u[0]] / Q["k"][u[1]]))
    out["frequency"] = {"pairs within 3%": float((a < .03).mean())} | {f"{k}, within 3%": float((a[m] < .03).mean()) for k, m in same.items()}
    return out


# ---------------------------------------------------------- null catalogues
def envelope_one(job):
    import fs_engine as F
    name, group = job
    f = CACHE / f"env_{name}.npz"
    if not f.exists():
        S = F.Spectrum(name, lines(name, group)[0].wavenumber_cm.to_numpy(float))
        np.savez_compressed(f, envelope=S.envelope, lo=S.lo, R=S.R, N=S.N, cells=S.cells)
    return name


def cox_lines(name, s, L, g):
    from fs_engine import lib
    z = np.load(CACHE / f"env_{name}.npz")
    cells, lo, cell, env = int(z["cells"]), float(z["lo"]), float(z["R"]) / int(z["cells"]), np.ascontiguousarray(z["envelope"])
    v = lambda a: a.ctypes.data_as(ctypes.c_void_p)
    for _ in range(50):
        e, lam = g.standard_normal((1, cells)), np.empty((1, cells))
        lib().cox_rates(1, cells, cells, v(e), v(env), ctypes.c_double(np.exp(-cell / L)), ctypes.c_double(s), v(lam))
        n = g.poisson(lam[0])
        if n.sum() >= 15:
            break
    l = np.repeat(lo + cell * (np.arange(cells) + g.random(cells) * .98 + .01), n)
    return np.exp(np.r_[l, lo + 1e-9, lo + float(z["R"]) - 1e-9])


def cluster_lines(m, s, w, g):
    """Groups with the list's own numbers and widths, centres drawn from the smoothed distribution of its centres"""
    sd = max(np.sqrt(np.cov(m, aweights=w)) if len(m) > 1 else .1, .05)
    c = g.choice(m, len(m), p=w / w.sum()) + g.normal(0, .5 * sd, len(m))
    l = np.concatenate([g.normal(a, max(b, .002), int(n)) for a, b, n in zip(c, s, w)])
    return np.exp(l - l.mean() + 10)


def null_one(job):
    name, kind, i, s, L, groups = job
    g = np.random.default_rng([20261225, 7, i, int.from_bytes(name.encode(), "big") % 2 ** 61])
    for _ in range(2000):  # a list too short for a scan is drawn again
        x = cluster_lines(*groups, g) if kind == "clusters" and groups is not None else cox_lines(name, s, L, g)
        if len(x) >= 15 and np.log(x.max() / x.min()) >= .25:
            return structure(Scan(x))
    raise RuntimeError(name)


def nulls(kind, a, b, workers=3):
    from pc_closure import moments
    T = scans()[0]
    C = pd.read_csv(PC / "null.csv").set_index("spectrum")
    G = {n: moments(d, "ln_measured") for n, d in pd.read_csv(PC / "groups.csv.gz").groupby("spectrum")}
    G = {n: v for n, v in G.items() if len(v[0]) >= 2 and v[2].sum() >= 20}
    with ProcessPoolExecutor(workers) as ex:
        for i in range(a, b):
            f = CACHE / f"null_{kind}_{i}.npz"
            if f.exists():
                continue
            t = time.time()
            q = stack(list(ex.map(null_one, [(n, kind, i, C.s[n], C.L[n], G.get(n)) for n in T.spectrum], chunksize=4)))
            np.savez_compressed(f, **q)
            print(kind, i, round(time.time() - t), "s", flush=True)


# ---------------------------------------------------------------- templates
def jump_type(pair):
    """4s-4p|3d-4p for the leading pair of groups"""
    from pc_groups import conf
    out = []
    for a in str(pair).split(" | "):
        if ">" not in a:
            return ""
        x, y = ({s[:2]: s[2] for s in conf(c)} for c in a.split(">"))
        d = {s: y.get(s, 0) - x.get(s, 0) for s in {*x, *y}}
        lo, hi = min(d, key=d.get), max(d, key=d.get)
        out.append("-".join(f"{n}{'spdfghik'[l]}" for n, l in (lo, hi)))
    return "|".join(sorted(out))


def templates(V, klass, avoid, g, draws=20000):
    """Mean structure of the other lists of the class as a prediction for a withheld one: own class against exchanged classes.

    V: one row per list; avoid: lists with the same value never enter the template"""
    V = np.asarray(V)
    fin = np.isfinite(V)
    X = np.where(fin, V, 0)
    use = [i for i in range(len(V)) if klass[i] != "" and ((klass == klass[i]) & (avoid != avoid[i])).sum() >= 2]
    if len(use) < 20:
        return None
    U = np.unique(klass[use])
    own, S = np.empty(len(use)), np.full((len(use), len(U)), np.nan)

    def sim(t, i):
        ok = fin[i] & np.isfinite(t)
        if ok.sum() < 3:
            return np.nan
        a, b = X[i][ok], t[ok]
        if np.iscomplexobj(V):
            return float((a * b.conj()).sum().real / max(np.sqrt((np.abs(a) ** 2).sum() * (np.abs(b) ** 2).sum()), 1e-12))
        a, b = a - a.mean(), b - b.mean()
        return float((a * b).sum() / max(np.sqrt((a * a).sum() * (b * b).sum()), 1e-12))

    for j, u in enumerate(U):
        m = klass == u
        for r, i in enumerate(use):
            q = m & (avoid != avoid[i])
            q[i] = False
            if q.sum() >= 2:
                with np.errstate(all="ignore"):
                    t = X[q].sum(0) / np.where(fin[q].sum(0) >= 1, fin[q].sum(0), np.nan)
                S[r, j] = sim(t, i)
    at = np.searchsorted(U, klass[use])
    own = S[np.arange(len(use)), at]
    S = np.where(np.isfinite(S), S, np.nanmean(S, 1, keepdims=True))
    z = np.array([S[np.arange(len(use)), g.permutation(len(U))[at]].mean() for _ in range(draws)])
    d = float(np.nanmean(own))
    return dict(lists=len(use), classes=len(U), own=d, exchanged=float(z.mean()), sd=float(z.std()), p=float((np.sum(z >= d) + 1) / (draws + 1)))


def main():
    T, _ = scans()
    f = CACHE / "structures.npz"
    if not f.exists():
        with ProcessPoolExecutor(3) as ex:
            np.savez_compressed(f, **stack(list(ex.map(real_one, zip(T.spectrum, T.set), chunksize=4))))
    Q = dict(np.load(f))
    out = dict(lists=len(T), pairs=len(T) * (len(T) - 1) // 2, real=summary(Q, T))
    for kind in ("cox", "clusters"):
        N = [summary(dict(np.load(p)), T) for p in sorted(CACHE.glob(f"null_{kind}_*.npz"))]
        if N:
            out[kind] = dict(catalogues=len(N), compare={t: {a: dict(real=v, null=float(np.mean([n[t][a] for n in N])), sd=float(np.std([n[t][a] for n in N])), p=(1 + sum(n[t][a] >= v for n in N)) / (1 + len(N))) for a, v in o.items()} for t, o in out["real"].items()})
    g = np.random.default_rng(5)
    C = pd.read_csv(PC / "closure.csv").set_index("spectrum")
    pair = np.array([jump_type(p) if isinstance(p, str) else "" for p in C.pair_HF.reindex(T.spectrum)])
    el, seq, q = T.element.to_numpy(str), T.electrons.astype(str).to_numpy(), T.charge.astype(str).to_numpy()
    K = {"same number of electrons": (seq, el), "same element": (el, q), "same charge": (q, el), "same type of leading pair": (pair, el), "same type of leading pair, other sequence": (pair, seq)}
    V = {"curve D(k)": Q["curve"][:, ::6], "scaled curve": np.where(OUT, Q["scaled"], np.nan), "harmonics": Q["harmonics"]}
    out["templates"] = {k: {v: templates(x, a, b, g) for v, x in V.items()} for k, (a, b) in K.items()}
    S = similarities(Q)
    F = T[["spectrum", "element", "Z", "charge", "electrons", "k"]].copy()
    for t, s in S.items():
        F[f"family, {t}"] = clusters(s, .5)
    F["leading pair"] = pair
    F.to_csv(PC / "families.csv", index=False, float_format="%.6g")
    u = np.triu_indices(len(T), 1)
    np.savez_compressed(PC / "pairs.npz", spectrum=T.spectrum.to_numpy(str), k=T.k.to_numpy(), **{a.replace(" ", "_"): np.round(np.nan_to_num(s[u], nan=-1.27) * 100).clip(-127, 127).astype(np.int8) for a, s in S.items()})
    (PC / "results" / "pairs.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1)[:9000])


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[:1] == ["envelopes"]:
        J = list(zip(*[scans()[0][c] for c in ("spectrum", "set")]))
        with ProcessPoolExecutor(int(a[1]) if len(a) > 1 else 3) as ex:
            print(len(list(ex.map(envelope_one, J, chunksize=4))))
    elif a[:1] == ["nulls"]:
        nulls(a[1], int(a[2]), int(a[3]), int(a[4]) if len(a) > 4 else 3)
    else:
        main()
