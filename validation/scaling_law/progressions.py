"""Does k move in order along an element or along an isoelectronic sequence? python progressions.py. Writes progressions.csv, progressions.json.

Every chain of at least 3 neighbouring survey spectra (gaps of one step allowed). Statistics over all chains:
  step      mean |change of ln k| between neighbours; small means smooth
  trend     mean Spearman correlation with charge (or Z); sign shows a common direction
  strength  mean |Spearman|
  ordered   number of chains of 4 or more that rise or fall at every step
  run       longest unbroken rise or fall anywhere in any chain (this is the test of a single striking chain such as platinum)
against 20,000 shuffles of k inside every chain. The same for the wave-free twins and for conventional theory.
"""
import json

from candidates import FS, SL, np, pd, table
from scipy.stats import rankdata


def chains(T, key, near):
    out = {}
    for v, q in T.sort_values(near).groupby(key):
        z = q[near].to_numpy()
        for part in np.split(np.arange(len(q)), np.flatnonzero(np.diff(z) > 2) + 1):
            if len(part) >= 3:
                out[f"{v}/{z[part[0]]}"] = q.index[part].to_numpy()
    return out


def rho(a):
    a = np.atleast_2d(a)
    r = a.argsort(1, kind="stable").argsort(1) - (a.shape[1] - 1) / 2
    x = np.arange(a.shape[-1]) - (a.shape[-1] - 1) / 2
    return r @ x / np.sqrt((x @ x) * np.maximum((r * r).sum(1), 1e-12))


def stats(k, C, g, n=20000):
    obs, z = np.zeros(4), np.zeros((n, 4))
    size = np.array([len(c) for c in C.values()])
    for c in C.values():
        y = np.log(k[c])
        P = np.vstack([y[None], g.permuted(np.repeat(y[None], n, 0), axis=1)])
        d = np.diff(P, axis=1)
        s = rho(P)
        q = np.column_stack([np.abs(d).sum(1), s, np.abs(s), ((d > 0).all(1) | (d < 0).all(1)) * (len(c) >= 4)])
        obs += q[0]
        z += q[1:]
    f = np.array([(size - 1).sum(), len(C), len(C), 1])
    lo = (np.sum(z[:, 0] <= obs[0] + 1e-9) + 1) / (n + 1)
    hi = [(np.sum(z[:, i] >= obs[i] - 1e-9) + 1) / (n + 1) for i in (2, 3)]
    two = (np.sum(np.abs(z[:, 1]) >= abs(obs[1]) - 1e-9) + 1) / (n + 1)
    m = z.mean(0) / f
    return dict(chains=len(C), spectra=int(size.sum()), step=obs[0] / f[0], step_shuffled=m[0], p_step=lo, trend=obs[1] / f[1], p_trend=two, strength=obs[2] / f[2], strength_shuffled=m[2], p_strength=hi[0], ordered=int(obs[3]), ordered_shuffled=m[3], p_ordered=hi[1], eligible_ordered=int((size >= 4).sum()))


def longest(P):
    """Members of the longest unbroken rise or fall in every row."""
    s, best, now = np.sign(np.diff(P, axis=1)), np.zeros(len(P), int), np.zeros(len(P), int)
    for j in range(s.shape[1]):
        now = np.where((j > 0) & (s[:, j] == s[:, j - 1]), now + 1, 1) if j else np.ones(len(P), int)
        best = np.maximum(best, now)
    return best + 1


def run(k, C, g, n=100000):
    o, z = {}, np.zeros(n, int)
    for name, c in C.items():
        y = np.log(k[c])
        o[name] = int(longest(y[None])[0])
        z = np.maximum(z, longest(g.permuted(np.repeat(y[None], n, 0), axis=1)))
    m = max(o.values())
    return dict(members=m, chains=[c for c in o if o[c] == m], p=float((np.sum(z >= m) + 1) / (n + 1)))


def main():
    g = np.random.default_rng(20261224)
    T = table()
    tw = {n: json.loads((FS / "twins" / f"{n}.json").read_text())["twins"] for n in T.spectrum}
    kt = np.array([float(np.load(SL / "match" / f"{n}.npz").get("k_labels", np.nan)) if (SL / "match" / f"{n}.npz").exists() else np.nan for n in T.spectrum])
    out, rows = {}, []
    for tag, key, near in (("element", "Z", "charge"), ("isoelectronic", "electrons", "Z")):
        C = chains(T, key, near)
        out[tag] = dict(observed=stats(T.k.to_numpy(), C, g), twin0=stats(np.array([tw[n][0]["k"] for n in T.spectrum]), C, g), twin1=stats(np.array([tw[n][1]["k"] for n in T.spectrum]), C, g))
        ok = {c: i[np.isfinite(kt[i])] for c, i in C.items()}
        ok = {c: i for c, i in ok.items() if len(i) >= 3}
        out[tag]["theory"] = stats(kt, ok, g)
        out[tag]["observed, spectra with theory"] = stats(T.k.to_numpy(), ok, g)
        out[tag]["longest run"] = dict(observed=run(T.k.to_numpy(), C, g), twin0=run(np.array([tw[n][0]["k"] for n in T.spectrum]), C, g), twin1=run(np.array([tw[n][1]["k"] for n in T.spectrum]), C, g), theory=run(kt, ok, g))
        # do neighbours change as theory says?
        p = np.array([(np.log(T.k[b] / T.k[a]), np.log(kt[b] / kt[a])) for i in ok.values() for a, b in zip(i[:-1], i[1:])])
        r = lambda a, b: float(np.corrcoef(rankdata(a), rankdata(b))[0, 1])
        z = np.array([r(p[:, 0], g.permutation(p[:, 1])) for _ in range(5000)])
        out[tag]["steps"] = dict(pairs=len(p), same_sign=float((p[:, 0] * p[:, 1] > 0).mean()), spearman=r(p[:, 0], p[:, 1]), p=float((np.sum(z >= r(p[:, 0], p[:, 1])) + 1) / 5001))
        for c, i in C.items():
            y = T.loc[i]
            rows.append(dict(kind=tag, chain=c, spectra=" ".join(y.spectrum), k=" ".join(f"{v:.1f}" for v in y.k), k_theory=" ".join("-" if np.isnan(v) else f"{v:.1f}" for v in kt[i]), stable=int(y.stable.sum()), n=len(i), spearman=float(rho(np.log(y.k.to_numpy()))[0]), ordered=bool((np.diff(y.k) > 0).all() or (np.diff(y.k) < 0).all())))
    pd.DataFrame(rows).to_csv(SL / "progressions.csv", index=False, float_format="%.4g")
    (SL / "progressions.json").write_text(json.dumps(out, indent=1, default=float) + "\n")
    for t in out:
        for s, v in out[t].items():
            print(t, s, v if s == "longest run" else {a: round(float(b), 4) for a, b in v.items()})
    Q = pd.DataFrame(rows)
    print(Q[Q.ordered & (Q.n >= 4)].to_string())


if __name__ == "__main__":
    main()
