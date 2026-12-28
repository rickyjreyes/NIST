"""Whole curves: does the theory of a spectrum match that spectrum better than others? python agreement.py. Writes agreement.json, agreement.csv."""
import json

from candidates import SL, np, pd, table


def matrix(A, B, sub=6):
    """Correlation of every observed curve with every theoretical one, on the k both have."""
    a, b = np.asarray(A)[:, ::sub].astype(float), np.asarray(B)[:, ::sub].astype(float)
    u, v = np.isfinite(a), np.isfinite(b)
    a, b = np.where(u, a, 0), np.where(v, b, 0)
    u, v = u.astype(float), v.astype(float)
    n = u @ v.T
    sa, sb, sab = a @ v.T, u @ b.T, a @ b.T
    va, vb = (a * a) @ v.T - sa ** 2 / n, u @ (b * b).T - sb ** 2 / n
    return (sab - sa * sb / n) / np.sqrt(np.maximum(va * vb, 1e-300))


def test(M, g, n=20000):
    d, m = np.diag(M), len(M)
    z = np.array([M[np.arange(m), g.permutation(m)].mean() for _ in range(n)])
    r = (M > d[:, None]).sum(1) + 1
    return dict(spectra=m, mean=float(d.mean()), shuffled=float(z.mean()), sd=float(z.std()), z=float((d.mean() - z.mean()) / z.std()), p=float((np.sum(z >= d.mean()) + 1) / (n + 1)), own_is_best=float((r == 1).mean()), median_rank=float(np.median(r)))


def main():
    g = np.random.default_rng(20261224)
    T = table().set_index("spectrum")
    Q = {}
    for n in T.index:
        f = SL / "match" / f"{n}.npz"
        if f.exists():
            z = np.load(f)
            if "labels" in z and float(z["share"]) >= .5:
                Q[n] = {k: z[k] for k in z.files}
    out, names = {}, list(Q)
    for tag in ("labels", "total"):
        nn = [n for n in names if tag in Q[n]]
        for o in ("obs", "twin0", "twin1"):
            M = matrix([Q[n][o] for n in nn], [Q[n][tag] for n in nn])
            out[f"{o} vs {tag}"] = test(M, g)
            if (o, tag) == ("obs", "labels"):
                d, other = np.diag(M), (M.sum(1) - np.diag(M)) / (len(M) - 1)
    C = pd.DataFrame(dict(spectrum=names, match=d, others=other, k=[float(Q[n]["k"]) for n in names], k_theory=[float(Q[n]["k_labels"]) for n in names], charge=T.charge[names].to_numpy(), Z=T.Z[names].to_numpy(), lines=T.lines[names].to_numpy(), stable=T.stable[names].to_numpy(), holdout=T.p_holdout[names].to_numpy()))
    C.to_csv(SL / "agreement.csv", index=False, float_format="%.4g")
    c = pd.cut(C.charge, [-1, 0, 1, 2, 3, 5, 8, 40], labels=["0", "1", "2", "3", "4-5", "6-8", "9+"])
    out["by_charge"] = [dict(charge=str(k), spectra=len(v), match=float(v.match.mean()), others=float(v.others.mean())) for k, v in C.groupby(c, observed=True)]
    r = np.abs(np.log(C.k / C.k_theory)).to_numpy()
    sh = np.array([np.abs(np.log(C.k.to_numpy() / g.permutation(C.k_theory.to_numpy()))) for _ in range(20000)])
    out["best_k"] = {f"within_{int(100 * t)}pct": dict(share=float((r < t).mean()), shuffled=float((sh < t).mean()), p=float((np.sum((sh < t).mean(1) >= (r < t).mean()) + 1) / 20001), stable=float((r < t)[C.stable].mean())) for t in (.03, .1)}
    (SL / "agreement.json").write_text(json.dumps(out, indent=1) + "\n")
    for k, v in out.items():
        print(k, v if k != "by_charge" else "".join(f"\n   {q}" for q in v))
    print(C.sort_values("match", ascending=False).head(12).round(2).to_string())


if __name__ == "__main__":
    main()
