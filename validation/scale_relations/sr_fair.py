"""Fair version of A5, added after the result: python sr_fair.py [workers] -> fair.csv, results/fair.json

A5 compared the moved curve (measured group shapes of the neighbour i, calculated changes) with a complete calculation of j. Here both have the same shapes and line numbers, those of i.
moved:  centres = measured centre of i + calculated change i -> j
direct: centres = calculated centre of j"""
import json
import sys
from concurrent.futures import ProcessPoolExecutor

import sr_atoms as A
from sr_atoms import NEAR, PC, RES, SR, V, match, np, pd


def one(job):
    i, j, a, b, ha, hb = job
    a, b = A.common(a, b)
    (la, ga), (lb, gb) = A.lines(a), A.lines(b)
    both = sorted(set(ga) & set(gb) & set(ha) & set(hb))
    u, v = np.isin(ga, both), np.isin(gb, both)
    la, ga, lb = la[u], ga[u], lb[v]
    q = np.searchsorted(both, ga)
    mi = np.bincount(q, la) / np.bincount(q)
    ti, tj = (np.array([h[g] for g in both]) for h in (ha, hb))
    D = V.scan(np.exp(lb))
    out = dict(source=i, target=j, k=D.k)
    for n, c in (("moved", tj - ti), ("direct", tj - mi)):
        S = V.scan(np.exp(la + c[q]))
        out |= {f"match_{n}": match(S.curve().astype(float), D.curve().astype(float)) if S else np.nan, f"k_{n}": S.k if S else np.nan}
    return out


def main(workers=4):
    P, L, G = pd.read_csv(SR / "pairs.csv"), A.levels(), pd.read_csv(PC / "groups.csv.gz")
    H = {n: A.centres(n, a, None) for n, a in G.groupby("spectrum")}
    with ProcessPoolExecutor(workers) as ex:
        D = pd.DataFrame(ex.map(one, [(a, b, L[a], L[b], H[a], H[b]) for a, b in zip(P.source, P.target)], chunksize=4))
    D.insert(2, "electrons", P.electrons)
    D.to_csv(SR / "fair.csv", index=False, float_format="%.6g")
    D, r = D.dropna(), np.random.default_rng(29)
    near = lambda c: (np.abs(np.log(D[c] / D.k)) < NEAR).to_numpy(float)
    o = dict(pairs=len(D), match_moved=float(D.match_moved.mean()), match_direct=float(D.match_direct.mean()), curve=A.flips((D.match_moved - D.match_direct).to_numpy(), D.electrons.to_numpy(), r),
             k_moved=float(near("k_moved").mean()), k_direct=float(near("k_direct").mean()), k=A.flips(near("k_moved") - near("k_direct"), D.electrons.to_numpy(), r))
    (RES / "fair.json").write_text(json.dumps(o, indent=1) + "\n")
    print(json.dumps(o, indent=1))


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 4)
