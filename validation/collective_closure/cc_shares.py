"""What makes k in every measured list (PROTOCOL.md, A2): python cc_shares.py [workers] -> shares.csv, pairs.csv.gz, results/shares.json

Replaces the first version in cc_law.py (kept there because that file was frozen for Part B): groups are pairs of configurations as in all earlier studies,
without the state of the core, and the strongest pair must be at least half a wave apart."""
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache

from cc_law import CC, DRAWS, FILTER, KG, NEAR, PC, RES, TOP, anatomy, group_sums, np, pd
from pc_lists import SL, lines, table
from pc_measure import Scan, kmin

sys.path.append(str(SL))


@lru_cache(None)
def full(c, electrons):
    """Configuration without the state of the core, inner shells completed where that is unambiguous; as in pc_groups.py"""
    from model import bare, complete, text
    if c in ("", "nan"):
        return ""
    q = complete(c, electrons)
    return text(q) if q else bare(c)


def groups_of(L, electrons):
    a, b = ([full(c, electrons) for c in L[x].astype(str).str.strip()] for x in ("conf_i", "conf_k"))
    q = np.array([" - ".join(sorted(p)) if all(p) else "unnamed" for p in zip(a, b)])
    return np.unique(q, return_inverse=True)


def one(job):
    name, group, electrons = job
    L = lines(name, group)[0]
    l = np.log(L.wavenumber_cm.to_numpy(float))
    names, g = groups_of(L, int(electrons))
    S, n = Scan(np.exp(l)), len(names)
    out = dict(spectrum=name, lines=len(l), groups=n, unnamed=float(np.mean(names[g] == "unnamed")), k=S.k, R=S.R)
    if n < 2:
        return out, []
    ok = KG >= kmin(S.R) - 1e-9
    K, F = KG[ok], FILTER[ok]
    A = group_sums(l, g, n, K)
    T, i = A.sum(0), int(np.argmin(np.abs(K - S.k)))
    q, share = anatomy(A[:, i])
    k0 = K[np.argmax(np.abs(T * F))]
    k1 = K[np.argmax(np.abs((T[None] - A[np.argsort(-share)[:40]]) * F), 1)]
    out |= q | dict(critical=int((np.abs(np.log(k1 / k0)) >= NEAR).sum()))
    mu = np.bincount(g, l, n) / np.bincount(g, minlength=n)
    m, ph = np.abs(A[:, i]), np.angle(A[:, i])
    a, b = np.triu_indices(n, 1)
    turns = S.k * np.abs(mu[a] - mu[b]) / (2 * np.pi)
    a, b, turns = a[turns > .5], b[turns > .5], turns[turns > .5]
    pairs = []
    if len(a):
        term = 2 * m[a] * m[b] * np.cos(ph[a] - ph[b]) / np.abs(T[i]) ** 2
        o = np.argsort(-term)[:TOP]
        w = np.round(turns)
        kn = S.k * w / turns
        pairs = [dict(spectrum=name, a=names[a[x]], b=names[b[x]], step=turns[x] * 2 * np.pi / S.k, winding=int(w[x]), k_pair=kn[x], share=term[x]) for x in o]
        out |= dict(pair_share=float(term[o[0]]), pair_hit=bool(abs(np.log(kn[o[0]] / S.k)) < NEAR), pairs_10=float(term[o].sum()), all_pairs=len(a))
    r = np.random.default_rng([41, int.from_bytes(name.encode(), "big") % 2 ** 61])
    B, N = A * np.exp(-1j * mu[:, None] * K[None]), []
    for _ in range(DRAWS):
        c = B * np.exp(1j * mu[r.permutation(n)][:, None] * K[None])
        x = int(np.argmax(np.abs(c.sum(0) * F)))
        q = anatomy(c[:, x])[0]
        N.append([q["coherence"], q["effective"], q["between"], q["top"], np.abs(c[:, x].sum() * F[x])])
    N, h = np.array(N), np.abs(T[i] * F[i])
    out |= {f"{c}_null": float(v) for c, v in zip(("coherence", "effective", "between", "top"), np.nanmean(N, 0))}
    return out | dict(height=float(h), height_null=float(N[:, 4].mean()), rank=float((np.sum(N[:, 4] >= h) + 1) / (DRAWS + 1))), pairs


def main(workers=4):
    T = table()
    T = T[T.scanned.astype(str) == "True"].sort_values("usable", ascending=False)
    with ProcessPoolExecutor(workers) as ex:
        q = list(ex.map(one, zip(T.spectrum, T.set, T.electrons)))
    D = T[["spectrum", "element", "Z", "charge", "electrons"]].merge(pd.DataFrame([a for a, _ in q]), on="spectrum").sort_values(["Z", "charge"])
    D.to_csv(CC / "shares.csv", index=False, float_format="%.5g")
    pd.DataFrame([p for _, b in q for p in b]).to_csv(CC / "pairs.csv.gz", index=False, float_format="%.5g", compression=dict(method="gzip", mtime=0))
    N = D[(D.groups >= 3) & (D.unnamed < .5) & D.pair_share.notna()]
    o = dict(lists=len(D), with_groups=len(N), lines=int(N.lines.sum()), median={c: float(N[c].median()) for c in ("groups", "effective", "effective_null", "coherence", "coherence_null", "between", "between_null", "top", "top_null", "half", "nine", "critical", "pair_share", "pairs_10")},
             pair_hit=float(N.pair_hit.astype(float).mean()), one_group_makes_half=float((N.half == 1).mean()), survives_any_group=float((N.critical == 0).mean()), higher_than_exchanged=float((N.height > N.height_null).mean()), rank_mean=float(N["rank"].mean()), rank_below_05=float((N["rank"] < .05).mean()))
    (RES / "shares.json").write_text(json.dumps(o, indent=1) + "\n")
    print(json.dumps(o, indent=1))
    print(D[D.spectrum.isin(["Fe_II", "Co_II", "Pt_II", "Th_II", "Fe_I"])][["spectrum", "groups", "effective", "between", "half", "nine", "critical", "pair_share", "pair_hit", "top", "rank"]].to_string())


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 4)
