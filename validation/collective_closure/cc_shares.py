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
    q = complete(bare(c), electrons)
    return text(q) if q else bare(c)


def groups_of(L, electrons):
    a, b = ([full(c, electrons) for c in L[x].astype(str).str.strip()] for x in ("conf_i", "conf_k"))
    q = np.array([" - ".join(sorted(p)) if all(p) else "unnamed" for p in zip(a, b)])
    return np.unique(q, return_inverse=True)


def pairs_at(A, mu, k, count):
    """The strongest pairs of groups at k: indices, turns between them, share of the power, k of the pair alone (2 pi n / ln q)"""
    m, ph = np.abs(A), np.angle(A)
    a, b = np.triu_indices(len(A), 1)
    t = k * np.abs(mu[a] - mu[b]) / (2 * np.pi)
    a, b, t = a[t > .5], b[t > .5], t[t > .5]
    term = 2 * m[a] * m[b] * np.cos(ph[a] - ph[b]) / np.abs(A.sum()) ** 2
    o = np.argsort(-term)[:count]
    w = np.round(t[o])
    return a[o], b[o], t[o], w, term[o], k * w / t[o], len(a)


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
    a, b, turns, w, term, kn, count = pairs_at(A[:, i], mu, S.k, TOP)
    pairs = [dict(spectrum=name, a=names[a[x]], b=names[b[x]], step=turns[x] * 2 * np.pi / S.k, winding=int(w[x]), k_pair=kn[x], share=term[x]) for x in range(len(a))]
    if pairs:
        out |= dict(pair_share=float(term[0]), pair_hit=bool(abs(np.log(kn[0] / S.k)) < NEAR), pairs_10=float(term.sum()), all_pairs=count)
    r = np.random.default_rng([41, int.from_bytes(name.encode(), "big") % 2 ** 61])
    B, N, H = A * np.exp(-1j * mu[:, None] * K[None]), [], []
    for _ in range(DRAWS):
        m = mu[r.permutation(n)]
        c = B * np.exp(1j * m[:, None] * K[None])
        x = int(np.argmax(np.abs(c.sum(0) * F)))
        q = anatomy(c[:, x])[0]
        p = pairs_at(c[:, x], m, K[x], 1)
        H += [abs(np.log(p[5][0] / K[x])) < NEAR] if len(p[5]) else []
        N.append([q["coherence"], q["effective"], q["between"], q["top"], np.abs(c[:, x].sum() * F[x])])
    # for the comparison the measured list is read the same way as its exchanged versions: at the highest value of |S|, not at the k of the likelihood scan
    N, j = np.array(N), int(np.argmax(np.abs(T * F)))
    h, p = np.abs(T[j] * F[j]), pairs_at(A[:, j], mu, K[j], 1)
    out |= {f"{c}_same": float(anatomy(A[:, j])[0][c]) for c in ("coherence", "effective", "between", "top")} | dict(pair_hit_same=float(abs(np.log(p[5][0] / K[j])) < NEAR) if len(p[5]) else np.nan)
    out |= {f"{c}_null": float(v) for c, v in zip(("coherence", "effective", "between", "top"), np.nanmean(N, 0))}
    return out | dict(pair_hit_null=float(np.mean(H)) if H else np.nan, height=float(h), height_null=float(N[:, 4].mean()), rank=float((np.sum(N[:, 4] >= h) + 1) / (DRAWS + 1))), pairs


def main(workers=4):
    T = table()
    T = T[T.scanned.astype(str) == "True"].sort_values("usable", ascending=False)
    with ProcessPoolExecutor(workers) as ex:
        q = list(ex.map(one, zip(T.spectrum, T.set, T.electrons)))
    D = T[["spectrum", "element", "Z", "charge", "electrons"]].merge(pd.DataFrame([a for a, _ in q]), on="spectrum").sort_values(["Z", "charge"])
    D.to_csv(CC / "shares.csv", index=False, float_format="%.5g")
    pd.DataFrame([p for _, b in q for p in b]).to_csv(CC / "pairs.csv.gz", index=False, float_format="%.5g", compression=dict(method="gzip", mtime=0))
    N = D[(D.groups >= 3) & (D.unnamed < .5) & D.pair_share.notna()]
    o = dict(lists=len(D), with_groups=len(N), lines=int(N.lines.sum()), median={c: float(N[c].median()) for c in ("groups", "effective", "effective_null", "effective_same", "coherence", "coherence_same", "coherence_null", "between", "between_same", "between_null", "top", "top_same", "top_null", "half", "nine", "critical", "pair_share", "pairs_10")},
             pair_hit=float(N.pair_hit.astype(float).mean()), pair_hit_same=float(N.pair_hit_same.mean()), pair_hit_null=float(N.pair_hit_null.mean()), one_group_makes_half=float((N.half == 1).mean()), survives_any_group=float((N.critical == 0).mean()), higher_than_exchanged=float((N.height > N.height_null).mean()), rank_mean=float(N["rank"].mean()), rank_below_05=float((N["rank"] < .05).mean()), with_8_groups={k: float(v) for k, v in dict(lists=(N.groups >= 8).sum(), rank_mean=N["rank"][N.groups >= 8].mean(), pair_hit_same=N.pair_hit_same[N.groups >= 8].mean(), pair_hit_null=N.pair_hit_null[N.groups >= 8].mean()).items()})
    (RES / "shares.json").write_text(json.dumps(o, indent=1) + "\n")
    print(json.dumps(o, indent=1))
    print(D[D.spectrum.isin(["Fe_II", "Co_II", "Pt_II", "Th_II", "Fe_I"])][["spectrum", "groups", "effective", "between", "half", "nine", "critical", "pair_share", "pair_hit", "top", "rank"]].to_string())


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 4)
