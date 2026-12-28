"""The collective law: many groups together make the frequency (PROTOCOL.md, A1 to A3).

python cc_law.py shares [workers]   what makes k in every measured list -> shares.csv, pairs.csv.gz, results/shares.json
python cc_law.py steps [workers]    which property of the groups matters -> steps.csv, results/steps.json"""
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

CC = Path(__file__).resolve().parent
sys.path.insert(0, str(CC.parent / "physical_closure"))
from pc_lists import PC, lines, np, pd, table  # noqa: E402
from pc_measure import CACHE as OLD, KG, QBG, Scan, kmin  # noqa: E402

RES, NEAR, DRAWS, TOP = CC / "results", .03, 20, 10
FILTER = 1 - np.exp(-(KG * QBG) ** 2 / 2)


def group_sums(l, g, n, K):
    """S_a(k) of every group, shape (groups, k)"""
    out = np.zeros((n, len(K)), complex)
    for i in range(0, len(l), 4000):
        e = np.exp(1j * l[i:i + 4000, None] * K[None])
        np.add.at(out, g[i:i + 4000], e)
    return out / len(l)


def anatomy(A):
    """Numbers of A2 from the group sums at one k"""
    S, m = A.sum(), np.abs(A)
    share = (A * np.conj(S)).real / np.abs(S) ** 2
    o = np.argsort(-share)
    c = np.cumsum(share[o])
    return dict(coherence=np.abs(S) / m.sum(), effective=m.sum() ** 2 / (m ** 2).sum(), between=1 - (m ** 2).sum() / np.abs(S) ** 2, top=share[o[0]], half=int(np.argmax(c >= .5) + 1), nine=int(np.argmax(c >= .9) + 1)), share


def names_of(L):
    """Label of the group of every line: configurations without order; lines without configuration form one group"""
    a, b = (L[c].astype(str).str.strip().to_numpy(str) for c in ("conf_i", "conf_k"))
    q = np.array([" - ".join(sorted((x, y))) if x and y else "unnamed" for x, y in zip(a, b)])
    names, g = np.unique(q, return_inverse=True)
    return names, g


def shares_one(job):
    name, group = job
    L = lines(name, group)[0]
    l = np.log(L.wavenumber_cm.to_numpy(float))
    names, g = names_of(L)
    S = Scan(np.exp(l))
    n = len(names)
    out = dict(spectrum=name, lines=len(l), groups=n, unnamed=float(np.mean(names[g] == "unnamed")), k=S.k, R=S.R)
    if n < 2:
        return out, []
    ok = KG >= kmin(S.R) - 1e-9
    K, F = KG[ok], FILTER[ok]
    A = group_sums(l, g, n, K)
    i = int(np.argmin(np.abs(K - S.k)))
    out["k_sum"] = float(K[np.argmax(np.abs(A.sum(0) * F))])
    q, share = anatomy(A[:, i])
    out |= q
    # without one group: does the highest peak stay?
    T = A.sum(0)
    j = np.argsort(-share)[:40]
    k1 = K[np.argmax(np.abs((T[None] - A[j]) * F), 1)]
    out["critical"] = int((np.abs(np.log(k1 / out["k_sum"])) >= NEAR).sum())
    # strongest pairs at the peak
    mu = np.bincount(g, l, n) / np.bincount(g, minlength=n)
    m, ph = np.abs(A[:, i]), np.angle(A[:, i])
    a, b = np.triu_indices(n, 1)
    term = 2 * m[a] * m[b] * np.cos(ph[a] - ph[b]) / np.abs(T[i]) ** 2
    o = np.argsort(-term)[:TOP]
    d = np.abs(mu[a] - mu[b])
    turns = S.k * d / (2 * np.pi)
    w = np.maximum(np.round(turns), 1)
    with np.errstate(all="ignore"):
        kn = 2 * np.pi * w / d
    pairs = [dict(spectrum=name, a=names[a[x]], b=names[b[x]], step=d[x], winding=int(w[x]), k_pair=kn[x], share=term[x]) for x in o]
    out |= dict(pair_share=float(term[o[0]]), pair_hit=bool(abs(np.log(kn[o[0]] / S.k)) < NEAR and turns[o[0]] > .5), pairs_10=float(term[o].sum()), all_pairs=int(len(a)))
    # the same groups with their centres exchanged
    r = np.random.default_rng([41, int.from_bytes(name.encode(), "big") % 2 ** 61])
    N = []
    B = A * np.exp(-1j * mu[:, None] * K[None])
    for _ in range(DRAWS):
        C = B * np.exp(1j * mu[r.permutation(n)][:, None] * K[None])
        x = int(np.argmax(np.abs(C.sum(0) * F)))
        q = anatomy(C[:, x])[0]
        N.append([q["coherence"], q["effective"], q["between"], q["top"], np.abs(C[:, x].sum() * F[x])])
    N = np.array(N)
    out |= {f"{c}_null": float(v) for c, v in zip(("coherence", "effective", "between", "top"), np.nanmean(N, 0))}
    out["height"], out["height_null"], out["rank"] = float(np.abs(T[i] * F[i])), float(N[:, 4].mean()), float((np.sum(N[:, 4] >= np.abs(T[i] * F[i])) + 1) / (DRAWS + 1))
    return out, pairs


def shares(workers):
    T = table()
    T = T[T.scanned.astype(str) == "True"].sort_values("usable", ascending=False)
    with ProcessPoolExecutor(workers) as ex:
        q = list(ex.map(shares_one, zip(T.spectrum, T.set)))
    D = T[["spectrum", "element", "Z", "charge", "electrons"]].merge(pd.DataFrame([a for a, _ in q]), on="spectrum").sort_values(["Z", "charge"])
    D.to_csv(CC / "shares.csv", index=False, float_format="%.5g")
    pd.DataFrame([p for _, b in q for p in b]).to_csv(CC / "pairs.csv.gz", index=False, float_format="%.5g", compression=dict(method="gzip", mtime=0))
    N = D[(D.groups >= 3) & (D.unnamed < .5)]
    med = lambda c: float(N[c].median())
    o = dict(lists=len(D), with_groups=len(N), lines=int(N.lines.sum()), median={c: med(c) for c in ("groups", "effective", "effective_null", "coherence", "coherence_null", "between", "between_null", "top", "top_null", "half", "nine", "critical", "pair_share", "pairs_10")},
             pair_hit=float(N.pair_hit.mean()), one_group_makes_half=float((N.half == 1).mean()), survives_any_group=float((N.critical == 0).mean()), higher_than_exchanged=float((N.height > N.height_null).mean()), rank_mean=float(N["rank"].mean()), rank_below_05=float((N["rank"] < .05).mean()))
    (RES / "shares.json").write_text(json.dumps(o, indent=1) + "\n")
    print(json.dumps(o, indent=1))


# ------------------------------------------------------------------ which property of the groups matters
def split(l, g, parts):
    """Centres, widths and sizes when every group is cut into equal parts in order of energy"""
    m, s, w = [], [], []
    for a in np.unique(g):
        v = np.sort(l[g == a])
        for q in np.array_split(v, min(parts, len(v))):
            m.append(q.mean())
            s.append(q.std())
            w.append(len(q))
    return np.array(m), np.array(s), np.array(w, float)


def closed(m, s, w):
    a = np.zeros(len(KG), complex)
    for i in range(0, len(m), 2000):
        j = slice(i, i + 2000)
        a += (w[j, None] * np.exp(1j * KG[None] * m[j, None] - (KG[None] * s[j, None]) ** 2 / 2)).sum(0)
    return (np.abs(a) / w.sum() * FILTER) ** 2


STEPS = ("centres", "centres and widths", "2 parts", "4 parts", "8 parts", "all lines")


def steps_one(job):
    name, k, R = job
    f = OLD / f"hf_{name}.npz"
    if not f.exists():
        return None
    z = np.load(f)
    x, g = z["x"], np.unique(z["group"], return_inverse=True)[1]
    l = np.log(x)
    if len(np.unique(g)) < 2 or len(l) < 20:
        return None
    ok = KG >= kmin(R) - 1e-9
    m, s, w = split(l, g, 1)
    C = [closed(m, 0 * s, w), closed(m, s, w)] + [closed(*split(l, g, p)) for p in (2, 4, 8)] + [(np.abs(group_sums(l, 0 * g, 1, KG)[0]) * FILTER) ** 2]
    C = [np.where(ok, c, np.nan) for c in C]
    D = np.load(OLD / f"{name}.npz")["curve"]
    a = ok & np.isfinite(D)
    r = lambda p, q: float(np.corrcoef(np.sqrt(np.maximum(p[a], 0)), np.sqrt(np.maximum(q[a], 0)))[0, 1])
    out = dict(spectrum=name, k=k, groups=len(m), lines=len(l))
    for t, c in zip(STEPS, C):
        out |= {f"k {t}": float(KG[np.nanargmax(c)]), f"full {t}": r(c, C[-1]), f"seen {t}": r(c, D)}
    return out


def steps(workers):
    S = pd.read_csv(PC / "spectra.csv")
    with ProcessPoolExecutor(workers) as ex:
        T = pd.DataFrame([q for q in ex.map(steps_one, zip(S.spectrum, S.k, S.length), chunksize=4) if q])
    T.to_csv(CC / "steps.csv", index=False, float_format="%.5g")
    hit = lambda a, b: float((np.abs(np.log(a / b)) < NEAR).mean())
    o = dict(lists=len(T), steps={t: dict(same_k_as_all_lines=hit(T[f"k {t}"], T["k all lines"]), k_of_the_measured_list=hit(T[f"k {t}"], T.k), curve_as_all_lines=float(T[f"full {t}"].mean()), curve_of_the_measured_list=float(T[f"seen {t}"].mean())) for t in STEPS})
    (RES / "steps.json").write_text(json.dumps(o, indent=1) + "\n")
    for t, v in o["steps"].items():
        print(f"{t:22s}", {a: round(b, 3) for a, b in v.items()})
    print(len(T))


if __name__ == "__main__":
    RES.mkdir(exist_ok=True)
    a = sys.argv[1:]
    {"shares": shares, "steps": steps}[a[0]](int(a[1]) if len(a) > 1 else 4)
