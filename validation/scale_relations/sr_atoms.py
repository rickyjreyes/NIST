"""Part A: ions with the same number of electrons (PROTOCOL.md): python sr_atoms.py pairs [workers] | (nothing) -> pairs.csv, curves.npz, results/atoms.json"""
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

SR = Path(__file__).resolve().parent
sys.path[:0] = [str(SR.parent / "collective_closure"), str(SR.parent / "physical_closure")]
import cc_blind as C  # noqa: E402
import pc_blind as B  # noqa: E402
import pc_levels as V  # noqa: E402
from cc_law import KG, NEAR, PC, np, pd  # noqa: E402
from cc_loops import match  # noqa: E402
from pc_lists import table  # noqa: E402

RES, DRAWS, FAR = SR / "results", 20000, 8
STRETCH = np.exp(np.linspace(np.log(.75), np.log(1 / .75), 231))


def levels():
    """conf, J2, e of all ions opened so far"""
    T = table()
    T = T[T.scanned.astype(str) == "True"]
    out = {}
    for n, g in zip(T.spectrum, T.set):
        try:
            out[n] = V.from_lines(n, g)
        except (KeyError, AssertionError, ValueError):
            pass
    keep = B.RAW
    for raw in (PC / "levels" / "raw", C.RAW):
        B.RAW = raw
        for f in sorted(raw.glob("*.tsv.gz")):
            n = f.name[:-len(".tsv.gz")]
            if n not in out:
                out[n] = B.levels(n, True)
    B.RAW = keep
    return {n: L.sort_values("e", kind="stable") for n, L in out.items() if len(L)}


def common(a, b):
    """Both level tables with the same configurations and, for each configuration and J, the same number of lowest levels"""
    n = pd.concat([a.groupby(["conf", "J2"]).size(), b.groupby(["conf", "J2"]).size()], axis=1).dropna().min(1)
    cut = lambda L: L[L.groupby(["conf", "J2"]).cumcount() < [n.get(q, 0) for q in zip(L.conf, L.J2)]].reset_index(drop=True)
    return cut(a), cut(b)


def lines(L):
    """ln energy and the pair of configurations (in alphabetical order) of the visible lines"""
    x, g, names = V.observed(L)
    if not len(x):
        return np.array([]), np.array([])
    ok = V.visible(x, g)
    names = np.array(["|".join(sorted(v.split(">"))) for v in names])
    return np.log(x[ok]), names[g[ok]]


def centres(n, a, L):
    """Hartree-Fock centres of the groups"""
    return {"|".join(sorted(k.split(">"))): v for k, v in zip(a.array, a["ln HF"]) if np.isfinite(v)}


def scale(w, m, t):
    """s = k_j / k_i that keeps the winding numbers: m centres of i, t centres of j"""
    m, t = m - (w * m).sum() / w.sum(), t - (w * t).sum() / w.sum()
    return float((w * m * t).sum() / (w * t * t).sum())


def stretch(a, b):
    """s*: D_b(k) ~ D_a(k / s)"""
    v = []
    for s in STRETCH:
        c = np.interp(KG / s, KG, np.nan_to_num(a), left=np.nan, right=np.nan)
        c[KG / s < KG[np.isfinite(a)][0]] = np.nan
        v.append(match(c, b))
    i = int(np.nanargmax(v))
    return float(STRETCH[i]), float(v[i])


def one(job):
    i, j, a, b, ha, hb, full = job
    a, b = common(a, b)
    (la, ga), (lb, gb) = lines(a), lines(b)
    both = sorted(set(ga) & set(gb) & set(ha) & set(hb)) if len(la) and len(lb) else []
    if len(both) < 2:
        return None
    A, D = np.isin(ga, both), np.isin(gb, both)
    la, ga, lb, gb = la[A], ga[A], lb[D], gb[D]
    if min(len(la), len(lb)) < 20 or min(np.ptp(la), np.ptp(lb)) < .3:
        return None
    if not full:
        return i, j
    Si, Sj = V.scan(np.exp(la)), V.scan(np.exp(lb))
    if Si is None or Sj is None:
        return None
    w = np.array([(ga == g).sum() for g in both], float)
    mi, mj = (np.array([l[q == g].mean() for g in both]) for l, q in ((la, ga), (lb, gb)))
    ti, tj = (np.array([h[g] for g in both]) for h in (ha, hb))
    k = {g: n for n, g in enumerate(both)}
    q = np.array([k[g] for g in ga])
    S1, S2 = V.scan(np.exp(la + (tj - ti)[q])), V.scan(np.exp(la + (mj - mi)[q]))
    # direct calculation of j: calculated centres, the measured shape of a group is not known, so the shape of the neighbour is not used either: Hartree-Fock lines
    f = B.PC / "cache" / f"hf_{j}.npz"
    H = None
    if f.exists():
        z = np.load(f)
        g = np.array(["|".join(sorted(v.split(">"))) for v in np.unique(z["group"])])[np.unique(z["group"], return_inverse=True)[1]]
        x = z["x"][np.isin(g, both)]
        H = V.scan(x) if len(x) >= 20 else None
    Dj = Sj.curve().astype(float)
    m = lambda S: match(S.curve().astype(float), Dj) if S is not None else np.nan
    s, best = stretch(Si.curve().astype(float), Dj)
    P = lambda c, kk: kk * np.abs(c[:, None] - c[None]) / (2 * np.pi)
    o = np.argsort(-w)[:6]
    row = dict(source=i, target=j, groups=len(both), lines=len(lb), dilation=float(np.exp((w * (mj - mi)).sum() / w.sum())), change=float(np.sqrt((w * ((tj - ti) - (w * (tj - ti)).sum() / w.sum()) ** 2).sum() / w.sum())),
               s_calculated=scale(w, ti, tj), s_measured=scale(w, mi, mj), s_curve=s, match_stretched=best, k_source=Si.k, k_target=Sj.k, k_transport=S1.k if S1 else np.nan, k_transport_measured=S2.k if S2 else np.nan, k_direct=H.k if H else np.nan,
               match_copy=m(Si), match_transport=m(S1), match_transport_measured=m(S2), match_direct=m(H), winding_change=float(np.median(np.abs(P(mj[o], Sj.k) - P(mi[o], Si.k))[np.triu_indices(len(o), 1)])))
    return row, np.array([Si.curve(), Sj.curve(), S1.curve() if S1 else np.full(len(KG), np.nan)], np.float32)


def pairs(workers=4):
    L, G = levels(), pd.read_csv(PC / "groups.csv.gz")
    H = {n: centres(n, a, None) for n, a in G.groupby("spectrum")}
    from model import ion
    E = pd.DataFrame([(n, *ion(n)) for n in L if n in H and _known(n)], columns=["n", "Z", "e"])
    jobs = []
    for e, d in E.groupby("e"):
        d = d.sort_values("Z")
        for n, Z in zip(d.n, d.Z):
            for m in d[(d.Z < Z) & (d.Z >= Z - FAR)].sort_values("Z", ascending=False).n:
                if one((m, n, L[m], L[n], H[m], H[n], False)):
                    jobs.append((m, n, L[m], L[n], H[m], H[n], True))
                    break
    print(len(L), "ions with levels,", len(E), "with calculated centres,", len(jobs), "pairs", flush=True)
    with ProcessPoolExecutor(workers) as ex:
        q = [r for r in ex.map(one, jobs, chunksize=4) if r]
    D = pd.DataFrame([r for r, _ in q])
    D.insert(2, "electrons", [ion(n)[1] for n in D.target])
    D.to_csv(SR / "pairs.csv", index=False, float_format="%.6g")
    np.savez_compressed(SR / "curves.npz", curves=np.array([c for _, c in q]), pair=[f"{a}>{b}" for a, b in zip(D.source, D.target)])
    print(len(D), "pairs,", D.electrons.nunique(), "sequences")


def _known(n):
    from model import ion
    try:
        ion(n)
        return True
    except KeyError:
        return False


def corr(a, b):
    return float(np.corrcoef(a, b)[0, 1])


def flips(v, seq, r):
    """Mean of paired differences, signs flipped together within a sequence"""
    s = np.array([v[seq == u].sum() for u in np.unique(seq)])
    z = (r.choice([-1, 1], (DRAWS, len(s))) * s).sum(1)
    b = np.unique(seq)
    boot = [np.concatenate([v[seq == u] for u in r.choice(b, len(b))]).mean() for _ in range(2000)]
    return dict(value=float(v.mean()), low=float(np.quantile(boot, .025)), high=float(np.quantile(boot, .975)), p=float((np.sum(z >= s.sum() - 1e-12) + 1) / (DRAWS + 1)))


def relation(D, col, r):
    """ln s* against the predicted ln s: correlation, exchange between sequences, slope with resampled sequences"""
    x, y, seq = np.log(D[col].to_numpy()), np.log(D.s_curve.to_numpy()), D.electrons.to_numpy()
    c, z = corr(x, y), np.empty(DRAWS)
    for t in range(DRAWS):  # predictions change places between pairs of different sequences: blocks are put in random order and shifted
        o = np.concatenate([np.flatnonzero(seq == u) for u in r.permutation(np.unique(seq))])
        z[t] = corr(np.roll(x[o], r.integers(1, len(o))), y)
    u = np.unique(seq)
    slope = lambda i: float((x[i] * y[i]).sum() / (x[i] ** 2).sum())
    b = [slope(np.concatenate([np.flatnonzero(seq == v) for v in r.choice(u, len(u))])) for _ in range(4000)]
    e, f = np.abs(y - x), np.abs(y)
    return dict(correlation=c, chance_sd=float(z.std()), p=float((np.sum(z >= c) + 1) / (DRAWS + 1)), slope=slope(np.arange(len(x))), slope_low=float(np.quantile(b, .025)), slope_high=float(np.quantile(b, .975)), slope_p_zero=float((np.sum(np.array(b) <= 0) + 1) / (len(b) + 1)),
                median_error=float(np.median(e)), median_error_without=float(np.median(f)), spread_of_prediction=float(x.std()), at_the_edge=float((np.abs(y) > .28).mean()))


def main():
    from pc_ratios import holm
    D, r = pd.read_csv(SR / "pairs.csv"), np.random.default_rng(25)
    D = D[(D.s_calculated > 0) & (D.s_measured > 0)]
    seq = D.electrons.to_numpy()
    near = lambda c: (np.abs(np.log(D[c] / D.k_target)) < NEAR).to_numpy(float)
    o = dict(pairs=len(D), sequences=int(D.electrons.nunique()), calculated=relation(D, "s_calculated", r), measured=relation(D, "s_measured", r))
    o["mean match"] = {c: float(D[f"match_{c}"].mean()) for c in ("copy", "transport", "transport_measured", "direct")}
    o["k within 3%"] = {c: float(near(c).mean()) for c in ("k_source", "k_transport", "k_transport_measured", "k_direct")} | dict(k_source_times_s=float((np.abs(np.log(D.k_source * D.s_calculated / D.k_target)) < NEAR).mean()), k_source_times_s_measured=float((np.abs(np.log(D.k_source * D.s_measured / D.k_target)) < NEAR).mean()))
    d = D.match_direct.notna().to_numpy()
    T = {"A1 scale change follows the calculated ratios": dict(value=o["calculated"]["correlation"], p=o["calculated"]["p"]),
         "A2 slope": dict(value=o["calculated"]["slope"], low=o["calculated"]["slope_low"], high=o["calculated"]["slope_high"], p=o["calculated"]["slope_p_zero"]),
         "A3 transported curve against unchanged curve": flips((D.match_transport - D.match_copy).to_numpy(), seq, r),
         "A4 transported k against unchanged k": flips(near("k_transport") - near("k_source"), seq, r),
         "A5 transported curve against direct calculation": flips((D.match_transport - D.match_direct).to_numpy()[d], seq[d], r)}
    for (k, v), p in zip(T.items(), holm(np.array([v["p"] for v in T.values()]))):
        T[k] = v | dict(p_corrected=float(p))
    o["endpoints"] = T
    for t, m in {"small": D.change < D.change.quantile(1 / 3), "medium": D.change.between(D.change.quantile(1 / 3), D.change.quantile(2 / 3)), "large": D.change > D.change.quantile(2 / 3)}.items():
        o[f"{t} change of the ratios"] = dict(pairs=int(m.sum()), change=float(D.change[m].median()), dilation=float(D.dilation[m].median()), k_unchanged=float(near("k_source")[m].mean()), k_transport=float(near("k_transport")[m].mean()), match_copy=float(D.match_copy[m].mean()), match_transport=float(D.match_transport[m].mean()))
    RES.mkdir(exist_ok=True)
    (RES / "atoms.json").write_text(json.dumps(o, indent=1) + "\n")
    print(json.dumps(o, indent=1))


if __name__ == "__main__":
    pairs(int(sys.argv[2]) if len(sys.argv) > 2 else 4) if sys.argv[1:2] == ["pairs"] else main()
