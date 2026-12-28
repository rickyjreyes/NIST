"""Rank correlations of best k (PROTOCOL.md section 2) and two post hoc checks. Writes ranks.json.

Post hoc: harmonic ratios within isoelectronic sequences; power when only some spectra carry a wave.
"""
from scipy.stats import rankdata

from blind import *  # noqa: F403

RATIOS = np.log([1 / 3, 1 / 2, 2 / 3, 1, 3 / 2, 2, 3])


def spearman(x, y, stream, T=20000):
    a, b = (rankdata(v) - (len(v) + 1) / 2 for v in (x, y))
    d = np.sqrt((a @ a) * (b @ b))
    g = etv.rng_for(2000 + stream, len(a))
    null = np.array([a @ g.permutation(b) for _ in range(T)]) / d
    r = float(a @ b / d)
    return dict(n=len(a), rho=r, p=p_of(np.abs(null), abs(r) - 1e-12))


def correlations(T, k, stable):
    out = {}
    for s, w in (("d-block", T.d_row > 0), ("d-block stable", (T.d_row > 0) & stable), ("all", T.d_row >= 0), ("all stable", stable)):
        r = {}
        for i, p in enumerate(PROPS + CONTROLS):
            v = w & T[p].notna()
            if v.sum() >= 8 and T[p][v].nunique() > 1:
                r[p] = spearman(T[p][v].to_numpy(float), k[v].to_numpy(float), i)
        q = [p for p in r if p in PROPS]
        for p, h in zip(q, holm([r[p]["p"] for p in q])):
            r[p]["holm"] = float(h)
        out[s] = r
    return out


def isoelectronic(k, electrons):
    """Mean distance in ln k of same-electron pairs from the nearest simple ratio, against shuffled k."""
    e, v = np.array(electrons), np.log(np.array(k))
    i, j = np.triu_indices(len(e), 1)
    s = e[i] == e[j]
    f = lambda v: np.abs((v[i[s]] - v[j[s]])[:, None] - RATIOS).min(1).mean()
    g = etv.rng_for(2100, len(e))
    null = np.array([f(g.permutation(v)) for _ in range(20000)])
    return dict(pairs=int(s.sum()), mean_distance=float(f(v)), shuffled=float(null.mean()), p=p_of(-null, -f(v)))


def partial_power(a):
    """power_job at A = 0.26 with a wave in a random share of the spectra."""
    names, x, share, seed, reps = a
    g = np.random.default_rng([2200, seed, int(100 * share)])
    ends = g.uniform(15, 60, (reps, 2))
    u = (x - x.min()) / np.ptp(x)
    has = g.random((reps, len(names))).argsort(1) < round(share * len(names))
    obs, sim = np.empty((reps, len(names), len(K) + 1), np.float32), []
    for i, n in enumerate(names):
        S, z = setup(load(n)), np.load(OUT / f"{n}.npz")
        k = ends[:, 0] + (ends[:, 1] - ends[:, 0]) * u[i]
        Y = cox160(S, etv.rng_for(seed_of(n, 2300 + seed), int(100 * share)), reps, *cox_of(n), (.26 * has[:, i, None], k[:, None], g.uniform(-np.pi, np.pi, (reps, 1))))
        obs[:, i] = pad(ranks(z["D"], curve(S, Y)))
        sim.append(pad(z["sim"].astype(np.float32)))
    idx = index_linear(x)
    crit = np.quantile(summed(sim, idx, range(len(names))).max(1), .95)
    P, hit = perms_of(len(names), 400, 2), []
    for o in obs:
        t = sum(o[i][idx[:, i]] for i in range(len(names))).max()
        s = np.zeros((len(P), len(idx)), np.float32)
        for j in range(len(names)):
            s += o[:, idx[:, j]][P[:, j]]
        hit.append(t >= crit and p_of(s.max(1), t) < .05)
    return hit


def main():
    T, info = table(), ionization()
    R = {n: json.loads((SIG / "results" / f"{n}.json").read_text())["k"] for n in T.index}
    st = pd.Series({n: json.loads((SIG / "audit" / f"{n}.json").read_text())["stable"] for n in T.index})
    B = json.loads((HERE / "blind_result.json").read_text())["targets"]
    out = dict(correlations=correlations(T, pd.Series(R), st))
    el = lambda ns: [info[n]["Z"] - info[n]["charge"] for n in ns]
    k = R | {n: v["k"] for n, v in B.items()}
    s = [n for n in k if (st[n] if n in st else B[n]["stable"])]
    out["isoelectronic_ratios"] = {"all 94": isoelectronic(list(k.values()), el(k)), "stable": isoelectronic([k[n] for n in s], el(s))}
    prim = T[T.d_row > 0].drop(TRIO)
    a = [(list(prim.index), prim.n_d.to_numpy(float), q, i, 25) for q in (.25, .5) for i in range(4)]
    with ProcessPoolExecutor(4) as ex:
        r = np.array(list(ex.map(partial_power, a))).reshape(2, -1)
    out["power_partial_A0.26"] = {str(q): dict(sets=r.shape[1], both=float(v.mean())) for q, v in zip((.25, .5), r)}
    (HERE / "ranks.json").write_text(json.dumps(out, indent=1) + "\n")
    for s, r in out["correlations"].items():
        print(s, len(r), "tests; smallest:", [(p, v["n"], round(v["rho"], 2), round(v["p"], 4), round(v.get("holm", np.nan), 2)) for p, v in sorted(r.items(), key=lambda q: q[1]["p"])[:4]])
    print(out["isoelectronic_ratios"], out["power_partial_A0.26"])


if __name__ == "__main__":
    main()
