"""Post hoc follow-ups, added after the blind evaluation: python followup.py. Writes followup.json.

1. Co I: free-frequency p with 100,000 simulations (rerun rule of PR 14) and the PR 14 holdout test.
2. Do homologous ions (same outer configuration, different row) share a frequency? Prompted by Cu II and Ag II.
3. The fixed-frequency lead at k* = 30.992 from PR 14 on the 15 blind spectra.
"""
from blind import *  # noqa: F403

KSTAR = 4 * np.pi / np.log(1.5)


def free(a):
    n, b = a
    S = setup(raw(n))
    sc = etv.Scanner(S.res[1].ell)
    Y = cox160(S, etv.rng_for(seed_of(n, 1800), b), 1000, *cox_of(n))
    o = scan(sc, S.res[1].y, S.res[1].baseline)[0][0]
    return int((scan(sc, Y, etv.baseline_of(Y))[0] >= o).sum())


def hold(a):
    n, b = a
    S = setup(raw(n))
    bat = Battery(S)
    Y = np.concatenate([S.res[1].y[None], cox160(S, etv.rng_for(seed_of(n, 1900), b), 500, *cox_of(n))])
    t = bat.run(Y)[0]
    return t[0, 0], int((t[0, 1:] >= t[0, 0]).sum())


def outer(conf):
    """Outer configuration without row numbers, e.g. d10, d2s2, p5; noble-gas and filled d, f shells below are dropped."""
    v = shells(conf)[1]
    if any(l == 2 for _, l in v) and any(l == 1 and n > 3 for n, l in v):
        v = {q: c for q, c in v.items() if q[1] != 2}
    v = {q: c for q, c in v.items() if q[1] != 3 or c != 14}
    if any(l == 1 for _, l in v):
        m = max(n for n, l in v if l == 1)
        return "sp"[1] + str(v[m, 1])
    return "".join(f"{'spdf'[l]}{c}" for (n, l), c in sorted(v.items(), key=lambda q: -q[0][1]))


def main():
    out = {}
    with ProcessPoolExecutor() as ex:
        out["Co_I"] = dict(p_free_100k=(sum(ex.map(free, [("Co_I", b) for b in range(100)])) + 1) / 100001)
        for n in ("Co_I", "Ag_II"):
            h = list(ex.map(hold, [(n, b) for b in range(8)]))
            out.setdefault(n, {}).update(T4=float(h[0][0]), p_holdout=(sum(v[1] for v in h) + 1) / 4001)
    B = json.loads((HERE / "blind_result.json").read_text())
    info, T = ionization(), table()
    k = {n: json.loads((SIG / "results" / f"{n}.json").read_text())["k"] for n in T.index} | {n: B["targets"][n]["k"] for n in B["eligible"]}
    st = {n: json.loads((SIG / "audit" / f"{n}.json").read_text())["stable"] for n in T.index} | {n: B["targets"][n]["stable"] for n in B["eligible"]}
    for lab, ns in (("all", sorted(k)), ("stable", sorted(n for n in k if st[n]))):
        c, v = np.array([outer(info[n]["conf"]) for n in ns]), np.array([k[n] for n in ns])
        i, j = np.triu_indices(len(ns), 1)
        s = c[i] == c[j]
        d = np.abs(v[i] - v[j])[s].mean()
        g = etv.rng_for(1950, len(ns))
        nul = []
        for _ in range(20000):
            w = g.permutation(v)
            nul.append(np.abs(w[i[s]] - w[j[s]]).mean())
        out[f"homologues_{lab}"] = dict(pairs=int(s.sum()), mean_difference=float(d), shuffled=float(np.mean(nul)), p=p_of(-np.array(nul), -d),
                                        within_1=int((np.abs(v[i] - v[j])[s] < 1).sum()), within_1_expected=float((np.abs(v[i] - v[j]) < 1).mean() * s.sum()),
                                        groups={q: {n: round(k[n], 1) for n in np.array(ns)[c == q]} for q in np.unique(c) if (c == q).sum() > 1})
    ns = B["eligible"]
    obs, sim = load_curves(ns)
    q = int(cell(np.array([KSTAR]))[0])
    for lab, w in (("15 blind spectra", range(15)), ("without Ag II", [a for a in range(15) if ns[a] != "Ag_II"])):
        t = sum(obs[a][q] for a in w)
        out[f"k_star_{lab}"] = dict(score=float(t), expected=float(np.mean(sum(sim[a][:, q] for a in w))), p=p_of(sum(sim[a][:, q] for a in w), t))
    out["k_star_each"] = {n: float(np.exp(-obs[a][q] / 2)) for a, n in enumerate(ns)}
    (HERE / "followup.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
