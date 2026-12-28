"""Conventional atomic structure, PROTOCOL.md section 4. Writes structure.json."""
from laws import *  # noqa: F403

SD, DRAWS = 2000.0, 1000


def levels(L):
    """Lines with both levels known, and level codes."""
    a, b = num(L["Ei(cm-1)"]), num(L["Ek(cm-1)"])
    x = L["wavenumber_cm"].to_numpy(float)
    ok = np.isfinite(a) & np.isfinite(b) & (np.abs(np.abs(b - a) - x) < 5)
    s = lambda c: L[c].astype(str).str.strip().to_numpy()
    return a, b, x, ok, (s("conf_i"), s("term_i"), s("J_i")), (s("conf_k"), s("term_k"), s("J_k"))


def jnum(j):
    try:
        p = [float(t) for t in str(j).split("/")]
        return p[0] / (p[1] if len(p) > 1 else 1)
    except ValueError:
        return np.nan


def one(name):
    L = load(name)
    r0 = json.loads((SIG / "results" / f"{name}.json").read_text())
    U = json.loads((SIG / "audit" / f"{name}.json").read_text())
    a, b, x, ok, lo, up = levels(L)
    out = dict(name=name, lines=len(L), with_levels=float(ok.mean()), k=r0["k"], stable=U["stable"])
    if ok.mean() < .8:
        return out
    S = setup(L)
    r, sc = S.res[1], etv.Scanner(S.res[1].ell)
    edges = r.edges
    obs = scan(sc, r.y, r.baseline, curves=True)
    i0 = int(obs[1][0])
    # structure-preserving null
    def shifted(tl, tu, stream):
        code = {t: i for i, t in enumerate(sorted(set(tl) | set(tu)))}
        cl, cu = np.array([code[t] for t in tl]), np.array([code[t] for t in tu])
        g = etv.rng_for(seed_of(name, stream), 0)
        Y = np.zeros((DRAWS, 160))
        for d in range(DRAWS):
            s = g.normal(0, SD, len(code))
            e = np.where(ok, np.abs((b + s[cu]) - (a + s[cl])), x)
            Y[d] = np.histogram(np.log(np.maximum(e, 1.0)), edges)[0]
        return Y, code, scan(sc, Y, etv.baseline_of(Y), curves=True)

    Y, code, m = shifted([f"{c}|{t}" for c, t in zip(*lo[:2])], [f"{c}|{t}" for c, t in zip(*up[:2])], 1500)
    # post hoc: a configuration with its parent term moves as one block, so near-degenerate groups survive
    mb = shifted(list(lo[0]), list(up[0]), 1600)[2]
    out |= dict(p_shifted_blocks=p_of(mb[0], obs[0][0]), p_shifted_blocks_fixed_k=p_of(mb[3][:, i0], obs[0][0]))
    out |= dict(terms=len(code), maxD=float(obs[0][0]), p_shifted_terms=p_of(m[0], obs[0][0]), p_shifted_terms_fixed_k=p_of(m[3][:, i0], obs[0][0]),
                kept_lines=float(Y.sum(1).mean() / len(L)))
    # allowed transitions that are not listed
    lev = {}
    for e, c, t, j in list(zip(a[ok], *(q[ok] for q in lo))) + list(zip(b[ok], *(q[ok] for q in up))):
        lev[round(float(e), 3)] = (t.endswith("*"), jnum(j))
    E = np.array(sorted(lev))
    odd, J = np.array([lev[e][0] for e in E]), np.array([lev[e][1] for e in E])
    listed = {(round(float(p), 3), round(float(q), 3)) for p, q in zip(a[ok], b[ok])}
    I, Jk = np.triu_indices(len(E), 1)
    d = E[Jk] - E[I]
    w = (odd[I] != odd[Jk]) & (np.abs(J[I] - J[Jk]) <= 1) & (J[I] + J[Jk] > 0) & (d >= np.exp(edges[0])) & (d <= np.exp(edges[-1])) & (d <= 50000)
    I, Jk, d = I[w], Jk[w], d[w]
    new = np.array([(E[p], E[q]) not in listed for p, q in zip(I, Jk)], bool)
    y = np.histogram(np.log(d[new]), edges)[0].astype(float)
    c = scan(sc, y[None], etv.baseline_of(y[None]), curves=True)
    k2 = float(KG[c[1][0]])
    out |= dict(unlisted_allowed=int(new.sum()), k_unlisted=k2, unlisted_score_at_k=float(c[3][0][i0] / c[0][0]), agrees=bool(abs(k2 - r0["k"]) <= 2 * U["bins"][1]["sigma_k"]))
    if name in TRIO + ["Cu_II"]:
        h = np.log(r0["phase"]["mid"]["x0"])
        w = np.cos(r0["k"] * (np.log(x) - h) + r0["phase"]["mid"]["phi"])
        q = pd.Series([f"{bare(p)} -> {bare(u)}" for p, u in zip(lo[0], up[0])])
        n = q.value_counts().head(8)
        out["arrays"] = {t: dict(lines=int(v), mean_cos=float(w[(q == t).to_numpy()].mean())) for t, v in n.items()}
        out["mean_cos_all"], out["n_arrays"] = float(w.mean()), int(q.nunique())
    return out


def main():
    with ProcessPoolExecutor() as ex:
        r = list(ex.map(one, list(spectra())))
    (HERE / "structure.json").write_text(json.dumps(r, indent=1) + "\n")
    q = [v for v in r if "p_shifted_terms" in v]
    print(len(q), "tested; p<0.05:", sum(v["p_shifted_terms"] < .05 for v in q), "blocks:", sum(v["p_shifted_blocks"] < .05 for v in q), sorted((round(v["p_shifted_blocks"], 3), v["name"]) for v in q)[:16], "; unlisted agree:", sum(v["agrees"] for v in q))
    for v in sorted(q, key=lambda v: v["p_shifted_terms"])[:9]:
        print({a: (round(b, 3) if isinstance(b, float) else b) for a, b in v.items() if a != "arrays"})
    print([(v["name"], v["k"], v["k_unlisted"], v["p_shifted_terms"]) for v in q if v["agrees"]])
    for v in q:
        if "arrays" in v:
            print(v["name"], v["p_shifted_terms"], v["k_unlisted"], round(v["mean_cos_all"], 3), {a: (b["lines"], round(b["mean_cos"], 2)) for a, b in v["arrays"].items()})


if __name__ == "__main__":
    main()
