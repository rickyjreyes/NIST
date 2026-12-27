"""Part B of BLIND_VALIDATION_PROTOCOL.md: python cr_blind.py develop | freeze | fetch | read | evaluate
raw/ is not in git, constants.csv is."""
import hashlib
import json
import sys
from datetime import datetime, timezone

import cr_models as Z
from cr_models import CR, KG, M, NEAR, RES, match, np, pd
from sr_read import number

SR = CR.parent / "scale_relations"
RAW, DRAWS, C5, LEAST = CR / "raw", 200000, M.C5, 6
CODE = ["cr_models.py", "cr_potential.py", "cr_blind.py", "cr_kurucz.py", "theory.csv", "predictions.csv", "predictions.npz", "../scale_relations/predictions.npz", "../scale_relations/molecules.npz"]
CCCBDB = "https://cccbdb.nist.gov/expdiatomicsx.asp"
name = lambda T: [f"{a}-{b}" for a, b in zip(T.a, T.b)]
sha = lambda p: hashlib.sha256((CR / p).read_bytes()).hexdigest()


def holm(p):
    o = np.argsort(p)
    q = np.empty(len(p))
    q[o] = np.minimum(1, np.maximum.accumulate(np.asarray(p)[o] * np.arange(len(p), 0, -1)))
    return q


def flips(d, r, draws=DRAWS):
    """Mean of d against random signs"""
    d = np.asarray(d, float)
    hit = sum(int(((r.integers(0, 2, (1000, len(d))) * 2 - 1) @ d >= d.sum() - 1e-12).sum()) for _ in range(draws // 1000))
    b = d[r.integers(len(d), size=(4000, len(d)))].mean(1)
    return dict(n=len(d), value=float(d.mean()), low=float(np.quantile(b, .025)), high=float(np.quantile(b, .975)), p=(hit + 1) / (draws + 1))


def exchange(X, kinds, r, draws=DRAWS):
    """Mean of X[molecule, prediction of molecule] against predictions exchanged within a kind. Kinds with fewer than 3 members are left out"""
    kinds = np.asarray(kinds)
    sets = [q for q in (np.flatnonzero(kinds == u) for u in np.unique(kinds)) if len(q) >= 3]
    use = np.concatenate(sets)
    z = np.zeros(draws)
    for q in sets:
        for i in range(0, draws, 5000):
            o = r.random((5000, len(q))).argsort(1)
            z[i:i + 5000] += np.nansum(X[q[None], q[o]], 1)
    z, v = z / len(use), float(np.nansum(np.diag(X)[use]) / len(use))
    return dict(n=len(use), value=v, chance=float(z.mean()), sd=float(z.std()), p=(int((z >= v - 1e-12).sum()) + 1) / (draws + 1))


def generic():
    """Mean measured curves (square roots) of the examined molecules: hydrides, others"""
    z = np.load(SR / "molecules.npz")
    h = np.array([bool({"H", "D"} & set(n.split("-"))) for n in z["molecule"]])
    return {t: np.nanmean(Z.root(z["curves"][s].astype(float)), 0) ** 2 for t, s in ((True, h), (False, ~h))}


def endpoints(T, C, D, k, R, draws=DRAWS, seed=61):
    """T theory rows, C curves predicted from them (direct), D measured curves, k and R measured. Returns endpoints and a table per molecule"""
    r, n, G = np.random.default_rng(seed), len(T), generic()
    kinds = np.array([Z.kind(*q) for q in zip(T.a, T.b)])
    E = [Z.matrix_of(T.iloc[i]) for i in range(n)]
    X = np.array([[match(p, o) for p in C] for o in D])
    low = np.array([Z.kmin(q) for q in R])
    near = lambda K: (np.abs(np.log(np.asarray(K) / k[:, None])) < NEAR).astype(float)
    own = np.array([[KG[int(np.nanargmax(np.where(KG >= l - 1e-9, c, np.nan)))] for c in C] for l in low])
    KP = np.array([[Z.pair(e, q) for e in E] for q in R])
    K1 = np.array([[Z.pair(e, q, 1) for e in E] for q in R])
    d, L = np.diag(X), pd.DataFrame([Z.loop_scores(D[i], C[i], R[i]) for i in range(n)])
    g = np.array([match(G[t == "hydride"], o) for t, o in zip(kinds, D)])
    out = {"V1 direct curve": exchange(X, kinds, r, draws), "V2 direct k within 3%": exchange(near(own), kinds, r, draws), "V3 direct against the generic curve": flips(d - g, r, draws)}
    q, m, fam = np.log(T.omega / T.B).to_numpy(), np.log(T.reduced_mass).to_numpy(), np.array(["-".join("H" if x == "D" else x for x in s) for s in zip(T.a, T.b)])
    OO = np.array([[match(p, o) for p in D] for o in D])
    a = np.array([[next(iter(sorted(np.flatnonzero(fam != fam[j]), key=lambda i: abs(v[i] - v[j])))) for v in (q, m)] for j in range(n)])
    j = np.arange(n)
    differ = a[:, 0] != a[:, 1]
    out["V4 nearest in omega/B against nearest in mass"] = flips((OO[j, a[:, 0]] - OO[j, a[:, 1]])[differ], r, draws)
    out["W1 one pair, k within 3%"], out["W2 fundamental, k within 3%"] = exchange(near(KP), kinds, r, draws), exchange(near(K1), kinds, r, draws)
    for w, c in (("W3 loop, specific", "specific"), ("W4 curvature term", "curvature"), ("W5 loop beyond direct", "beyond")):
        out[w] = flips(L[c], r, draws)
    B = pd.DataFrame(dict(a=T.a, b=T.b, kind=kinds, k=k, k_direct=np.diag(own), k_pair=np.diag(KP), k_fundamental=np.diag(K1), match_direct=d, match_generic=g))
    return out, pd.concat([B, L], axis=1)


def examined():
    """The 102 molecules of the first test: theory, direct curves, measured curves"""
    T, C = pd.read_csv(SR / "theory.csv", keep_default_na=False), pd.read_csv(SR / "constants.csv", keep_default_na=False)
    z = np.load(SR / "predictions.npz")
    t, p = {n: i for i, n in enumerate(name(T))}, {n: i for i, n in enumerate(z["molecule"])}
    S = [Z.scan(M.levels(*q)) for q in C[C5].to_numpy(float)]
    N = name(C)
    return T.iloc[[t[n] for n in N]].reset_index(drop=True), z["direct"][[p[n] for n in N]].astype(float), np.array([s[1] for s in S], float), np.array([s[0] for s in S]), np.array([s[2] for s in S])


def develop():
    """The endpoints on examined molecules, and the smallest admixture of the loop that W3 to W5 detect"""
    T, C, D, k, R = examined()
    o = dict(endpoints=endpoints(T, C, D, k, R, 20000)[0], power={})
    r = np.random.default_rng(5)
    lo = np.array([Z.loop(x) for x in R])
    unit = lambda x: (lambda y: y / np.sqrt(np.nansum(y ** 2)))(Z.root(x) - np.nanmean(Z.root(x)))
    for n in (40, 80):
        o["power"][n] = {}
        for w in (0., .1, .2, .3, .5, 1.):
            win = np.zeros(3)
            S = []
            for i in range(len(T)):  # measured curve = direct curve with the residual of another molecule, plus the loop
                e = np.nan_to_num(unit(D[i])) * (1 - w) + np.nan_to_num(unit(lo[i])) * w
                e = np.where(np.isfinite(lo[i]), e - e.min(), np.nan) ** 2
                S.append(Z.loop_scores(e, C[i], R[i]))
            S = pd.DataFrame(S)
            for _ in range(200):
                s = S.iloc[r.integers(len(S), size=n)]
                x = s[["specific", "curvature", "beyond"]].to_numpy()
                win += x.mean(0) / (x.std(0, ddof=1) / np.sqrt(n)) > 2.9  # about p < 0.05 / 12, one-sided
            o["power"][n][w] = dict(zip(("W3", "W4", "W5"), (win / 200).tolist()))
    (RES / "development.json").write_text(json.dumps(o, indent=1) + "\n")
    print(json.dumps(o, indent=1))


def freeze():
    assert not RAW.exists()
    old, done = pd.read_csv(SR / "theory.csv", keep_default_na=False), set(name(pd.read_csv(SR / "constants.csv", keep_default_na=False)))
    frozen = set(np.load(SR / "predictions.npz")["molecule"])
    old = old[[n in frozen and n not in done for n in name(old)]]
    new = pd.read_csv(CR / "theory.csv", keep_default_na=False)
    new = new[(new.omega > 0) & (new.B > 0)]
    T = pd.concat([new.assign(set="new"), old.assign(set="26 December")], ignore_index=True)
    assert len(set(name(T))) == len(T) and not set(name(T)) & done
    S = [Z.scan(Z.matrix_of(T.iloc[i])) for i in range(len(T))]
    T["k_direct"], T["R"] = [s[0] for s in S], [s[2] for s in S]
    T["k_pair"], T["k_fundamental"] = [Z.pair(Z.matrix_of(T.iloc[i]), T.R[i]) for i in range(len(T))], [Z.pair(Z.matrix_of(T.iloc[i]), T.R[i], 1) for i in range(len(T))]
    T[["set", "a", "b", "unpaired", "reduced_mass", *C5, "k_direct", "k_pair", "k_fundamental"]].to_csv(CR / "predictions.csv", index=False, float_format="%.8g")
    keep = ["a", "b", "reduced_mass", *C5, *[c for c in T.columns if c.startswith("E")]]
    np.savez_compressed(CR / "predictions.npz", molecule=np.array(name(T)), direct=np.array([s[1] for s in S]), theory=T[keep].iloc[:, 2:].to_numpy(float), columns=np.array(keep[2:]))
    (CR / "rule.json").write_text(json.dumps(dict(frozen=datetime.now(timezone.utc).isoformat(timespec="seconds"), molecules=len(T), new=int((T.set == "new").sum()), sha256={p: sha(p) for p in CODE}), indent=1) + "\n")
    print(len(T), "molecules frozen")


def check():
    assert all(sha(p) == h for p, h in json.loads((CR / "rule.json").read_text())["sha256"].items()), "frozen files have changed"


def fetch():
    """WebBook pages of all frozen molecules that were not downloaded before, and the table of the CCCBDB"""
    import subprocess
    check()
    RAW.mkdir(exist_ok=True)
    T = pd.read_csv(CR / "predictions.csv", keep_default_na=False)
    T = T[T.set == "new"]
    M.RAW, M.SR = RAW, RAW / "webbook"
    M.SR.mkdir(exist_ok=True)
    T.to_csv(M.SR / "predictions.csv", index=False)
    (M.SR / "rule.json").write_text('{"sha256": {}}')
    M.fetch()
    f = RAW / "expdiatomicsx.html"
    if not f.exists():
        subprocess.run(["curl", "-sfL", "-m", "120", "--retry", "3", CCCBDB, "-o", str(f)], check=True)
    j = json.loads((M.SR / "manifest.json").read_text())
    j["sha256"][f.name] = hashlib.sha256(f.read_bytes()).hexdigest()
    (CR / "manifest.json").write_text(json.dumps(j | dict(source=[j["source"], CCCBDB]), indent=1) + "\n")


def evaluate():
    check()
    z, A = np.load(CR / "predictions.npz"), pd.read_csv(CR / "constants.csv", keep_default_na=False)
    row = {n: i for i, n in enumerate(z["molecule"])}
    i = np.array([row[n] for n in name(A)])
    T = pd.concat([A[["a", "b"]], pd.DataFrame(z["theory"][i], columns=z["columns"])], axis=1)
    S = [Z.scan(M.levels(*q)) for q in A[C5].to_numpy(float)]
    D, k, R = np.array([s[1] for s in S], float), np.array([s[0] for s in S]), np.array([s[2] for s in S])
    E, B = endpoints(T, z["direct"][i].astype(float), D, k, R)
    # isotopes: hydride constants, known or new, and masses
    H = pd.concat([pd.read_csv(SR / "constants.csv", keep_default_na=False), A], ignore_index=True)
    H = {n: q for n, q in zip(name(H), H[C5].to_numpy(float))}
    iso = []
    for j, (a, b) in enumerate(zip(A.a, A.b)):
        h = tuple("H" if q == "D" else q for q in (a, b))
        if "D" in (a, b) and "-".join(h) in H:
            c = H["-".join(h)]
            iso.append(match(Z.scan(M.levels(*M.isotope(c, h, (a, b))))[1].astype(float), D[j]) - match(Z.scan(M.levels(*c))[1].astype(float), D[j]))
    E["V5 isotope"] = flips(iso, np.random.default_rng(62)) if len(iso) >= LEAST else dict(n=len(iso), note="fewer than 6 new deuterides: not tested")
    K = json.loads((RES / "kurucz_clumped.json").read_text())
    p = {n: e["p"] for n, e in E.items() if "p" in e} | {n: e["p"] for n, e in K.items() if isinstance(e, dict)}
    q = dict(zip(p, holm(np.array(list(p.values()))).tolist()))
    for n, e in E.items():
        if n in q:
            e["p_corrected"], e["passed"] = q[n], q[n] <= .05
    o = dict(molecules=len(A), kinds=B.kind.value_counts().to_dict(), k_range=[float(k.min()), float(k.max())], endpoints=dict(sorted(E.items())), kurucz={n: dict(p=p[n], p_corrected=q[n]) for n in p if n.startswith("K")})
    B.insert(3, "source", A.source)
    B.to_csv(CR / "molecules.csv", index=False, float_format="%.6g")
    np.savez_compressed(CR / "molecules.npz", molecule=np.array(name(A)), curves=D.astype(np.float32))
    (RES / "blind.json").write_text(json.dumps(o, indent=1) + "\n")
    print(json.dumps(o, indent=1))


if __name__ == "__main__":
    globals()[sys.argv[1]]()
