"""Blind predictions, PROTOCOL.md section 6.

python predict.py freeze     write predictions/blind_targets.json (before any target is downloaded)
python predict.py tune       Cox background and best k of every downloaded target
python predict.py evaluate   one evaluation; writes blind_result.json
"""
import hashlib

from laws import *  # noqa: F403

FILE = HERE / "predictions" / "blind_targets.json"


def raw(name):
    if name == "Ni_I":
        return etv.canon.clean_lines(etv.canon.read_nist_csv(etv.ROOT / "data" / "Ni_lines.csv"), ion=1)
    return etv.canon.clean_lines(etv.canon.read_nist_csv(HERE / "data" / f"{name}.csv"), ion=None)


def freeze():
    assert not list((HERE / "data").glob("*.csv")), "targets already downloaded"
    info, T = ionization(), table()
    R = {n: json.loads((SIG / "results" / f"{n}.json").read_text()) for n in T.index}
    b, a = np.polyfit(T.n_d[TRIO], [R[n]["k"] for n in TRIO], 1)
    J = json.loads((HERE / "laws.json").read_text())["linear"]
    d = max((r for r in J if r["set"] == "d-block" and r["property"] in PROPS and r["n"] == 35), key=lambda r: r["T"])
    e = next(r for r in J if r["set"] == "all" and r["property"] == "J")
    laws = {"L1": dict(rule="line through Ti I, Fe II, Co II in n_d", property="n_d", intercept=float(a), slope=float(b), supported=False),
            "L2": dict(rule="best configuration law on the d-block set", property=d["property"], intercept=d["intercept"], slope=d["slope"], supported=False),
            "L3": dict(rule="best configuration law on all 79 spectra; added before download, not part of the classification", property="J", intercept=e["intercept"], slope=e["slope"], supported=False)}
    P = dict(laws=laws, statistic="sum over eligible targets of -2 ln p(Cox) at the predicted k, 4,000 simulations", validated="p < 0.01 for L1", background="Cox, tuned per target as in PR 14",
             eligible="at least 200 distinct lines between 200 and 2,000 nm", sigma_k="assigned by the frozen PR 124 profile rule after the scan; hit if |best k - predicted| <= 2 sigma_k",
             phase="none: no phase relation was derived", harmonic_assignment="none: no WCT rule assigns one", note="No law passed section 2. These are tests of unsupported laws.", targets={})
    for n in BLIND:
        q = describe(n, info)
        P["targets"][n] = dict(configuration=q["configuration"], level=q["level"], n_d=q["n_d"], J=q["J"], **{l: float(v["intercept"] + v["slope"] * q[v["property"]]) for l, v in laws.items()})
    FILE.write_text(json.dumps(P, indent=1) + "\n")
    print(json.dumps(laws, indent=1), *[(n, v["configuration"], v["level"], round(v["L1"], 1), round(v["L2"], 1), round(v["L3"], 1)) for n, v in P["targets"].items()], sep="\n")


def tune_one(n):
    from audit import profile_sigma
    p = HERE / "data" / f"{n}.csv"
    if n != "Ni_I" and not p.exists():
        return n, None
    try:
        L = raw(n)
    except Exception as e:  # NIST answers "No lines are available" with a page that is not a table
        return n, dict(lines=0, note=type(e).__name__)
    if len(L) < 200:
        return n, dict(lines=len(L))
    S, b = setup(L), []
    for r in S.res:
        D = scan(etv.Scanner(r.ell), r.y, r.baseline, curves=True)[3][0]
        i = int(D.argmax())
        mu = fit(r.y, r.baseline, r.ell, KG[i])[3][0]
        b.append((float(KG[i]), float(profile_sigma(D, ((r.y - mu) ** 2 / mu).sum() / (r.bins - 4)))))
    k = [v[0] for v in b]
    return n, dict(lines=len(L), cox=tune_cox(S, k[1])[0][1:], k_by_bins=k, k=k[1], sigma_k=b[1][1], stable=bool(max(k) - min(k) <= 2 * max(v[1] for v in b) and min(k) > 5))


def tune():
    with ProcessPoolExecutor() as ex:
        r = dict(ex.map(tune_one, BLIND))
    (HERE / "blind_targets.json").write_text(json.dumps(r, indent=1) + "\n")
    (HERE / "blind_cox.json").write_text(json.dumps({n: v["cox"] for n, v in r.items() if v and "cox" in v}, indent=1) + "\n")
    print(*r.items(), sep="\n")


def evaluate():
    P, B = json.loads(FILE.read_text()), json.loads((HERE / "blind_targets.json").read_text())
    ns = [n for n in BLIND if B[n] and "cox" in B[n]]
    with ProcessPoolExecutor() as ex:
        list(ex.map(one, ns, map(raw, ns)))
    obs, sim = load_curves(ns)
    top = {}
    for i, n in enumerate(ns):  # free-frequency p, from the same simulations on the 1-in-5 grid
        z = np.load(OUT / f"{n}.npz")
        S = setup(raw(n))
        c = curve(S, S.res[1].y[None])[0]
        s, l = B[n]["cox"]
        D = np.concatenate([curve(S, cox160(S, etv.rng_for(seed_of(n, 1000), b), 500, s, l)).max(1) for b in range(N // 500)])
        top[n] = p_of(D, c.max())
    out = dict(protocol="PROTOCOL.md section 6", predictions_sha256=hashlib.sha256(FILE.read_bytes()).hexdigest(), eligible=ns, laws={},
               targets={n: {**B[n], "p_free": top[n]} for n in ns}, not_eligible={n: (B[n] or {}).get("lines", 0) for n in BLIND if n not in ns})
    for l in P["laws"]:
        k = np.array([P["targets"][n][l] for n in ns])
        ok = (k >= 5) & (k <= 79)
        i = np.where(ok, cell(k), len(K))
        t = float(sum(obs[j][i[j]] for j in range(len(ns))))
        nul = sum(sim[j][:, i[j]] for j in range(len(ns)))
        hit = [n for n, v in zip(ns, k) if abs(B[n]["k"] - v) <= 2 * B[n]["sigma_k"]]
        out["laws"][l] = dict(score=t, expected=float(nul.mean()), p=p_of(nul, t), hits=hit, chance_hits=float(sum(min(1, 4 * B[n]["sigma_k"] / 74) for n in ns)),
                              p_at_prediction={n: float(np.exp(-obs[j][i[j]] / 2)) for j, n in enumerate(ns)}, validated=False)
        out["laws"][l]["validated"] = out["laws"][l]["p"] < .01
    (HERE / "blind_result.json").write_text(json.dumps(out, indent=1) + "\n")
    for n in ns:
        print(n, P["targets"][n]["configuration"], B[n]["lines"], "k", B[n]["k_by_bins"], "+-", round(B[n]["sigma_k"], 2), B[n]["stable"], "p", round(top[n], 3), {l: (round(P["targets"][n][l], 1), round(out["laws"][l]["p_at_prediction"][n], 3)) for l in P["laws"]})
    for l, v in out["laws"].items():
        print(l, {a: b for a, b in v.items() if a != "p_at_prediction"})
    print(out["not_eligible"])


if __name__ == "__main__":
    dict(freeze=freeze, tune=tune, evaluate=evaluate)[sys.argv[1]]()
