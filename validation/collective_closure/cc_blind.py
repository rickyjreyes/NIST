"""Tests on data that were never opened (PROTOCOL.md, Part B).

python cc_blind.py develop [workers]   the same chain on the 74 ions of the earlier blind test -> results/blind_development.json
python cc_blind.py freeze              ions, constants, hashes of the code -> blind/rule.json
python cc_blind.py fetch               NIST configurations, J and energies; refuses unless rule and protocol are committed
python cc_blind.py predict [workers]   from configurations and J only -> blind/predictions.npz, blind/predictions.json
python cc_blind.py iron                predictions for Fe II beyond 50,000 per cm from the levels known below -> blind/iron.npz, blind/iron.json
python cc_blind.py develop_iron        the same task for ions opened before -> results/iron_development.json
python cc_blind.py open_iron           downloads the reserved Fe II lines; refuses unless all predictions are committed
python cc_blind.py evaluate            once -> results/blind.json, blind/blind.csv"""
import gzip
import hashlib
import io
import json
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone

import cc_loops
import pc_blind as B
import pc_levels as V
from cc_domains import vector
from cc_law import CC, KG, NEAR, PC, RES, np, pd
from cc_rule import rules, sizes
from pc_closure import exchange
from pc_groups import charge_class
from pc_lists import SL, lines, table
from pc_measure import kmin

BL = CC / "blind"
RULE, PRED, MANIFEST, RAW = BL / "rule.json", BL / "predictions.npz", BL / "manifest.json", BL / "raw"
CODE = ["cc_law.py", "cc_loops.py", "cc_rule.py", "cc_blind.py", "cc_domains.py"]
DRAWS, FEW, LO, HI = 20000, 4, 5e4, 1e5
OLD_NAMES = [r for r in B.RULES if r != "copy"]
OWN = ["mean", "vote"]
now = lambda: datetime.now(timezone.utc).isoformat(timespec="seconds")
sha, committed = B.sha, B.committed


# ------------------------------------------------------------------ prediction of one ion
def peaks(curve, R, count=FEW):
    """The highest separate peaks of a curve on KG"""
    d = np.nan_to_num(np.asarray(curve, float), nan=0.)
    i = np.flatnonzero((d[1:-1] >= d[:-2]) & (d[1:-1] > d[2:])) + 1
    i = np.unique(np.r_[i, d.argmax()])
    out = []
    for j in i[np.argsort(-d[i])]:
        if all(abs(KG[j] - t) > 2 * np.pi / R for t in out):
            out.append(float(KG[j]))
        if len(out) == count:
            break
    return np.array(out + [np.nan] * (count - len(out)))


def predict_one(job):
    """Everything that is predicted for an ion from configurations and J of its levels"""
    name, L, Z, charge = job
    try:
        q = B.predict_one((name, L))[1]
        if q is None:
            return name, "theory covers less than half of the lines, one group, or a list too small"
        T = V.theory_levels(name, L, True)
        x, g, _ = V.observed(T)
        ok = V.visible(x, g)
        x, g = x[ok], np.unique(g[ok], return_inverse=True)[1]
        S = V.scan(x)
        _, mean, vote = rules(np.log(x), g, predict_one.sizes[Z][charge_class(charge)], S.R, int.from_bytes(name.encode(), "big") % 2 ** 61)
        q |= dict(mean=B.compact(mean), vote=vote.astype(np.float16), harmonics=vector(S.notes()), R=S.R, k=S.k)
        return name, q
    except Exception as e:
        return name, f"{type(e).__name__}: {e}"[:120]


def predictions(jobs, workers):
    A = pd.read_csv(PC / "groups.csv.gz")
    predict_one.sizes = {Z: sizes(A, Z) for Z in {j[2] for j in jobs}}
    B.predict_one.known = B.known_errors()
    with ProcessPoolExecutor(workers) as ex:
        return dict(ex.map(predict_one, jobs))


# ------------------------------------------------------------------ comparison
def compare(obs, pred, info, draws=DRAWS):
    """obs: name -> Scan; pred: name -> predictions; info: name -> electrons, charge"""
    from agreement import matrix
    pred = {n: {a: np.asarray(v) for a, v in p.items()} for n, p in pred.items()}
    old, tab = B.judge(obs, pred_with_copy(pred), info, draws)
    N = [n for n in obs if n in pred]
    n = len(N)
    seq, q = np.array([info[a][0] for a in N]), np.array([info[a][1] for a in N])
    P = exchange(seq, q, np.random.default_rng(8), draws)
    k = np.array([obs[a].k for a in N])
    D = np.array([obs[a].curve() for a in N], float)
    lows = np.array([kmin(obs[a].R) for a in N])
    out = dict(ions=n, sequences=int(len(np.unique(seq))), rules={r: {t: {a: b for a, b in old[r][t].items() if a != "by charge"} for t in ("curve", "k within 3%") if t in old[r]} for r in OLD_NAMES}, ratios=dict(value=old[B.MAIN]["correlation of ln k"], p=old[B.MAIN]["correlation of ln k, p"]), inside=old["energies inside the ion"])

    def chance(M):
        d, z = np.diag(M), M[np.arange(n)[None], P]
        return dict(value=float(np.nanmean(d)), chance=float(np.nanmean(z)), sd=float(np.nanmean(z, 1).std()), p=float((np.sum(np.nanmean(z, 1) >= np.nanmean(d) - 1e-12) + 1) / (draws + 1)))

    from pc_closure import by_length
    for r in OWN:
        C = np.array([pred[a][r] for a in N], float)
        K = np.stack([KG[np.maximum(by_length(KG, np.nan_to_num(c), lows), 0)] for c in C], 1)
        out["rules"][r] = {"curve": chance(matrix(D, C)), "k within 3%": chance((np.abs(np.log(K / k[:, None])) < NEAR).astype(float))}
        tab[f"k, {r}"] = np.diag(K)
    tab["stated probability"] = [float(np.nanmax(pred[a]["vote"])) for a in N]
    # secondary frequencies: share of the four highest peaks of the measured list that are among the four highest calculated ones
    KO, KP = np.array([peaks(d, obs[a].R) for a, d in zip(N, D)]), np.array([peaks(pred[a][B.MAIN], float(pred[a]["R"])) for a in N])
    H = np.abs(np.log(KO[:, None, :, None] / KP[None, :, None, :])) < NEAR
    out["four highest peaks"] = chance(H.any(3).mean(2).astype(float))
    out["second peak among the calculated four"] = chance(H.any(3)[:, :, 1].astype(float))
    # harmonics
    A, F = np.array([vector(obs[a].notes()) for a in N]), np.array([pred[a]["harmonics"] for a in N])
    u = lambda X: X / np.sqrt((np.abs(X) ** 2).sum(1, keepdims=True))
    out["harmonics"] = chance((u(A) @ u(F).conj().T).real)
    # one loop: part of the match that is lost when the k axis is stretched; ions of one sequence count once
    for t, (knot, kind) in {"loop, circle": ("circle", "modes, even"), "loop, torus knot (3,2)": ("torus knot (3,2)", "differences")}.items():
        E = cc_loops.modes(cc_loops.KNOTS[knot])
        v = []
        for a, d in zip(N, D):
            m = cc_loops.template(E[:60] if kind == "differences" else E, kind, obs[a].R)[0]
            r = [cc_loops.match(np.where(KG >= kmin(obs[a].R) - 1e-9, np.interp(KG / s, KG, m), np.nan), d) for s in (1., *cc_loops.STRETCH)]
            v.append(r[0] - np.mean(r[1:]))
            tab.loc[tab.spectrum == a, f"match, {t}"] = r[0]
        out[t] = flips(np.array(v), seq, draws)
    # multiples of the GWTC frequency
    out["multiples of 9.7"] = dict(value=float(np.cos(2 * np.pi * k / 9.7).mean()), p=float(rayleigh(np.cos(2 * np.pi * k / 9.7), draws)))
    return out, tab


def pred_with_copy(pred):
    return {n: p | {"copy": p.get("copy", np.full(len(KG), np.nan))} for n, p in pred.items()}


def flips(v, seq, draws):
    s = np.array([v[seq == u].sum() for u in np.unique(seq)])
    z = (np.random.default_rng(9).choice([-1, 1], (draws, len(s))) * s).sum(1)
    return dict(value=float(v.mean()), p=float((np.sum(z >= s.sum() - 1e-12) + 1) / (draws + 1)))


def rayleigh(c, draws):
    z = np.cos(np.random.default_rng(10).uniform(0, 2 * np.pi, (draws, len(c)))).mean(1)
    return (np.sum(z >= c.mean()) + 1) / (draws + 1)


def show(o):
    print(o["ions"], "ions,", o["sequences"], "sequences")
    for r, v in o["rules"].items():
        print(f"  {r:32s}", *(f"{t}: {x['value']:.3f} / {x['chance']:.3f} p {x['p']:.4f};" for t, x in v.items()))
    for t in ("ratios", "inside", "four highest peaks", "second peak among the calculated four", "harmonics", "loop, circle", "loop, torus knot (3,2)", "multiples of 9.7"):
        print(f"  {t:40s}", {a: round(b, 4) for a, b in o[t].items()})


# ------------------------------------------------------------------ development on ions opened before
def numbers(n):
    from model import ion
    Z, e = ion(n)
    return Z, e, Z - e


def develop(workers=3):
    N = pd.read_csv(PC / "levels" / "blind.csv")
    N = N[N["calculated levels too"].astype(str) == "False"].spectrum.tolist()
    J = [(n, B.levels(n), numbers(n)[0], numbers(n)[2]) for n in N]
    pred = {n: q for n, q in predictions(J, workers).items() if not isinstance(q, str)}
    obs = {}
    for n in pred:
        x, g, _ = V.observed(B.levels(n, True))
        S = V.scan(x[V.visible(x, g)])
        if S is not None:
            obs[n] = S
    o, t = compare(obs, pred, {n: numbers(n)[1:] for n in obs}, 5000)
    (RES / "blind_development.json").write_text(json.dumps(o, indent=1) + "\n")
    show(o)
    h = (np.abs(np.log(t["k, vote"] / t.k)) < NEAR)
    print("stated", t["stated probability"].mean().round(3), "found", h.mean().round(3))


# ------------------------------------------------------------------ the 21 ions
def freeze():
    BL.mkdir(exist_ok=True)
    H = pd.read_csv(PC / "levels" / "holdings.csv").drop_duplicates("spectrum")
    O = pd.read_csv(SL / "predictions" / "open.csv").ion
    H = H[H.spectrum.isin(O) & (H.levels >= B.LEAST)]
    RULE.write_text(json.dumps(dict(frozen=now(), ions=[dict(ion=n, levels=int(c)) for n, c in zip(H.spectrum, H.levels)], code_sha256={f: sha(CC / f) for f in CODE}, earlier_code_sha256={f: sha(PC / f) for f in B.CODE},
                                    theory_sha256={f: sha(SL / f) for f in ("atom.py", "terms.py", "terms.cpp", "model.py", "candidates.py", "agreement.py")}, earlier_predictions_sha256={f: sha(PC.parent / f) for f in ("scaling_law/predictions/open.json", "scaling_law/predictions/curves_open.npz", "atomic_signatures/predictions/Fe_II.json", "atomic_signatures/predict.py")}), indent=1) + "\n")
    print(len(H), "ions")


def fetch():
    assert committed(RULE) and committed(CC / "PROTOCOL.md"), "commit the rule first"
    B.LV, B.RAW, B.RULE, B.MANIFEST = BL, RAW, RULE, MANIFEST
    B.committed = lambda p: True
    B.fetch()


def check():
    r = json.loads(RULE.read_text())
    bad = [f for d, k in ((CC, "code_sha256"), (PC, "earlier_code_sha256"), (SL, "theory_sha256"), (PC.parent, "earlier_predictions_sha256")) for f, h in r[k].items() if sha(d / f) != h]
    return bad


def predict(workers=3):
    assert committed(RULE) and committed(MANIFEST) and not check(), "commit the rule and the manifest first, and do not change the code"
    B.RAW = RAW
    J, log = [], {}
    for q in json.loads(RULE.read_text())["ions"]:
        L = B.levels(q["ion"])  # configurations and J; no energy is read
        if len(L) < B.LEAST:
            log[q["ion"]] = f"{len(L)} usable levels"
        else:
            J.append((q["ion"], L, numbers(q["ion"])[0], numbers(q["ion"])[2]))
    out = predictions(J, workers)
    log |= {n: q for n, q in out.items() if isinstance(q, str)}
    out = {n: q for n, q in out.items() if not isinstance(q, str)}
    log |= {n: dict(k=float(q["k"]), k_vote=float(KG[np.nanargmax(q["vote"])]), probability=float(np.nanmax(q["vote"])), four=[None if np.isnan(v) else float(v) for v in peaks(q[B.MAIN], float(q["R"]))]) for n, q in out.items()}
    np.savez_compressed(PRED, **{f"{n}~{a}": np.asarray(v) for n, q in out.items() for a, v in q.items()})
    (BL / "predictions.json").write_text(json.dumps(dict(frozen=now(), rule_sha256=sha(RULE), manifest_sha256=sha(MANIFEST), predictions_sha256=sha(PRED), ions=log), indent=1) + "\n")
    print(json.dumps(log, indent=1))


# ------------------------------------------------------------------ Fe II beyond 50,000 per cm
def region_curve(x):
    """Scan of the lines between 50,000 and 100,000 per cm; the same bins and background as everywhere"""
    from pc_measure import Scan
    x = np.unique(x[(x > LO) & (x < HI)])
    return Scan(np.r_[LO, x, HI]) if len(x) >= 20 else None


def iron_one(job):
    try:
        L = V.from_lines(*job)
        if len(L) < 15:
            return None
        x, g, _ = V.observed(L)
        S = region_curve(x[V.visible(x, g)]) if len(x) else None
        return None if S is None else (job[0], S.curve(), S.k, S.N)
    except (KeyError, AssertionError):
        return None


def iron():
    """Levels known from the lines below 50,000 per cm fix the lines above it by differences (Ritz). Foreign ions give the chance level"""
    T = table()
    T = T[T.scanned.astype(str) == "True"]
    with ProcessPoolExecutor(4) as ex:
        q = [r for r in ex.map(iron_one, zip(T.spectrum, T.set), chunksize=4) if r]
    z = np.load(SL / "theory" / "Fe_II.npz")
    a = z["array"]
    m = np.bincount(a, z["x"]) / np.maximum(np.bincount(a), 1)
    top = np.zeros(len(a), bool)  # the calculated lines with gA above the median of their group
    for i in np.unique(a):
        top[(a == i) & (z["gA"] >= np.median(z["gA"][a == i]))] = True
    H = region_curve(z["x"][(z["x"] >= m[a] / 4) & top])
    BL.mkdir(exist_ok=True)
    own = [r for r in q if r[0] == "Fe_II"][0]
    rest = [r for r in q if r[0] != "Fe_II"]
    np.savez_compressed(BL / "iron.npz", levels=own[1], theory=H.curve(), foreign=np.array([r[1] for r in rest]).astype(np.float16), names=np.array([r[0] for r in rest]))
    (BL / "iron.json").write_text(json.dumps(dict(frozen=now(), k_from_levels=own[2], lines_from_levels=own[3], k_from_theory=H.k, k_of_the_wave=31.3265306122449, foreign_ions=len(rest), curves_sha256=sha(BL / "iron.npz")), indent=1) + "\n")
    print((BL / "iron.json").read_text())


def like_iron(job):
    """The same task for an ion opened before: levels from its lines below 50,000 per cm, and its measured lines above"""
    try:
        L = lines(*job)[0]
        x = L.wavenumber_cm.to_numpy(float)
        S = region_curve(x) if ((x > LO) & (x < HI)).sum() >= 200 else None
        if S is None:
            return None
        L = L[x < LO]
        q = pd.concat([pd.DataFrame(dict(c=L[f"conf_{a}"], t=L[f"term_{a}"], J=L[f"J_{a}"], e=L[f"E{a}(cm-1)"])).astype(str).apply(lambda s: s.str.strip()) for a in "ik"]).drop_duplicates()
        L = V.tidy(q, job[0])
        if len(L) < 15:
            return None
        x, g, _ = V.observed(L)
        P = region_curve(x[V.visible(x, g)])
        return None if P is None else (job[0], S.curve(), S.k, S.N, P.curve(), P.k, P.N)
    except (KeyError, AssertionError):
        return None


def develop_iron():
    T = table()
    T = T[(T.scanned.astype(str) == "True") & (T.usable >= 400) & (T.spectrum != "Fe_II")]
    with ProcessPoolExecutor(4) as ex:
        q = [r for r in ex.map(like_iron, zip(T.spectrum, T.set), chunksize=2) if r]
    M = np.array([[cc_loops.match(p[4].astype(float), o[1].astype(float)) for p in q] for o in q])
    k, p = np.array([r[2] for r in q]), np.array([r[5] for r in q])
    H = np.abs(np.log(p[None] / k[:, None])) < NEAR
    off = ~np.eye(len(q), dtype=bool)
    rank = [(M[i][off[i]] >= M[i, i]).mean() for i in range(len(q))]
    o = dict(ions=len(q), names=[r[0] for r in q], curve=float(np.diag(M).mean()), curve_foreign=float(M[off].mean()), k_within_3=float(np.diag(H).mean()), k_foreign=float(H[off].mean()), rank_below_5_percent=float((np.array(rank) < .05).mean()))
    (RES / "iron_development.json").write_text(json.dumps(o, indent=1) + "\n")
    print(o)


def open_iron():
    for p in (BL / "iron.json", BL / "iron.npz", BL / "predictions.json", PRED, RULE):
        assert committed(p), f"commit {p.name} first"
    sys.path.insert(0, str(PC.parent / "full_survey"))
    from fetch import URL
    u = URL.format(s="Fe+II", lo="").replace("upp_w=&", "upp_w=200&")
    for t in range(5):
        r = subprocess.run(["curl", "-s", "-m", "170", u], capture_output=True)
        if r.returncode == 0 and b"wl_" in r.stdout[:300]:
            break
        time.sleep(5 * (t + 1))
    else:
        sys.exit(f"no answer: {r.returncode}, {r.stdout[:200]}")
    with open(BL / "Fe_II_beyond.csv.gz", "wb") as g, gzip.GzipFile(fileobj=g, mode="wb", mtime=0, filename="") as z:
        z.write(r.stdout)
    M = json.loads(MANIFEST.read_text())
    M["Fe_II beyond 50,000 per cm"] = dict(rows=r.stdout.count(b"\n") - 1, sha256=hashlib.sha256(r.stdout).hexdigest(), retrieved=now(), url=u)
    MANIFEST.write_text(json.dumps(M, indent=1) + "\n")
    print(M["Fe_II beyond 50,000 per cm"])


def evaluate_iron():
    sys.path.insert(0, str(PC.parent / "atomic_signatures"))
    import predict as old
    out = {}
    # track 1: the frozen test of the atomic-signature study, by its own code and rule
    f = BL / "Fe_II_beyond.csv"
    f.write_bytes(gzip.open(BL / "Fe_II_beyond.csv.gz").read())
    P = json.loads(old.OUT.read_text())
    L = old.etv.canon.clean_lines(old.etv.canon.read_nist_csv(str(f)), ion=None)
    out["frozen wave (its own test)"] = old.evaluate(np.histogram(L["ell"], old.region(P["bin_width_ln"])[0])[0].astype(float), P)
    f.unlink()
    # track 2: collective prediction
    x = np.exp(np.asarray(L["ell"], float))
    S = region_curve(x)
    z = np.load(BL / "iron.npz")
    D = S.curve().astype(float)
    F = np.array([cc_loops.match(c.astype(float), D) for c in z["foreign"]])
    j = json.loads((BL / "iron.json").read_text())
    for t in ("levels", "theory"):
        v = cc_loops.match(z[t].astype(float), D)
        out[f"curve from {t}"] = dict(value=v, chance=float(np.nanmean(F)), sd=float(np.nanstd(F)), p=float((np.sum(F >= v) + 1) / (len(F) + 1)))
    out |= dict(lines=S.N - 2, k=S.k, k_from_levels=j["k_from_levels"], k_from_theory=j["k_from_theory"], levels_hit=bool(abs(np.log(S.k / j["k_from_levels"])) < NEAR), theory_hit=bool(abs(np.log(S.k / j["k_from_theory"])) < NEAR), wave_hit=bool(abs(np.log(S.k / 31.3265306122449)) < NEAR), height_at_31_33=float(D[np.argmin(np.abs(KG - 31.3265))] / S.top))
    return out, S


def evaluate():
    from pc_ratios import holm
    J = json.loads((BL / "predictions.json").read_text())
    assert committed(PRED) and committed(BL / "predictions.json") and sha(PRED) == J["predictions_sha256"], "commit the predictions first"
    B.RAW = RAW
    z, pred = np.load(PRED), {}
    for f in z.files:
        n, a = f.split("~")
        pred.setdefault(n, {})[a] = z[f]
    obs = {}
    for n in pred:
        x, g, _ = V.observed(B.levels(n, True))
        S = V.scan(x[V.visible(x, g)])
        if S is not None:
            obs[n] = S
    o, t = compare(obs, pred, {n: numbers(n)[1:] for n in obs})
    fe, S = evaluate_iron()
    a = o["rules"][B.MAIN]
    E = {"N1 curve of all calculated lines": a["curve"], "N2 k within 3%": a["k within 3%"], "N3 four highest peaks": o["four highest peaks"], "N4 harmonics": o["harmonics"], "N5 one loop (circle)": o["loop, circle"], "N6 multiples of 9.7": o["multiples of 9.7"], "N7 Fe II beyond 50,000 per cm, curve from known levels": fe["curve from levels"]}
    for (k, v), p in zip(E.items(), holm(np.array([v["p"] for v in E.values()]))):
        E[k] = v | dict(p_corrected=float(p), passed=bool(p < .05))
    # the older frozen curves of the scaling-law study on the same ions; their own rule needs 20 lists of measured lines and stays undecided
    from agreement import matrix
    c = np.load(SL / "predictions" / "curves_open.npz")
    N = list(obs)
    M = matrix(np.array([obs[n].curve() for n in N], float), np.array([c[n] for n in N], float))
    q = pd.read_csv(SL / "predictions" / "open.csv").set_index("ion")
    sets = [any(a <= obs[n].k <= b for a, b in json.loads(q.k90[n])) for n in N]
    kk = np.array([obs[n].k for n in N])
    old = dict(ions=len(N), curve=float(np.nanmean(np.diag(M))), exchanged=float(np.nanmean(M[~np.eye(len(N), dtype=bool)])), k_within_3=float((np.abs(np.log(q.k[N].to_numpy() / kk)) < NEAR).mean()), in_90_percent_sets=float(np.mean(sets)), decided=False, reason="needs 20 lists with 60 or more measured lines; NIST has none of these ions with 60")
    out = dict(evaluated=now(), endpoints=E, ions=o, iron=fe, earlier_open_predictions=old, changed_after_freeze=check())
    (RES / "blind.json").write_text(json.dumps(out, indent=1) + "\n")
    t.to_csv(BL / "blind.csv", index=False, float_format="%.6g")
    np.savez_compressed(BL / "measured.npz", iron=S.curve(), **{n: s.curve() for n, s in obs.items()})
    show(o)
    for k, v in E.items():
        print(k, {a: (round(b, 4) if not isinstance(b, bool) else b) for a, b in v.items()})
    print(json.dumps(fe, indent=1), old, out["changed_after_freeze"])


if __name__ == "__main__":
    a = sys.argv[1:]
    w = int(a[1]) if len(a) > 1 else 3
    {"develop": lambda: develop(w), "freeze": freeze, "fetch": fetch, "predict": lambda: predict(w), "iron": iron, "develop_iron": develop_iron, "open_iron": open_iron, "evaluate": evaluate}[a[0]]()
