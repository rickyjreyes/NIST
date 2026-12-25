"""Blind test on ions whose frequency nobody has scanned (PROTOCOL.md, Part B).

python pc_blind.py develop [workers]   the same comparison on ions examined before -> results/development.json, levels/development.csv
python pc_blind.py freeze              list of ions, constants, hashes of the code -> levels/rule.json
python pc_blind.py fetch               NIST level tables; refuses unless rule and protocol are committed
python pc_blind.py predict [workers]   reads configurations and J, no energy -> levels/predictions.csv, levels/predictions.npz
python pc_blind.py evaluate            once; refuses unless the predictions are committed -> results/blind.json, levels/blind.csv
"""
import gzip
import hashlib
import io
import json
import pickle
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone

import pc_levels as V
from pc_closure import by_length, exchange, pair_table
from pc_groups import CLASSES, charge_class, group_curve, neighbours, rows, shrink
from pc_lists import CM, CT, PC, SL, np, pd, table
from pc_measure import CACHE, KG, kmin

LV = PC / "levels"
RAW, RULE, PRED, MANIFEST = LV / "raw", LV / "rule.json", LV / "predictions.npz", LV / "manifest.json"
URL = "https://physics.nist.gov/cgi-bin/ASD/energy1.pl?de=0&spectrum={s}&units=0&format=3&output=0&page_size=15&multiplet_ordered=0&conf_out=on&term_out=on&level_out=on&unc_out=1&j_out=on&temp=&submit=Retrieve+Data"
CODE = ["pc_lists.py", "pc_measure.py", "pc_groups.py", "pc_closure.py", "pc_levels.py", "pc_blind.py"]
LEAST, DRAWS, WITHIN = 15, 20000, 20
RULES = ("lines mixed", "lines single", "lines single with neighbour", "groups mixed", "groups single", "groups single with neighbour", "pairs mixed", "pairs single", "pairs single with neighbour", "copy")
MAIN, SUB = "lines mixed", 6
sys.path.append(str(SL))


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def committed(p):
    r = lambda *a: subprocess.run(["git", "-C", str(PC), *a], capture_output=True, text=True)
    return r("ls-files", "--error-unmatch", str(p)).returncode == 0 and not r("status", "--porcelain", "--", str(p)).stdout.strip()


# -------------------------------------------------------------- predictions
def moments(l, g, n):
    m = [l[g == i] for i in range(n)]
    ok = [i for i in range(n) if len(m[i])]
    return np.array([m[i].mean() for i in ok]), np.array([m[i].std() for i in ok]), np.array([len(m[i]) for i in ok], float), ok


def records(q):
    """Only the terms of the pair rule that are the best for some length of the list: the best over all higher k"""
    q = q[np.argsort(-q[:, 0], kind="stable")]
    return q[q[:, 5] > np.r_[-1., np.maximum.accumulate(q[:, 5])[:-1]]] if len(q) else q


def compact(c):
    """Curve with highest value 1, three digits"""
    c = np.asarray(c, float)
    with np.errstate(all="ignore"):
        return (c / np.nanmax(c, -1, keepdims=True)).astype(np.float16)


def curves(name, L, known, rng):
    """All predictions for an ion from configurations and J of its levels; None if theory has less than half of the lines or the list is too small"""
    out, full = {}, sum(int(ok.sum()) for _, _, ok in V.pairs(L))
    for tag, mix in (("mixed", True), ("single", False)):
        T = V.theory_levels(name, L, mix)
        x, g, names = V.observed(T) if T is not None else ([], [], [])
        if len(names) < 2 or len(x) < .5 * full:
            return None
        ok = V.visible(x, g)
        l, g = np.log(x[ok]), g[ok]
        m, s, w, at = moments(l, g, len(names))
        shifts = [("", np.zeros(len(names)))] + ([] if mix else [(" with neighbour", corrections(name, names, known))])
        for add, d in shifts:
            S = V.scan(np.exp(l + d[g]))
            if S is None:
                return None
            out[f"lines {tag}{add}"] = compact(S.curve())
            out[f"groups {tag}{add}"], out[f"pairs {tag}{add}"] = compact(group_curve(m + d[at], s, w)), records(pair_table(m + d[at], s, w))
        if mix:  # the same groups with their energies exchanged: numbers, widths and inner structure are kept
            W = []
            for _ in range(WITHIN):
                p = rng.permutation(len(at))
                d = np.zeros(len(names))
                d[at] = m[p] - m
                S = V.scan(np.exp(l + d[g]))
                W.append(S.curve() if S is not None else np.full(len(KG), np.nan))
            out["within"], out["covered"] = compact(np.array(W)[:, ::SUB]), len(x) / full
    return out


def known_errors():
    """Rows with measured energies of all lists examined before, and the shrink factors"""
    T = rows()
    c = np.clip(neighbours(T), -.5, .5)
    f = T.found.fillna(0).to_numpy(float)
    k = np.array([charge_class(q) for q in T.charge])
    return T, c, f / (f + 2), k, T.ln_measured.to_numpy(float) - np.log(T["HF lines"].to_numpy(float) * CM)


def corrections(name, names, known):
    """Neighbour correction of ln E for the groups of an ion; nothing of its own element is used"""
    from model import ion
    T, c, w, k, y = known
    Z, N = ion(name)
    m = T.Z.to_numpy() != Z
    e = np.full(len(names), np.nan)
    for a in (list(names), [">".join(n.split(">")[::-1]) for n in names]):  # the lower configuration may differ between ions
        q = pd.DataFrame(dict(electrons=N, array=a, Z=Z, charge=Z - N))
        e = np.where(np.isfinite(e), e, neighbours(q, T[m]))
    return shrink(y[m], c[m], w[m], k[m], T.Z.to_numpy()[m], leave=False).get(charge_class(Z - N), 0.) * np.nan_to_num(np.clip(e, -.5, .5))


def predict_one(job):
    name, L = job
    return name, curves(name, L, predict_one.known, np.random.default_rng([31, int.from_bytes(name.encode(), "big") % 2 ** 61]))


# --------------------------------------------------------------- comparison
def judge(obs, pred, info, draws=DRAWS):
    """obs: name -> Scan of the measured levels; pred: name -> curves(); info: electrons, charge per name"""
    from agreement import matrix
    N = [n for n in obs if n in pred]
    n = len(N)
    seq, q = np.array([info[a][0] for a in N]), np.array([info[a][1] for a in N])
    k, R = np.array([obs[a].k for a in N]), np.array([obs[a].R for a in N])
    D = np.array([obs[a].curve() for a in N])
    P = exchange(seq, q, np.random.default_rng(8), draws)
    lows = np.array([kmin(r) for r in R])
    klass = np.array([charge_class(c) for c in q])
    out, tab = dict(ions=n, sequences=int(len(np.unique(seq)))), pd.DataFrame(dict(spectrum=N, electrons=seq, charge=q, lines=[obs[a].N for a in N], R=R, k=k))

    def chance(M):
        """Own value against exchanged sequences; one sequence counts as one"""
        d, z = np.diag(M), M[np.arange(n)[None], P]
        return dict(value=float(np.nanmean(d)), chance=float(np.nanmean(z)), sd=float(np.nanmean(z, 1).std()), p=float((np.sum(np.nanmean(z, 1) >= np.nanmean(d) - 1e-12) + 1) / (draws + 1)))

    for rule in RULES:
        o = {}
        if rule.startswith("pairs"):
            K = np.full((n, n), np.nan)
            for j, a in enumerate(N):
                t = pred[a][rule]
                if len(t):
                    i = by_length(t[:, 0], t[:, 5], lows)
                    K[:, j] = np.where(i >= 0, t[i, 0], np.nan)
                    if i[j] >= 0:
                        tab.loc[j, [f"n, {rule}", f"q, {rule}"]] = t[i[j], 1], np.exp(t[i[j], 2])
        else:
            C = np.array([pred[a][rule] for a in N], float)
            C[~np.isfinite(C)] = 0
            K = np.empty((n, n))
            for j in range(n):
                i = by_length(KG, C[j], lows)
                K[:, j] = np.where(i >= 0, KG[i], np.nan)
            M = matrix(D, np.array([pred[a][rule] for a in N], float))
            o["curve"] = chance(M)
            tab[f"match, {rule}"] = np.diag(M)
        for t, tol in (("k within 3%", .03), ("k within 10%", .1)):
            H = (np.abs(np.log(K / k[:, None])) < tol).astype(float)
            o[t] = chance(H)
            o[t]["by charge"] = {f"{CLASSES[c]}+": [int((klass == c).sum()), round(float(np.diag(H)[klass == c].mean()), 3)] for c in np.unique(klass)}
        tab[f"k, {rule}"] = np.diag(K)
        # frequency ratios of all pairs of ions from different sequences
        u = np.triu_indices(n, 1)
        u = tuple(a[seq[u[0]] != seq[u[1]]] for a in u)
        a, b = np.log(k), np.log(np.diag(K))
        d = np.abs((a[u[0]] - a[u[1]]) - (b[u[0]] - b[u[1]]))
        o["ratios of k within 3%"] = float((d < .03).mean())
        ok = np.isfinite(b)
        o["correlation of ln k"] = float(np.corrcoef(a[ok], b[ok])[0, 1])
        z = np.array([np.corrcoef(a[ok], np.nan_to_num(b, nan=np.nanmean(b))[p][ok])[0, 1] for p in P[:2000]])
        o["correlation of ln k, p"] = float((np.sum(z >= o["correlation of ln k"]) + 1) / 2001)
        o["ions with a prediction"] = int(np.isfinite(np.diag(K)).sum())
        out[rule] = o
    # own energies against exchanged energies inside the same ion
    A = np.array([np.diag(matrix(D[[i], ::SUB].repeat(WITHIN, 0), pred[a]["within"], 1)) for i, a in enumerate(N)])
    own = tab[f"match, {MAIN}"].to_numpy()
    diff = own - np.nanmean(A, 1)
    U = np.unique(seq)
    s = np.array([np.nansum(diff[seq == u]) for u in U])
    g = np.random.default_rng(9)
    z = (g.choice([-1, 1], (draws, len(U))) * s).sum(1)
    out["energies inside the ion"] = dict(value=float(np.nanmean(own)), exchanged=float(np.nanmean(A)), p=float((np.sum(z >= s.sum()) + 1) / (draws + 1)))
    return out, tab


def show(o):
    for k, v in o.items():
        if isinstance(v, dict) and "k within 3%" in v:
            print(f"{k:24s}", *(f"{t}: {v[t]['value']:.3f} / {v[t]['chance']:.3f} p {v[t]['p']:.5f};" for t in ("k within 3%", "k within 10%", "curve") if t in v), f"r(ln k) {v['correlation of ln k']:.2f}")
            print(" " * 24, v["k within 3%"]["by charge"])
        else:
            print(k, v)


# -------------------------------------------------------------- development
def develop_one(job):
    name, group = job
    try:
        L = V.from_lines(name, group)
        if len(L) < LEAST:
            return name, None, None
        x, g, _ = V.observed(L)
        S = V.scan(x[V.visible(x, g)]) if len(x) else None
        if S is None:
            return name, None, None
        f = CACHE / f"theory_{name}.pkl"
        if not f.exists():
            q = predict_one((name, L.drop(columns="e")))[1]
            f.write_bytes(pickle.dumps(q))
        return name, (S.k, S.R, S.N, S.curve()), pickle.loads(f.read_bytes())
    except KeyError:
        return name, None, None


def copies(names, curves_of, info):
    """Rival without theory: the measured curve of the nearest known ion of another element with the same number of electrons"""
    out = {}
    for n in names:
        e, q = info[n]
        c = sorted((abs(info[m][1] - q), m) for m in curves_of if info[m][0] == e and info[m][1] != q)
        out[n] = curves_of[c[0][1]] if c and c[0][0] <= 8 else np.full(len(KG), np.nan, np.float32)
    return out


def known_one(job):
    """Curve of the complete list from the levels that occur in a line list"""
    try:
        L = V.from_lines(*job)
        if len(L) < LEAST:
            return None
        x, g, _ = V.observed(L)
        S = V.scan(x[V.visible(x, g)]) if len(x) else None
        return None if S is None else (job[0], S.curve())
    except KeyError:
        return None


def known_curves(workers):
    """Complete lists of all ions examined before; the source of the rival without theory"""
    f = CACHE / "known_curves.npz"
    if not f.exists():
        T = table()
        T = T[T.scanned.astype(str) == "True"]
        with ProcessPoolExecutor(workers) as ex:
            np.savez_compressed(f, **dict(q for q in ex.map(known_one, zip(T.spectrum, T.set), chunksize=4) if q))
    z = np.load(f)
    return {n: z[n] for n in z.files}


class Seen:
    def __init__(self, k, R, N, c):
        self.k, self.R, self.N, self.c = k, R, N, c

    def curve(self):
        return self.c


def develop(workers=3):
    from model import ion
    predict_one.known = known_errors()
    T = table()
    T = T[(T.scanned.astype(str) == "True")].sort_values("usable")
    q, t = [], time.time()
    with ProcessPoolExecutor(workers) as ex:
        for i, r in enumerate(ex.map(develop_one, zip(T.spectrum, T.set))):
            if r[1] is not None and r[2] is not None:
                q.append(r)
            if i % 50 == 0:
                print(i, r[0], len(q), round(time.time() - t), "s", flush=True)
    obs, pred = {n: Seen(*a) for n, a, _ in q}, {n: b for n, _, b in q}
    info = {n: (ion(n)[1], ion(n)[0] - ion(n)[1]) for n in obs}
    known = known_curves(workers)
    info |= {n: (ion(n)[1], ion(n)[0] - ion(n)[1]) for n in known}
    for n, c in copies(obs, known, info).items():
        pred[n]["copy"] = c
    o, t = judge(obs, pred, info, 2000)
    (PC / "results" / "development.json").write_text(json.dumps(o, indent=1) + "\n")
    t.to_csv(LV / "development.csv", index=False, float_format="%.6g")
    show(o)


# --------------------------------------------------------------- blind test
def candidates():
    """Ions with levels and without a scanned line list. Closed: the 108 open predictions"""
    from fs_data import ionization
    I = ionization()
    T = table()
    scanned = set(T.spectrum[T.scanned.astype(str) == "True"]) | set(pd.read_csv(CT / "spectra.csv").spectrum)
    listed = set(T.spectrum)
    closed = set(pd.read_csv(SL / "predictions" / "open.csv").ion)
    H = pd.read_csv(LV / "holdings.csv").drop_duplicates("spectrum")
    H = H[(H.levels >= LEAST) & H.spectrum.isin(I) & ~H.spectrum.isin(scanned | closed)]
    return [dict(ion=n, levels=int(c), list="too small" if n in listed else "none") for n, c in zip(H.spectrum, H.levels)]


def freeze():
    C = candidates()
    RULE.write_text(json.dumps(dict(frozen=datetime.now(timezone.utc).isoformat(timespec="seconds"), ions=C, code_sha256={f: sha(PC / f) for f in CODE}, theory_sha256={f: sha(SL / f) for f in ("atom.py", "terms.py", "terms.cpp", "model.py", "candidates.py", "agreement.py")},
                                    known_sha256={str(p.relative_to(PC.parent)): sha(p) for p in (CT / "arrays.csv.gz", CT / "results" / "unused.csv", PC / "rest" / "groups.csv")}), indent=1) + "\n")
    print(len(C), "ions;", sum(q["list"] == "none" for q in C), "without any line list")


def fetch():
    assert committed(RULE) and committed(PC / "PROTOCOL.md"), "commit the rule first"
    RAW.mkdir(parents=True, exist_ok=True)
    M = json.loads(MANIFEST.read_text()) if MANIFEST.exists() else {}
    for q in json.loads(RULE.read_text())["ions"]:
        n = q["ion"]
        if n in M:
            continue
        for t in range(4):
            r = subprocess.run(["curl", "-s", "-m", "100", URL.format(s=n.replace("_", "+"))], capture_output=True)
            if r.returncode == 0 and r.stdout[:13] == b"Configuration":
                break
            time.sleep(3 * (t + 1))
        else:
            print("failed", n, r.returncode, len(r.stdout), flush=True)
            continue
        with open(RAW / f"{n}.tsv.gz", "wb") as g, gzip.GzipFile(fileobj=g, mode="wb", mtime=0, filename="") as z:
            z.write(r.stdout)
        M[n] = dict(rows=r.stdout.count(b"\n") - 1, sha256=hashlib.sha256(r.stdout).hexdigest(), retrieved=datetime.now(timezone.utc).isoformat(timespec="seconds"))
        MANIFEST.write_text(json.dumps(M, indent=1) + "\n")
        time.sleep(.4)
    print("have", len(M))


def levels(name, energies=False, calculated=False):
    """Levels of a NIST table. Without energies unless asked. Brackets and additions (calculated or uncertain values) are left out unless calculated"""
    c = ["Configuration", "Term", "J", "Prefix", "Suffix"] + ["Level (cm-1)"] * energies
    L = pd.read_csv(io.BytesIO(gzip.open(RAW / f"{name}.tsv.gz").read()), sep="\t", index_col=False, usecols=c, dtype=str, keep_default_na=False)
    if not calculated:
        L = L[(L.Prefix.str.strip() == "") & (L.Suffix.str.strip() == "")]
    L = L.rename(columns={"Configuration": "c", "Term": "t", "Level (cm-1)": "e"}).apply(lambda s: s.str.strip())
    if energies:
        L["e"] = L.e.str.replace(" ", "")
    return V.tidy(L.drop(columns=["Prefix", "Suffix"]), name)


def predict_ion(job):
    name, calculated = job
    try:
        L = levels(name, calculated=calculated)
        if len(L) < LEAST:
            return name, f"{len(L)} usable levels"
        q = predict_one((name, L))[1]
        return name, "theory covers less than half of the lines, one group, or a list too small" if q is None else q
    except Exception as e:
        return name, f"{type(e).__name__}: {e}"[:120]


def predict(workers):
    assert committed(RULE) and committed(MANIFEST), "commit the rule and the manifest first"
    rule = json.loads(RULE.read_text())
    assert all(sha(PC / f) == h for f, h in rule["code_sha256"].items()), "code differs from the frozen version"
    predict_one.known = known_errors()
    M, Z, log = json.loads(MANIFEST.read_text()), {}, {}
    with ProcessPoolExecutor(workers) as ex:
        for cal in (False, True):
            tag = "+calculated" if cal else ""
            for n, q in ex.map(predict_ion, [(n, cal) for n in M]):
                if isinstance(q, str):
                    log[n + tag] = q
                    continue
                log[n + tag] = dict(k=float(KG[np.nanargmax(q[MAIN])]), covered=round(float(q["covered"]), 3))
                Z |= {f"{n}{tag}~{a}": np.asarray(v) for a, v in q.items()}
    from model import ion
    known = known_curves(workers)
    N = {f.split("~")[0] for f in Z}
    info = {n: (ion(n.split("+")[0])[1], ion(n.split("+")[0])[0] - ion(n.split("+")[0])[1]) for n in N | set(known)}
    Z |= {f"{n}~copy": compact(c) for n, c in copies(N, known, info).items()}
    np.savez_compressed(PRED, **Z)
    (LV / "predictions.json").write_text(json.dumps(dict(frozen=datetime.now(timezone.utc).isoformat(timespec="seconds"), manifest_sha256=sha(MANIFEST), rule_sha256=sha(RULE), predictions_sha256=sha(PRED), ions=log), indent=1) + "\n")
    print({t: sum(isinstance(v, dict) and (("+" in n) == t) for n, v in log.items()) for t in (False, True)}, "predicted")


def holm(p):
    o, out, m = np.argsort(p), np.empty(len(p)), 0.
    for i, j in enumerate(o):
        m = max(m, min(1., (len(p) - i) * p[j]))
        out[j] = m
    return out


def evaluate():
    from model import ion
    J = json.loads((LV / "predictions.json").read_text())
    assert committed(PRED) and committed(LV / "predictions.json") and sha(PRED) == J["predictions_sha256"], "commit the predictions first"
    z = np.load(PRED)
    pred = {}
    for f in z.files:
        n, a = f.split("~")
        pred.setdefault(n, {})[a] = z[f]
    out, tabs = {}, []
    kind = {q["ion"]: q["list"] for q in json.loads(RULE.read_text())["ions"]}
    for cal in (False, True):
        obs = {}
        for n in pred:
            if n.endswith("+calculated") != cal:
                continue
            a = n.split("+")[0]
            x, g, _ = V.observed(levels(a, True, cal))
            S = V.scan(x[V.visible(x, g)])
            if S is not None:
                obs[n] = Seen(S.k, S.R, S.N, S.curve())
        info = {n: (ion(n.split("+")[0])[1], ion(n.split("+")[0])[0] - ion(n.split("+")[0])[1]) for n in obs}
        o, t = judge(obs, pred, info)
        t["calculated levels too"], t["line list"] = cal, [kind[n.split("+")[0]] for n in t.spectrum]
        tabs.append(t)
        out["with calculated levels" if cal else "measured levels"] = o
        if not cal:
            none = {n: s for n, s in obs.items() if kind[n] == "none"}
            if len(none) >= 10:
                out["measured levels, no line list"] = judge(none, pred, info)[0]
    o, t = out["measured levels"], tabs[0]
    d = (t[f"match, {MAIN}"] - t["match, lines single"]).to_numpy()
    s = pd.Series(d).groupby(t.electrons.to_numpy()).sum().to_numpy()
    f = (np.random.default_rng(3).choice([-1, 1], (DRAWS, len(s))) * s).sum(1)
    a, b = o[MAIN], o["pairs mixed"]
    E = {"T1 curve of the calculated lines": a["curve"], "T2 k of the calculated lines within 3%": a["k within 3%"], "T3 one ratio and one integer: k within 3%": b["k within 3%"], "T4 all groups together: k within 3%": o["groups mixed"]["k within 3%"],
         "T5 own energies against exchanged energies inside the ion": o["energies inside the ion"], "T6 frequency ratios between ions": dict(value=a["correlation of ln k"], p=a["correlation of ln k, p"]), "T7 mixing of configurations improves the curve": dict(value=float(np.nanmean(d)), p=float((np.sum(f >= s.sum()) + 1) / (DRAWS + 1)))}
    for (k, v), p in zip(E.items(), holm(np.array([v["p"] for v in E.values()]))):
        E[k] = {i: j for i, j in v.items() if i != "by charge"} | dict(p_corrected=float(p), passed=bool(p < .05))
    out["endpoints"] = E
    out["changed_after_freeze"] = [f for f, h in json.loads(RULE.read_text())["code_sha256"].items() if sha(PC / f) != h]
    (PC / "results" / "blind.json").write_text(json.dumps(out, indent=1) + "\n")
    pd.concat(tabs).to_csv(LV / "blind.csv", index=False, float_format="%.6g")
    for k, v in E.items():
        print(k, v)
    for k in ("measured levels", "measured levels, no line list", "with calculated levels"):
        if k in out:
            print("==", k)
            show(out[k])


if __name__ == "__main__":
    a = sys.argv[1:]
    {"develop": lambda: develop(int(a[1]) if len(a) > 1 else 3), "freeze": lambda: freeze(), "fetch": lambda: fetch(), "predict": lambda: predict(int(a[1]) if len(a) > 1 else 3), "evaluate": lambda: evaluate()}[a[0]]()
