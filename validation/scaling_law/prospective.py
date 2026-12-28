"""The frozen test on NIST lists that nobody has opened. See PROTOCOL.md.

python prospective.py properties [workers]  ground states of the unseen ions (no list needed)
python prospective.py freeze                tier A predictions and the constants of all laws -> predictions/tier_a.json, predictions/curves_a.npz
python prospective.py fetch                 downloads the lists; refuses unless tier A is committed
python prospective.py labels [workers]      tier B predictions; reads the configuration names, not the positions; refuses unless tier A is committed
python prospective.py evaluate              one evaluation; refuses unless tier B is committed -> prospective.json, prospective.csv
"""
import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import csv
import gzip
import hashlib
import io
import json
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone

import numpy as np
import pandas as pd

from observed_theory import full, trimmed
from transfer import OUT as TRANSFER
from transfer import unseen
from model import FS, SL, ion, labels, predict, select
import fs_engine as F
from agreement import matrix, test
from candidates import BB, BETA, K1, KC, KG, TAU, Curves, Data, Harmonics, Points, Regression, array_curve, build, comb, hf_energy, rydberg_energy, slater_energy, table
from thin import COPIES, short, transferred, weights

PRE, RAW, OUT = SL / "predictions", SL / "prospective" / "raw", SL
MANIFEST, UNSEEN_GROUND = SL / "prospective" / "manifest.json", SL / "ground_unseen.csv"
MIN_LINES, MIN_RANGE = 50, .3
HELD_BEFORE = {"Nb_II", "Nd_I", "Pd_I", "Pd_II", "Sm_I", "Ta_II"}  # downloaded in an earlier study of this repository
HELD_ELEMENTS = {"Ti", "Cr", "Mn", "Fe", "Co", "Ni"}  # part of the lines of every stage is in data/<element>_lines.csv


def strict(n):
    """No line of this list was ever in the repository."""
    return n not in HELD_BEFORE and n.split("_")[0] not in HELD_ELEMENTS


def group(charge):
    return "0-1" if charge <= 1 else "2+"


def committed(path):
    """The file is in the last commit, unchanged."""
    r = lambda *a: subprocess.run(["git", *a], cwd=SL, capture_output=True, text=True)
    return bool(r("log", "-1", "--format=%H", "--", str(path)).stdout.strip()) and r("diff", "--quiet", "HEAD", "--", str(path)).returncode == 0


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def theory_curve(x):
    """Curve on KG and best k of a theoretical list."""
    x = trimmed(np.unique(x))
    if len(x) < 20 or np.log(x[-1] / x[0]) < MIN_RANGE:
        return None
    S = F.Spectrum("theory", x)
    return full(S), S.k, S.R


def score(c):
    c = np.nan_to_num(np.asarray(c, float))
    return c / c.max()


class New(Data):
    """Spectra outside the survey: p0 is the distribution of k over the survey, seen as short lists (thin.py)."""

    def __init__(self, T, k, seen_k):
        self.T, self.n, self.fold = T, len(T), np.zeros(len(T), int)
        self.kmin = np.maximum(KG[0], 6 * np.pi / T.length.to_numpy())
        q = np.asarray(seen_k, float)
        p = (np.exp(-((KC[:, None] - q[None]) / 4) ** 2 / 2) + np.exp(-((KC[:, None] - (2 * KG[-1] - q)[None]) / 4) ** 2 / 2)).sum(1) + 1e-3 * len(q)
        p = np.where(KC[None] >= self.kmin[:, None] - .07, p[None], 0)
        self.P0 = p / p.sum(1, keepdims=True)
        self.set(k)


def density(p0, s, b):
    """p0 exp(b s), normalized, on KC."""
    p = p0 * np.exp(b * s[::4])
    return p / p.sum()


def region(p, share):
    """Smallest set of k that holds `share` of p, as intervals."""
    o = np.argsort(-p)
    m = np.zeros(len(p), bool)
    m[o[: int(np.searchsorted(p[o].cumsum(), share)) + 1]] = True
    e = np.flatnonzero(np.diff(np.r_[False, m, False].astype(int)))
    h = (KC[1] - KC[0]) / 2
    return [[round(float(KC[a] - h), 2), round(float(KC[b - 1] + h), 2)] for a, b in zip(e[::2], e[1::2])], m


# ------------------------------------------------------------------- before any list is opened
def properties(workers):
    from ground import one, table as ions
    I = ions()
    N = [n for n in unseen() if n in I]
    with ProcessPoolExecutor(workers) as ex:
        G = pd.DataFrame(list(ex.map(one, N)))
    P = pd.DataFrame([dict(spectrum=n, Z=I[n]["Z"], charge=I[n]["charge"], stage=I[n]["charge"] + 1, electrons=I[n]["Z"] - I[n]["charge"], ionization_energy=I[n]["ie"], catalogued=unseen()[n]) for n in N])
    P.merge(G.drop(columns=["configuration"]), on="spectrum", how="left").to_csv(UNSEEN_GROUND, index=False, float_format="%.7g")
    print(len(P), "ions;", int((G.problem != "").sum()), "without a ground state")


def frozen_laws():
    """Constants of every law, written out so that the law can be applied to other spectra. Weights and widths are those that do best on
    the survey thinned to short lists; a law that uses the k of neighbours or a regression takes the k of the full lists."""
    Q, k, T = short()
    D, whole = Data(Q, k, Q.row.to_numpy()), Data(T, T.k, np.arange(len(T)))  # p0 for every spectrum from all the others
    out = {}
    for name, (law, _, kind) in build(T).items():
        r = dict(kind=kind)
        if isinstance(law, Curves):
            b, G, _, _ = weights(comb(Q.length) if name.startswith("WCT: whole turns") else law.S)
            t = G.sum(1) / COPIES
            r |= dict(form="curve", b=float(BETA[t.argmax()]), gain_seen=float(t.max()), b_by_charge=b)
        elif isinstance(law, Harmonics):
            t = law.gains(D).sum(1) / COPIES
            i = int(t.argmax())
            r |= dict(form="harmonics", b=float(BB[i // 400]), k1=float(K1[i % 400]), gain_seen=float(t[i]))
        else:
            if isinstance(law, Regression):
                H = regression(law.cols, T, T.k)["k"][None][:, Q.row]
            elif name.startswith("same k"):
                H = np.atleast_2d(law.hats(whole))[:, Q.row]
            else:
                H = np.atleast_2d(law.hats(D))
            t = Points(lambda _: H).gains(D).sum(1) / COPIES
            i, m = int(t.argmax()), len(H)
            block, j = i // m, i % m
            r |= dict(form="point", tau=float(TAU[block // len(BB)]), b=float(BB[block % len(BB)]), gain_seen=float(t[i]), **explicit(name, law, T, j))
        out[name] = r
    return out


def explicit(name, law, T, j):
    """The chosen setting of a law that names one k, as a formula."""
    if name.startswith("WCT: 4 pi"):
        return dict(rule="constant", k=float(4 * np.pi / np.log(1.5)))
    if name.startswith("scale invariance"):
        return dict(rule="constant", k=float(np.geomspace(8, 78, 160)[j]))
    if name.startswith("coverage"):
        return dict(rule="over_length", c=float(np.geomspace(19, 420, 160)[j]))
    if isinstance(law, Regression):
        h = regression(law.cols, T, T.k)
        return dict(rule="regression", columns=law.cols, coefficients=h["coefficients"])
    if name.startswith("power law"):
        col = law.hats.__closure__[0].cell_contents
        a, s = np.meshgrid(np.geomspace(10, 78, 24), np.linspace(-1.5, 1.5, 21))
        return dict(rule="power", column=col, k=float(a.ravel()[j]), exponent=float(s.ravel()[j]), centre=float(np.nanmedian(np.log(np.maximum(T[col].to_numpy(float), 1e-9)))))
    return dict(rule="neighbour", key="electrons" if "isoelectronic" in name else "Z", near="Z" if "isoelectronic" in name else "charge")


def regression(cols, T, k):
    """ln k = a + sum b_i ln x_i on the whole survey (same mixture fit as in candidates.py)."""
    X = np.column_stack([np.ones(len(T))] + [np.log(np.maximum(T[c].to_numpy(float), 1e-9)) for c in cols])
    X = np.where(np.isfinite(X), X, 0)
    y, w = np.log(np.asarray(k, float)), np.ones(len(T))
    for _ in range(15):
        q = np.sqrt(w)[:, None]
        b = np.linalg.lstsq(X * q, y * q[:, 0], rcond=None)[0]
        r = y - X @ b
        s = max(.05, float(np.sqrt((w * r * r).sum() / w.sum())))
        p = np.exp(-r * r / 2 / s / s) / s / 2.5066
        w = p / (p + .5)
    return dict(k=np.exp(X @ b), coefficients=[float(v) for v in b])


def named_k(r, T, S):
    """k that a frozen law names for the spectra of table T; S is the survey."""
    if r["rule"] == "constant":
        return np.full(len(T), r["k"])
    if r["rule"] == "over_length":
        return r["c"] / T.length.to_numpy()
    if r["rule"] == "power":
        return r["k"] * np.exp(r["exponent"] * (np.log(np.maximum(T[r["column"]].to_numpy(float), 1e-9)) - r["centre"]))
    if r["rule"] == "regression":
        X = np.column_stack([np.ones(len(T))] + [np.log(np.maximum(T[c].to_numpy(float), 1e-9)) for c in r["columns"]])
        return np.exp(np.where(np.isfinite(X), X, 0) @ np.array(r["coefficients"]))
    h = np.full(len(T), np.nan)
    for i, (a, z) in enumerate(zip(T[r["key"]], T[r["near"]])):
        q = S[(S[r["key"]] == a)]
        d = (q[r["near"]] - z).abs()
        if len(q) and d.min() <= 2:
            h[i] = np.exp(np.log(q.k[d == d.min()]).mean())
    return h


def freeze():
    from fs_data import ionization
    PRE.mkdir(exist_ok=True)
    I, U = ionization(), unseen()
    _, seen_k, T = short()
    laws = frozen_laws()
    B = {how: weights(transferred(T, how))[0] for how in ("neighbour", "rule")}
    rows, C = {}, {}
    for n in U:
        f = TRANSFER / f"{n}.npz"
        if not f.exists():
            continue
        z = np.load(f)
        if str(z["source"]) == "rule" and int(z["available"]) < int(z["lines"]):
            continue  # the two arrays cannot fill the list: the rule says nothing
        q = theory_curve(z["x"])
        if q is None:
            continue
        c, k, R = q
        charge = I[n]["charge"]
        how = "rule" if str(z["source"]) == "rule" else "neighbour"
        b = B[how][group(charge)]
        D = New(pd.DataFrame(dict(length=[R])), [k], seen_k)
        p = density(D.P0[0], score(c), b)
        rows[n] = dict(strict=strict(n), Z=I[n]["Z"], charge=charge, electrons=I[n]["Z"] - charge, catalogued_lines=int(U[n]), source=str(z["source"]), k=round(k, 3), recurrence_ratio=round(float(np.exp(2 * np.pi / k)), 5), b=b, k68=region(p, .68)[0], k90=region(p, .90)[0])
        C[n] = c
    np.savez_compressed(PRE / "curves_a.npz", **C)
    code = {f: sha(SL / f) for f in ("atom.py", "terms.py", "terms.cpp", "model.py", "transfer.py", "observed_theory.py", "agreement.py", "candidates.py", "thin.py", "prospective.py", "PROTOCOL.md")}
    survey = {f: sha(FS / f) for f in ("fs_engine.py", "fs_data.py", "ranking.csv")} | {"thinned.npz": sha(SL / "thinned.npz")}
    (PRE / "tier_a.json").write_text(json.dumps(dict(frozen=datetime.now(timezone.utc).isoformat(timespec="seconds"), unseen_lists=len(U), predicted=len(rows), code_sha256=code, survey_sha256=survey, curves_sha256=sha(PRE / "curves_a.npz"), weights=B, laws=laws, predictions=rows), indent=1) + "\n")
    print(len(U), "lists;", sum(map(strict, U)), "never held;", len(rows), "predicted;", sum(r["strict"] for r in rows.values()), "of them never held;", sum(r["source"] == "rule" for r in rows.values()), "by the d-shell rule")


# ------------------------------------------------------------------- the lists
def fetch():
    sys.path.insert(0, str(FS))
    from fetch import URL
    assert committed(PRE / "tier_a.json") and committed(PRE / "curves_a.npz"), "commit the tier A predictions first"
    RAW.mkdir(parents=True, exist_ok=True)
    f = MANIFEST
    M = json.loads(f.read_text()) if f.exists() else {}
    for n, c in unseen().items():
        if n in M:
            continue
        u = URL.format(s=n.replace("_", "+"), lo="")
        for t in range(5):
            r = subprocess.run(["curl", "-s", "-m", "170", u], capture_output=True)
            if r.returncode == 0 and b"wl_" in r.stdout[:300]:
                break
            time.sleep(4 * (t + 1))
        else:
            print("failed", n, r.returncode, flush=True)
            continue
        with open(RAW / f"{n}.csv.gz", "wb") as g, gzip.GzipFile(fileobj=g, mode="wb", mtime=0, filename="") as z:
            z.write(r.stdout)
        M[n] = dict(catalogued=int(c), bytes=len(r.stdout), sha256=hashlib.sha256(r.stdout).hexdigest(), retrieved=datetime.now(timezone.utc).isoformat(timespec="seconds"), url=u)
        f.write_text(json.dumps(M, indent=1) + "\n")
        time.sleep(.5)
    print("have", len(M), "of", len(unseen()))


def names_only(n):
    """The two configuration columns of a raw list, nothing else."""
    R = csv.reader(io.TextIOWrapper(gzip.open(RAW / f"{n}.csv.gz"), encoding="utf-8", errors="replace"))
    h = next(R)
    i, k = h.index("conf_i") if "conf_i" in h else None, h.index("conf_k") if "conf_k" in h else None
    clean = lambda s: s.strip('="[]() ') if s.startswith("=") else s.strip().strip('"')
    if i is None or k is None:
        return None
    return pd.DataFrame([(clean(r[i]), clean(r[k])) for r in R if len(r) > max(i, k) and r[i] != "conf_i"], columns=["conf_i", "conf_k"])


def tier_b(n):
    try:
        L = names_only(n)
        if L is None or not len(L):
            return n, None
        c, share = labels(n, L)
        if share < .5:
            return n, None
        d = predict(*ion(n), c)
        if d is None or share * d["covered"] < .5:
            return n, None
        q = theory_curve(d["x"][select(d)])
        if q is None:
            return n, None
        i = select(d)
        l, a, t = np.log(d["x"][i]), d["array"][i], d["table"]
        m = [l[a == int(r)] for r in t[:, 0]]
        return n, dict(curve=q[0], k=q[1], R=q[2], share=share * d["covered"], arrays=d["arrays"], table=t, moments=np.array([[v.mean() if len(v) else np.nan, v.std() if len(v) else np.nan, w] for v, w in zip(m, t[:, 1])]))
    except Exception as e:
        return n, f"{type(e).__name__}: {e}"[:150]


def label_predictions(workers):
    assert committed(PRE / "tier_a.json"), "commit the tier A predictions first"
    M = json.loads(MANIFEST.read_text())
    A = json.loads((PRE / "tier_a.json").read_text())["laws"]["lines, Hartree-Fock, counts per array"]
    seen_k, C, rows, bad = short()[1], {}, {}, {}
    with ProcessPoolExecutor(workers) as ex:
        for n, d in ex.map(tier_b, M):
            if isinstance(d, str):
                bad[n] = d
            elif d:
                charge = ion(n)[0] - ion(n)[1]
                b = A["b_by_charge"][group(charge)]
                p = density(New(pd.DataFrame(dict(length=[d["R"]])), [d["k"]], seen_k).P0[0], score(d["curve"]), b)
                C |= {n: d["curve"], f"{n}~moments": d["moments"], f"{n}~table": d["table"], f"{n}~arrays": np.array([str(a) for a in d["arrays"]])}
                rows[n] = dict(strict=strict(n), charge=charge, arrays=len(d["table"]), share=round(d["share"], 3), k=round(d["k"], 3), recurrence_ratio=round(float(np.exp(2 * np.pi / d["k"])), 5), b=b, k68=region(p, .68)[0], k90=region(p, .90)[0])
                print(n, round(d["k"], 2), flush=True)
    np.savez_compressed(PRE / "curves_b.npz", **C)
    (PRE / "tier_b.json").write_text(json.dumps(dict(frozen=datetime.now(timezone.utc).isoformat(timespec="seconds"), lists=len(M), predicted=len(rows), errors=bad, curves_sha256=sha(PRE / "curves_b.npz"), manifest_sha256=sha(MANIFEST), predictions=rows), indent=1) + "\n")
    print(len(rows), "predicted;", len(bad), "errors", bad)


# ------------------------------------------------------------------- evaluation
def observed(n):
    """Clean list of a new spectrum by the survey's rules, its scan, and the match of 20 smooth lists with the same envelope."""
    import fs_data
    fs_data.raw, keep = lambda name: read_raw(name), fs_data.raw
    try:
        x = fs_data.lines(n)[0]["wavenumber_cm"].to_numpy()
    finally:
        fs_data.raw = keep
    if len(x) < MIN_LINES or np.log(x[-1] / x[0]) < MIN_RANGE:
        return n, dict(lines=len(x), range=float(np.log(x[-1] / x[0])) if len(x) > 1 else 0.0)
    S = F.Spectrum(n, x)
    Y = F.gen(n, 50).poisson(S.base, (20, S.n)).astype(float)
    E = np.where(np.isfinite(v := S.curve(F.MAIN, Y)), v, 0)
    env = np.full((20, len(KG)), np.nan, np.float32)
    env[:, len(KG) - len(S.K):] = E
    return n, dict(lines=len(x), range=S.R, k=S.k, A=S.A, phi=S.phi, height=S.obs, curve=full(S), envelope=env)


def read_raw(name):
    import fs_data
    L = fs_data.etv.canon.read_nist_csv(RAW / f"{name}.csv.gz")
    L = L[~L["wn(cm-1)"].astype(str).str.startswith("wn(")] if "wn(cm-1)" in L else L.assign(**{"wn(cm-1)": ""})
    for c in fs_data.TEXT:
        if c not in L:
            L[c] = ""
    return L.astype(object).fillna("").reset_index(drop=True)


def signflip(d, g, n=20000):
    d = np.asarray(d, float)
    z = (g.choice([-1.0, 1.0], (n, len(d))) @ d) / len(d)
    return dict(mean=float(d.mean()), p=float((np.sum(z >= d.mean()) + 1) / (n + 1)))


def judge(names, O, C, P, seen_k, g):
    """Every endpoint for one tier."""
    M = matrix([O[n]["curve"] for n in names], [C[n] for n in names])
    out, own = dict(match=test(M, g)), np.diag(M)
    env = np.array([np.mean(matrix(O[n]["envelope"], [C[n]])[:, 0]) for n in names])
    out["match_beyond_envelope"] = signflip(own - env, g) | dict(envelope=float(env.mean()))
    T = pd.DataFrame(dict(length=[O[n]["range"] for n in names]))
    k = np.array([O[n]["k"] for n in names])
    D = New(T, k, seen_k)
    S = np.array([score(C[n]) for n in names])
    b = np.array([P[n]["b"] for n in names])
    Z = np.log((D.P0 * np.exp(b[:, None] * S[:, ::4])).sum(1))
    gain = b * S[np.arange(len(names)), D.j] - Z
    z = np.array([(b * S[np.arange(len(names)), (D.set(D.draw(g)), D.j)[1]] - Z).sum() for _ in range(5000)])
    D.set(k)
    out["best_k"] = dict(gain=float(gain.sum()), per_spectrum=float(gain.mean()), p=float((np.sum(z >= gain.sum()) + 1) / 5001))
    kp = np.array([P[n]["k"] for n in names])
    r = np.abs(np.log(k / kp))
    sh = np.array([np.abs(np.log(k / g.permutation(kp))) for _ in range(20000)])
    for t in (.03, .1):
        out["best_k"][f"within_{int(100 * t)}pct"] = dict(share=float((r < t).mean()), shuffled=float((sh < t).mean()), p=float((np.sum((sh < t).mean(1) >= (r < t).mean()) + 1) / 20001))
    inside = {}
    for w in ("k68", "k90"):
        h = np.array([any(a <= v <= c for a, c in P[n][w]) for n, v in zip(names, k)])
        inside[w] = dict(share=float(h.mean()), inside=int(h.sum()), of=len(h))
    out["intervals"] = inside
    from scipy.stats import spearmanr
    ch = np.array([P[n]["charge"] for n in names], float)
    o = spearmanr(ch, own).statistic
    out["match_rises_with_charge"] = dict(rho=float(o), p=float((np.sum([spearmanr(ch, g.permutation(own)).statistic >= o for _ in range(5000)]) + 1) / 5001))
    return out, own, env, gain


def evaluate():
    assert committed(PRE / "tier_b.json") and committed(PRE / "curves_b.npz"), "commit the tier B predictions first"
    A, B = (json.loads((PRE / f"tier_{t}.json").read_text()) for t in "ab")
    CA, CB = np.load(PRE / "curves_a.npz"), np.load(PRE / "curves_b.npz")
    assert sha(PRE / "curves_a.npz") == A["curves_sha256"] and sha(PRE / "curves_b.npz") == B["curves_sha256"]
    changed = [f for f, h in A["code_sha256"].items() if sha(SL / f) != h]
    assert not set(changed) - {"prospective.py"}, f"changed after the freeze: {changed}"  # a repair of this script is allowed but goes on record
    M = json.loads(MANIFEST.read_text())
    with ProcessPoolExecutor(3) as ex:
        O = dict(ex.map(observed, M))
    use = [n for n in O if "k" in O[n]]
    seen, seen_k, g, out = table(), short()[1], np.random.default_rng(20261225), {}
    out["code_changed_after_freeze"] = changed
    out["lists"] = dict(downloaded=len(M), scanned=len(use), too_short=len(M) - len(use), never_held=sum(map(strict, M)), never_held_scanned=sum(map(strict, use)))
    rows = {n: dict(spectrum=n, strict=strict(n), lines=O[n]["lines"], range=O[n]["range"], k=O[n].get("k"), amplitude=O[n].get("A"), phase=O[n].get("phi")) for n in O}
    for tag, J, C in (("tier_a", A, CA), ("tier_b", B, CB)):
        P = J["predictions"]
        nn = [n for n in P if n in use and strict(n)]
        r, own, env, gain = judge(nn, O, {n: C[n] for n in nn}, P, seen_k, g)
        out[tag] = dict(predicted=len(P), tested=len(nn)) | r
        held = [n for n in P if n in use and not strict(n)]  # reported apart, never part of an endpoint
        if len(held) >= 5:
            out[f"{tag}, partly held before"] = dict(tested=len(held)) | judge(held, O, {n: C[n] for n in held}, P, seen_k, g)[0]
        for n, a, b, c in zip(nn, own, env, gain):
            rows[n] |= {f"{tag}_k": P[n]["k"], f"{tag}_match": a, f"{tag}_envelope": b, f"{tag}_gain": c, f"{tag}_in90": any(u <= O[n]["k"] <= v for u, v in P[n]["k90"])}
        if tag == "tier_a":  # description only: the d-shell rule and the neighbours one by one
            for how in ("rule", "neighbour"):
                m = [n for n in nn if (P[n]["source"] == "rule") == (how == "rule")]
                if len(m) >= 5:
                    out[tag][how] = test(matrix([O[n]["curve"] for n in m], [C[n] for n in m]), g)
    out["laws"] = rivals(A["laws"], O, use, CB, seen, seen_k, g)
    (OUT / "prospective.json").write_text(json.dumps(out, indent=1) + "\n")
    pd.DataFrame(rows.values()).to_csv(OUT / "prospective.csv", index=False, float_format="%.5g")
    print(json.dumps(out, indent=1))


def rivals(laws, O, use, CB, seen, seen_k, g, draws=5000):
    """All laws with their frozen constants on the new lists, and with the best b in hindsight."""
    G = pd.read_csv(UNSEEN_GROUND).set_index("spectrum")
    names = [n for n in use if n in G.index and strict(n)]
    T = G.loc[names].reset_index()
    T["length"] = [O[n]["range"] for n in names]
    D = New(T, [O[n]["k"] for n in names], seen_k)
    nothing = np.zeros(len(KG))
    named = lambda f: lambda: np.array([f(n) if n in CB.files else nothing for n in names])
    arrays = lambda energy: named(lambda n: array_curve(n, dict(arrays=CB[f"{n}~arrays"], table=CB[f"{n}~table"]), energy))
    nucleus = 1.2 * (2.5 * T.Z) ** (1 / 3) * 1e-5 / .529177
    cur = {"WCT: whole turns in the range of the list": lambda: comb(T.length), "confinement between shell radii": lambda: comb(2 * np.log(T.radius_largest / T.radius_core)), "confinement between nucleus and atom": lambda: comb(2 * np.log(T.radius_largest / nucleus)),
           "lines, Hartree-Fock, counts per array": named(lambda n: score(CB[n])), "arrays, Hartree-Fock means and widths (closed form)": named(lambda n: closed(CB[f"{n}~moments"])),
           "arrays, Hartree-Fock energies": arrays(hf_energy), "arrays, hydrogen formula": arrays(rydberg_energy), "arrays, Slater screening": arrays(slater_energy)}
    out, true = {}, D.k.copy()
    for name, r in laws.items():
        if r["form"] == "curve":
            if name not in cur:
                continue
            L = Curves(cur[name]())
            table_of = lambda: L.gains(D)
            i = int(np.argmin(np.abs(BETA - r["b"])))
        elif r["form"] == "harmonics":
            L = Harmonics()
            table_of = lambda: L.gains(D)
            i = int(np.argmin(np.abs(BB - r["b"]))) * 400 + int(np.argmin(np.abs(K1 - r["k1"])))
        else:
            h = named_k(r, T, seen)
            L = Points(lambda _: h)
            table_of = lambda: L.gains(D)
            i = int(np.argmin(np.abs(TAU - r["tau"]))) * len(BB) + int(np.argmin(np.abs(BB - r["b"])))
        Q = table_of()
        z, zb = [], []
        for _ in range(draws):
            D.set(D.draw(g))
            q = table_of().sum(1)
            z.append(q[i])
            zb.append(q.max())
        D.set(true)
        t = Q.sum(1)
        out[name] = dict(kind=r["kind"], applies=int(L.applies or 0), frozen_b=r["b"], gain=float(t[i]), p=float((np.sum(np.array(z) >= t[i] - 1e-12) + 1) / (len(z) + 1)), best_in_hindsight=float(t.max()), p_hindsight=float((np.sum(np.array(zb) >= t.max() - 1e-12) + 1) / (len(zb) + 1)))
    return out


def closed(m):
    """The closed form of candidates.gaussian_arrays for one spectrum: rows (mean, width, number of lines)."""
    m = m[np.isfinite(m[:, :2]).all(1)]
    q = F.etv.SIGMA * np.log(10) / 160
    a = (m[:, 2, None] * np.exp(1j * KG[None] * m[:, 0, None] - (KG[None] * m[:, 1, None]) ** 2 / 2)).sum(0)
    s = np.abs(a) ** 2 * (1 - np.exp(-(KG * q) ** 2 / 2)) ** 2
    return s / s.max()


if __name__ == "__main__":
    w = int(sys.argv[2]) if len(sys.argv) > 2 else 2
    dict(properties=lambda: properties(w), freeze=freeze, fetch=fetch, labels=lambda: label_predictions(w), evaluate=evaluate)[sys.argv[1]]()
