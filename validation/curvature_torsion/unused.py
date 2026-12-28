"""Part B of PROTOCOL.md: the frozen test on NIST lists with fewer than 60 lines, which nobody had opened.

python unused.py names              the lists, chosen without any request to NIST -> unused/lists.csv
python unused.py freeze             constants fitted to the lists analysed before, hashes of the code -> unused/rule.json
python unused.py fetch              downloads; refuses unless rule.json and PROTOCOL.md are committed
python unused.py predict [workers]  reads the names of the configurations, no position -> unused/predictions.csv.gz
python unused.py evaluate           once; refuses unless the predictions are committed -> results/unused.json, results/unused.csv
"""
import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import gzip
import hashlib
import json
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone

import numpy as np
import pandas as pd

import arrays
import energies as E
import gaps
from arrays import PRIMARY
from compare import B2, Data, Lists, null_within, two  # before `prospective`, which puts a folder with another compare.py on the path
from geometry import CT, SL

FS, UN = SL.parent / "full_survey", CT / "unused"
RAW, LISTS, RULE, PRED, MANIFEST = UN / "raw", UN / "lists.csv", UN / "rule.json", UN / "predictions.csv.gz", UN / "manifest.json"
SIZE, HF = "size of the orbit", "HF total energy"
# best versions on the lists analysed before, one for every question (energies.json, compare_within.json); "lead": best version of the first freeze
BEST = {"order": "density ground electron", "curve": "density ground rest", "beside HF": "density ground rest all", "beside HF and size": "orbit ground rest all", "lead": "orbit wave rest all"}
MODELS = {"HF": [HF], "HF + geometry": [HF, PRIMARY], "HF + size": [HF, SIZE], "HF + size + geometry": [HF, SIZE, PRIMARY], "size": [SIZE], "size + geometry": [SIZE, PRIMARY], "geometry": [PRIMARY],
          "HF + best": [HF, BEST["beside HF"]], "HF + size + best": [HF, SIZE, BEST["beside HF and size"]], "conventional": E.CONVENTIONAL, "conventional + best": E.CONVENTIONAL + [BEST["beside HF and size"]]}
CODE = ["geometry.py", "gaps.py", "arrays.py", "energies.py", "observed.py", "compare.py", "unused.py", "PROTOCOL.md"]
SEEN = {"Re_II"}  # nine of its wavelengths were seen while the download was repaired (PROTOCOL.md, B5)
LEAST, SCAN = 1, 20  # lines per array; lines in a list whose curve is scanned
RULES = {"R1 two modes of the outermost orbit": "k_two_modes", "R2 two orbitals of the ion": "k_two_orbitals"}  # columns of ions.csv: nothing from any list


def names():
    from fs_data import ionization
    from prospective import HELD_BEFORE, HELD_ELEMENTS
    H = pd.read_csv(FS / "holdings.csv", keep_default_na=False)
    H["name"], I = H.spectrum.str.replace(" ", "_"), ionization()
    H = H[H.lines.between(1, 59)]
    n = {"1 to 59 lines": len(H)}
    H = H[(H.label == H.element) & H.name.isin(I)]
    n["no separate isotope, known ground state"] = len(H)
    H = H[~H.name.isin(set(pd.read_csv(SL / "predictions" / "open.csv").ion))]
    n["no frozen prediction waiting"] = len(H)
    H = H[~H.element.isin(HELD_ELEMENTS) & ~H.name.isin(HELD_BEFORE)]
    n["no line held in this repository"] = len(H)
    H = H[~H.name.isin(SEEN)]
    n["not seen by accident"] = len(H)
    UN.mkdir(exist_ok=True)
    pd.DataFrame(dict(spectrum=H.name, Z=H.Z, charge=[I[x]["charge"] for x in H.name], catalogued=H.lines)).to_csv(LISTS, index=False)
    print(n, "lines:", int(H.lines.sum()))


def design(q, columns):
    """Centred, weighted columns and target of one ion."""
    w = q.w / q.w.sum()
    X = q.P[:, [E.EVERY.index(c) for c in columns]]
    X = np.where(np.isfinite(X), X, np.nanmean(X, 0))
    return X - w @ X, q.y - w @ q.y, w


def k_gains(L):
    """Log gain for the observed best k when the curves of Hartree-Fock and of the best version enter with weights (b1, b2): [b1 b2, lists]."""
    return two(Data(L.frame, L.k, L.Z), L.curve(HF), L.curve(BEST["curve"]))


def k_weights():
    """Rows of k_gains with the highest sum over the lists analysed before: Hartree-Fock alone, and with the best version."""
    G = sum(k_gains(Lists.read(t)).sum(1) for t in ("survey", "later"))
    alone = int(np.arange(0, len(G), len(B2))[G[::len(B2)].argmax()])
    return {"HF": alone, "HF + best": int(G.argmax()), "weights": {k: [float(B2[i // len(B2)]), float(B2[i % len(B2)])] for k, i in (("HF", alone), ("HF + best", int(G.argmax())))}}


def freeze():
    from prospective import sha
    T = E.read()
    Q = E.ions(T, least=LEAST)
    beta = {}
    for k, c in MODELS.items():
        A, b = np.zeros((len(c), len(c))), np.zeros(len(c))
        for q in Q:
            X, y, w = design(q, c)
            A, b = A + (X * w[:, None]).T @ X, b + (X * w[:, None]).T @ y
        beta[k] = dict(zip(c, np.linalg.solve(A, b).tolist()))
    before = {v: float(np.mean([E.order(q, q.P[:, E.EVERY.index(v)]) for q in Q])) for v in (PRIMARY, *dict.fromkeys(BEST.values()), SIZE, HF)}
    rule = dict(frozen=datetime.now(timezone.utc).isoformat(timespec="seconds"), primary=PRIMARY, best_before=BEST, fitted_on=dict(lists=len(Q), arrays=int(sum(len(q.y) for q in Q)), least_lines_per_array=LEAST), coefficients=beta, k_rows=k_weights(), order_before=before,
                code_sha256={f: sha(CT / f) for f in CODE}, theory_sha256={f: sha(SL / f) for f in ("atom.py", "terms.py", "terms.cpp", "model.py", "candidates.py", "agreement.py")}, arrays_sha256=sha(CT / "arrays.csv.gz"), ions_sha256=sha(CT / "ions.csv"), lists_sha256=sha(LISTS))
    RULE.write_text(json.dumps(rule, indent=1) + "\n")
    print(json.dumps({k: rule[k] for k in ("fitted_on", "coefficients", "k_rows", "order_before")}, indent=1))


def fetch():
    from fetch import URL
    from prospective import committed
    assert committed(RULE) and committed(CT / "PROTOCOL.md") and committed(LISTS), "commit the rule first"
    RAW.mkdir(parents=True, exist_ok=True)
    M = json.loads(MANIFEST.read_text()) if MANIFEST.exists() else {}
    L = pd.read_csv(LISTS)
    for n, c in zip(L.spectrum, L.catalogued):
        if n in M:
            continue
        u = URL.format(s=n.replace("_", "+"), lo="")
        for t in range(5):
            r = subprocess.run(["curl", "-s", "-m", "100", u], capture_output=True)
            if r.returncode == 0 and b"wn(cm-1)" in r.stdout[:600]:
                break
            time.sleep(4 * (t + 1))
        else:
            print("failed", n, r.returncode, len(r.stdout), flush=True)
            continue
        with open(RAW / f"{n}.csv.gz", "wb") as g, gzip.GzipFile(fileobj=g, mode="wb", mtime=0, filename="") as z:
            z.write(r.stdout)
        M[n] = dict(catalogued=int(c), named=b"conf_i" in r.stdout[:600], bytes=len(r.stdout), sha256=hashlib.sha256(r.stdout).hexdigest(), retrieved=datetime.now(timezone.utc).isoformat(timespec="seconds"))
        MANIFEST.write_text(json.dumps(M, indent=1) + "\n")
        time.sleep(.5)
    print("have", len(M), "of", len(L))


def here():
    """The readers of scaling_law/prospective.py, pointed at this folder."""
    import prospective
    prospective.RAW = RAW
    return prospective


def one(n):
    """Rows of a list from the names of its configurations and the number of lines per array."""
    from model import ion, labels, predict, select
    if not json.loads(MANIFEST.read_text())[n]["named"]:
        return n, "list without configurations"
    try:
        L = here().names_only(n)
        if L is None or not len(L):
            return n, "no names"
        c, share = labels(n, L)
        if share < .5:
            return n, "names cover less than half of the list"
        Z, N = ion(n)
        d = predict(Z, N, c)
        if d is None or share * d["covered"] < .5:
            return n, "theory covers less than half of the list"
        if len(d["table"]) < 2:
            return n, "one array"
        i = select(d)
        l, a, t = np.log(d["x"][i]), d["array"][i], d["table"]
        m = [l[a == int(r)] for r in t[:, 0]]
        moments = np.array([[v.mean() if len(v) else np.nan, v.std() if len(v) else np.nan, w] for v, w in zip(m, t[:, 1])])
        names_ = [str(x) for x in d["arrays"]]
        gaps.save(n, [names_[int(x)] for x in t[:, 0]])
        return n, arrays.rows_of(n, "unused", Z, N, t, names_, moments)
    except Exception as e:
        return n, f"{type(e).__name__}: {e}"[:120]


def predict(workers):
    from prospective import committed, sha
    assert committed(RULE), "commit the rule first"
    M, rows, no = json.loads(MANIFEST.read_text()), [], {}
    with ProcessPoolExecutor(workers) as ex:
        for n, r in ex.map(one, M):
            if isinstance(r, str):
                no.setdefault(r, []).append(n)
            else:
                rows += r
    T = pd.DataFrame(rows)
    T.to_csv(PRED, index=False, float_format="%.7g", compression=dict(method="gzip", mtime=0))
    (UN / "predictions.json").write_text(json.dumps(dict(frozen=datetime.now(timezone.utc).isoformat(timespec="seconds"), lists=len(M), predicted=int(T.spectrum.nunique()), arrays=len(T), not_predicted={k: v for k, v in no.items()}, manifest_sha256=sha(MANIFEST), predictions_sha256=sha(PRED)), indent=1) + "\n")
    print(T.spectrum.nunique(), "lists predicted;", len(T), "arrays;", {k: len(v) for k, v in no.items()})


def look(n):
    """Positions: mean of ln x per array, and the scan of lists with enough lines."""
    import observed
    here()
    m = arrays.measured(n, True)
    x = observed.lines(n, True)
    ok = len(x) >= SCAN and np.log(x.max() / x.min()) >= .3
    return n, m, len(x), observed.scan(n, x)[0] if ok else None


def evaluate(workers=3):
    from prospective import committed, sha
    J, rule = json.loads((UN / "predictions.json").read_text()), json.loads(RULE.read_text())
    assert committed(PRED) and committed(UN / "predictions.json") and sha(PRED) == J["predictions_sha256"], "commit the predictions first"
    T = pd.read_csv(PRED)
    with ProcessPoolExecutor(workers) as ex:
        G = list(ex.map(look, T.spectrum.unique()))
    P = pd.concat([m.assign(spectrum=n).rename_axis("array").reset_index() for n, m, _, _ in G])
    T = T.merge(P, on=["spectrum", "array"], how="left")
    out = judge(T, {n: q for n, _, _, q in G if q is not None}, rule)
    out["changed_after_freeze"] = [f for f, h in rule["code_sha256"].items() if sha(CT / f) != h]
    out["lists"] = dict(downloaded=J["lists"], predicted=J["predicted"]) | out["lists"]
    (CT / "results").mkdir(exist_ok=True)
    (CT / "results" / "unused.json").write_text(json.dumps(out, indent=1) + "\n")
    T.to_csv(CT / "results" / "unused.csv", index=False, float_format="%.5g")
    print(json.dumps({k: v for k, v in out.items() if k != "versions"}, indent=1))


def judge(T, obs, rule):
    """All endpoints of Part B. T: predictions with measured means; obs: scans."""
    Q = E.ions(T, least=LEAST)
    seq = np.array([q.electrons for q in Q])
    S = E.score(Q)
    out = dict(lists=dict(with_two_arrays=len(Q), arrays=int(sum(len(q.y) for q in Q)), pairs=int(sum(q.far.sum() for q in Q)), scanned=len(obs)), versions=S)
    err = {}
    for k, c in rule["coefficients"].items():
        err[k] = np.array([w @ (y - X @ np.array(list(c.values()))) ** 2 for X, y, w in (design(q, list(c)) for q in Q)])
    var = np.array([w @ y ** 2 for _, y, w in (design(q, [HF]) for q in Q)])
    out["frozen_regressions"] = {k: dict(R2=float(1 - v.sum() / var.sum())) for k, v in err.items()}
    gain = lambda a, b: E.flips((err[b] - err[a]) / var.mean(), seq, 3, 20000)
    L = Lists(T, obs)
    C = {v: null_within(L, v, 2000) for v in (PRIMARY, BEST["curve"], BEST["lead"], arrays.MOMENTUM + " all", SIZE, HF, "measured")}
    f = lambda q: dict(own=float(q[0]), exchanged=float(q[1:].mean()), sd=float(q[1:].std()), p=float((np.sum(q[1:] >= q[0] - 1e-12) + 1) / len(q)))
    out["curves"] = {v: {"match": f(M.mean(1)), "k within 3%": f(np.nanmean(np.abs(H) < .03, 1)), "k within 10%": f(np.nanmean(np.abs(H) < .1, 1))} for v, (M, H) in C.items()}
    R2, curve = out["frozen_regressions"], lambda v, t="match": {k: out["curves"][v][t][q] for k, q in (("value", "own"), ("reference", "exchanged"), ("p", "p"))}
    G = k_gains(L)
    G = {k: G[rule["k_rows"][k]] for k in ("HF", "HF + best")}
    order = lambda v, w: dict(value=S[v]["order"], reference=S[w]["order"], p=S[v]["order_minus_size"]["p_better"])
    more = lambda a, b: dict(value=R2[a]["R2"], reference=R2[b]["R2"], p=gain(a, b)["p_better"])
    strict = more("HF + size + best", "HF + size")
    strict |= dict(value_all=R2["conventional + best"]["R2"], reference_all=R2["conventional"]["R2"], p=max(strict["p"], gain("conventional + best", "conventional")["p_better"]))  # both have to hold
    D = [
        ("geometry orders the arrays better than chance", dict(value=S[PRIMARY]["order"], reference=S[PRIMARY]["order_chance"], p=S[PRIMARY]["order_p"])),
        ("geometry orders the arrays better than the size of the same orbit", order(PRIMARY, SIZE)),
        ("geometry improves Hartree-Fock", more("HF + geometry", "HF")),
        ("geometry improves Hartree-Fock with the size of the orbit", more("HF + size + geometry", "HF + size")),
        ("curve of the geometry beats exchanged energies", curve(PRIMARY)),
        ("k of the geometry within 10% more often than with exchanged energies", curve(PRIMARY, "k within 10%")),
        ("best earlier version orders the arrays better than the size", order(BEST["order"], SIZE)),
        ("best earlier version improves Hartree-Fock", more("HF + best", "HF")),
        ("best earlier version improves Hartree-Fock with the size of the orbit, and all conventional estimates together", strict),
        ("best earlier version improves the prediction of k by Hartree-Fock (log gain per list)", dict(value=float(G["HF + best"].mean()), reference=float(G["HF"].mean()), p=E.flips(G["HF + best"] - G["HF"], L.electrons, 6, 20000)["p_better"])),
        ("curve of the best earlier version beats exchanged energies", curve(BEST["curve"])),
        ("k of the best earlier version within 10% more often than with exchanged energies", curve(BEST["curve"], "k within 10%")),
        ("curve of the best earlier version beats the curve of the size", dict(value=float(C[BEST["curve"]][0][0].mean()), reference=float(C[SIZE][0][0].mean()), p=E.flips(C[BEST["curve"]][0][0] - C[SIZE][0][0], L.electrons, 5, 20000)["p_better"])),
        ("curve of the best version of the first freeze beats exchanged energies", curve(BEST["lead"])),
    ]
    I, g = pd.read_csv(CT / "ions.csv").set_index("ion"), np.random.default_rng(4)
    for name, c in RULES.items():
        kp = I[c].reindex(L.names).to_numpy(float)
        near = lambda p: np.mean(np.abs(np.log(p / L.k)) < .1, -1)
        z = near(kp[g.permuted(np.tile(np.arange(len(kp)), (20000, 1)), axis=1)])
        D.append((f"{name}: k within 10% more often than for exchanged ions", dict(value=float(near(kp)), reference=float(z.mean()), p=float((np.sum(z >= near(kp) - 1e-12) + 1) / 20001))))
    for (_, d), p in zip(D, E.holm([d["p"] for _, d in D])):
        d["p_corrected"], d["passed"] = float(p), bool(p < .05)
    out["endpoints"] = {f"E{i + 1} {name}": d for i, (name, d) in enumerate(D)}
    out["controls"] = {f"C{i + 1} {name}": d for i, (name, d) in enumerate([
        ("Hartree-Fock orders the arrays better than the size", order(HF, SIZE)),
        ("curve of Hartree-Fock beats exchanged energies", curve(HF)),
        ("k of Hartree-Fock within 10% more often than with exchanged energies", curve(HF, "k within 10%")),
        ("curve of the measured mean energies beats exchanged energies", curve("measured")),
        ("curve of the size beats exchanged energies", curve(SIZE)),
        ("size improves Hartree-Fock", more("HF + size", "HF")),
        ("geometry improves the size", more("size + geometry", "size")),
        ("Hartree-Fock predicts k better than the k of other lists do (log gain per list)", dict(value=float(G["HF"].mean()), reference=0.0, p=E.flips(G["HF"], L.electrons, 7, 20000)["p_better"])),
    ])}
    O = E.ions(T, "ln_observed", "observed", least=LEAST)  # description: observed wavelengths only, without those calculated from levels
    out["observed_wavelengths_only"] = dict(lists=len(O), order={v: float(np.mean([E.order(q, q.P[:, E.EVERY.index(v)]) for q in O])) for v in (PRIMARY, BEST["order"], BEST["curve"], SIZE, HF)})
    return out


if __name__ == "__main__":
    w = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    dict(names=names, freeze=freeze, fetch=fetch, predict=lambda: predict(w), evaluate=lambda: evaluate(w))[sys.argv[1]]()
