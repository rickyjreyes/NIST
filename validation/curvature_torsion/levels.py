"""Part C of PROTOCOL.md: the lead from neutral atoms, tested on energy levels of configurations that occur in no line list used here.

python levels.py freeze             constants from the neutral atoms analysed before, hashes of the code -> levels/rule.json
python levels.py fetch              NIST level tables of all neutral atoms; refuses unless the rule is committed
python levels.py predict [workers]  reads configurations and J, no energy -> levels/predictions.csv.gz
python levels.py evaluate           once; refuses unless the predictions are committed -> results/levels.json, results/levels.csv
"""
import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import gzip
import hashlib
import io
import json
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from math import comb

import numpy as np
import pandas as pd

import corrections
import energies as E
import neutral as NEU
from arrays import CONTROL, GEOMETRY, PRIMARY, SENS, VALUE, photon, read
from geometry import CT, SL, potentials, shell
from atom import shells
from model import bare, complete, text
from terms import solve_all

LV = CT / "levels"
RAW, RULE, PRED, MANIFEST = LV / "raw", LV / "rule.json", LV / "predictions.csv.gz", LV / "manifest.json"
URL = "https://physics.nist.gov/cgi-bin/ASD/energy1.pl?de=0&spectrum={s}&units=0&format=3&output=0&page_size=15&multiplet_ordered=0&conf_out=on&term_out=on&level_out=on&unc_out=1&j_out=on&temp=&submit=Retrieve+Data"
HF, SIZE = "HF total energy", "size of the orbit"
KNOWN = E.CONVENTIONAL + NEU.BEYOND  # everything conventional that can be calculated for an array without lines
LABELED = KNOWN + NEU.LABELS
MODELS = {"HF": [HF], "HF + size": [HF, SIZE], "HF + size + geometry": [HF, SIZE, PRIMARY], "known": KNOWN, "known + geometry": KNOWN + [PRIMARY], "known + labels": LABELED, "known + labels + geometry": LABELED + [PRIMARY], "size": [SIZE], "size + geometry": [SIZE, PRIMARY]}
CODE = ["geometry.py", "arrays.py", "energies.py", "corrections.py", "neutral.py", "levels.py", "PROTOCOL.md"]
NMAX, LMAX, COMPLETE, LOWEST = 11, 4, .25, 1500.0  # largest n and l; least share of the states of a configuration that is known; least energy of an array, per cm
MOST = 60  # configurations per atom, those with the lowest n first


def elements():
    """All neutral atoms, H to U and beyond, for which NIST knows the ground state."""
    from fs_data import ionization
    return sorted((v["Z"], n) for n, v in ionization().items() if v["charge"] == 0)


def used():
    """Configurations of every atom that occur in the arrays used so far."""
    T = read()
    return {n: {c for a in d.array for c in a.split(">")} for n, d in T[T.charge == 0].groupby("spectrum")}


def jump(a, b):
    """One electron changes its shell and its l by one."""
    x, y = ({(n, l): w for n, l, w in c} for c in (a, b))
    d = {s: y.get(s, 0) - x.get(s, 0) for s in {*x, *y}}
    d = {s: v for s, v in d.items() if v}
    return sorted(d.values()) == [-1, 1] and abs(np.diff([s[1] for s in d])[0]) == 1


def freeze():
    from prospective import sha
    Q, col, beta = NEU.group(NEU.table(), "neutral", least=1), E.EVERY, {}
    for k, c in MODELS.items():
        A, b = np.zeros((len(c), len(c))), np.zeros(len(c))
        for q in Q:
            X, y, w = design(q, c, col)
            A, b = A + (X * w[:, None]).T @ X, b + (X * w[:, None]).T @ y
        beta[k] = dict(zip(c, np.linalg.solve(A, b).tolist()))
    LV.mkdir(exist_ok=True)
    RULE.write_text(json.dumps(dict(frozen=datetime.now(timezone.utc).isoformat(timespec="seconds"), primary=PRIMARY, fitted_on=dict(atoms=len(Q), arrays=int(sum(len(q.y) for q in Q))), coefficients=beta,
                                    atoms=[n for _, n in elements()], code_sha256={f: sha(CT / f) for f in CODE}, tables_sha256={f: sha(CT / f) for f in ("arrays.csv.gz", "corrections.csv.gz")}), indent=1) + "\n")
    print(json.dumps({k: {a: round(b, 3) for a, b in v.items()} for k, v in beta.items()}, indent=1))


def design(q, columns, col):
    w = q.w / q.w.sum()
    X = q.P[:, [col.index(c) for c in columns]]
    X = np.where(np.isfinite(X), X, np.nanmean(X, 0))
    return X - w @ X, q.y - w @ q.y, w


def fetch():
    from prospective import committed
    assert committed(RULE) and committed(CT / "PROTOCOL.md"), "commit the rule first"
    RAW.mkdir(parents=True, exist_ok=True)
    M = json.loads(MANIFEST.read_text()) if MANIFEST.exists() else {}
    for n in json.loads(RULE.read_text())["atoms"]:
        if n in M:
            continue
        for t in range(4):
            r = subprocess.run(["curl", "-s", "-m", "100", URL.format(s=n.replace("_", "+"))], capture_output=True)
            if r.returncode == 0 and r.stdout[:13] == b"Configuration":
                break
            time.sleep(3 * (t + 1))
        else:
            M[n] = dict(levels=0, note="no table")
            MANIFEST.write_text(json.dumps(M, indent=1) + "\n")
            continue
        with open(RAW / f"{n}.tsv.gz", "wb") as g, gzip.GzipFile(fileobj=g, mode="wb", mtime=0, filename="") as z:
            z.write(r.stdout)
        M[n] = dict(levels=r.stdout.count(b"\n") - 1, sha256=hashlib.sha256(r.stdout).hexdigest(), retrieved=datetime.now(timezone.utc).isoformat(timespec="seconds"))
        MANIFEST.write_text(json.dumps(M, indent=1) + "\n")
        time.sleep(.5)
    print("tables:", sum("sha256" in q for q in M.values()), "of", len(M))


def states(j):
    """Sum of 2J + 1 over the values of J in the field: '1/2,3/2' -> 6; 0 if there is none."""
    out = 0
    for x in str(j).split(","):
        try:
            a, _, b = x.strip().partition("/")
            out += int(round(2 * float(a) / float(b or 1))) + 1
        except ValueError:
            return 0
    return out


def table(name, N, energies=False):
    """Measured levels of a table: full configuration and number of states; the energies only on demand."""
    c = ["Configuration", "J", "Prefix", "Suffix"] + ["Level (cm-1)"] * energies
    L = pd.read_csv(io.BytesIO(gzip.open(RAW / f"{name}.tsv.gz").read()), sep="\t", index_col=False, usecols=c, dtype=str, keep_default_na=False)  # index_col: the rows end with one tab more than the header
    L = L[(L.Prefix.str.strip() == "") & (L.Suffix.str.strip() == "")]  # brackets and "+x": calculated or uncertain
    L["conf"] = L.Configuration.map(bare).map(lambda q: (lambda s: text(s) if s and max(x[0] for x in s) <= NMAX and max(x[1] for x in s) <= LMAX else None)(complete(q, N) if q else None))
    L["g"] = L.J.map(states)
    return L[L.conf.notna() & (L.g > 0)]


def one(name):
    from model import ion
    Z, N = ion(name)
    try:
        L = table(name, N)
        g = L.groupby("conf", sort=False).g.sum()
        full = {c: np.prod([float(comb(4 * l + 2, w)) for n, l, w in shells(c)]) for c in g.index}
        ok = sorted((c for c in g.index if g[c] / full[c] >= COMPLETE), key=lambda c: (max(s[0] for s in shells(c)), c))[:MOST]
        old = used().get(name, set())
        S = {c: shells(c) for c in ok}
        pairs = [(a, b) for i, a in enumerate(ok) for b in ok[i + 1:] if not (a in old and b in old) and jump(S[a], S[b])]
        if len(pairs) < 2:
            return name, f"fewer than two new arrays ({len(ok)} configurations)"
        need = list(dict.fromkeys(c for p in pairs for c in p))
        A = solve_all(Z, need, strict=False)
        core = corrections.core(A)
        T = {}
        for c, a in A.items():
            U = potentials(a)
            T[c] = np.array([shell(a, i, U[i]) for i in range(len(a.sh))], float), a.E, *corrections.energies(a, core)
        rows = []
        for a, b in pairs:
            if a not in T or b not in T:
                continue
            (G, e, k, p), (H, f, m, r) = T[a], T[b]
            q = dict(spectrum=name, Z=Z, electrons=N, array=f"{a}>{b}", new=(a not in old) + (b not in old))
            q |= {v: photon(G, H, h) for v, h in {**VALUE, **SENS, **CONTROL}.items()} | {f"{v} all": photon(G, H, h, True) for v, h in {**VALUE, SIZE: CONTROL[SIZE], "momentum of the orbit": CONTROL["momentum of the orbit"]}.items()}
            q |= {HF: f - e, "HF + correlation": f - e + m - k, "HF + polarization": f - e + r - p, "HF + half the polarization": f - e + (r - p) / 2}
            rows.append(q)
        return name, rows
    except Exception as x:
        return name, f"{type(x).__name__}: {x}"[:100]


def predict(workers):
    from prospective import committed, sha
    assert committed(RULE), "commit the rule first"
    M, rows, no = json.loads(MANIFEST.read_text()), [], {}
    J = sorted((n for n, q in M.items() if "sha256" in q), key=lambda n: -M[n]["levels"])
    with ProcessPoolExecutor(workers) as ex:
        for n, r in ex.map(one, J):
            if isinstance(r, str):
                no[n] = r
            else:
                rows += r
            print(n, r if isinstance(r, str) else len(r), flush=True)
    T = pd.DataFrame(rows).sort_values(["Z", "spectrum"], kind="stable")
    T.to_csv(PRED, index=False, float_format="%.7g", compression=dict(method="gzip", mtime=0))
    (LV / "predictions.json").write_text(json.dumps(dict(frozen=datetime.now(timezone.utc).isoformat(timespec="seconds"), atoms=int(T.spectrum.nunique()), arrays=len(T), not_predicted=no, manifest_sha256=sha(MANIFEST), predictions_sha256=sha(PRED)), indent=1) + "\n")
    print(T.spectrum.nunique(), "atoms;", len(T), "arrays")


def measured(T):
    """Mean energies of the configurations from the tables; arrays turned so that they emit; arrays below LOWEST left out."""
    from model import ion
    out = []
    for n, d in T.groupby("spectrum", sort=False):
        L = table(n, ion(n)[1], True)
        e = pd.to_numeric(L["Level (cm-1)"].str.replace(" ", ""), errors="coerce")
        L = L.assign(e=e)[e.notna()]
        m = L.assign(total=L["g"] * L["e"]).groupby("conf")[["total", "g"]].sum()
        m = m["total"] / m["g"]
        out.append(pd.Series([m.get(b, np.nan) - m.get(a, np.nan) for a, b in d.array.str.split(">")], index=d.index))
    x = pd.concat(out).reindex(T.index)
    T, s = T.copy(), np.sign(x)
    c = [k for k in T if k not in ("spectrum", "Z", "electrons", "array", "new")]
    T[c] = T[c].mul(s, axis=0)
    T["array"] = [">".join(a.split(">")[::-1]) if v < 0 else a for a, v in zip(T.array, s)]
    T["measured_cm"], T["ln_measured"], T["found"], T["charge"], T["set"], T["lines"] = np.abs(x), np.log(np.abs(x).where(np.abs(x) > 0)), 1, 0, "levels", 1
    return T[T.measured_cm >= LOWEST]


def judge(T, rule):
    col = [c for c in E.EVERY if c in T] + NEU.LABELS
    Q = E.ions(T, least=1, top=10 ** 6, columns=col[:-len(NEU.LABELS)])
    for q in Q:
        q.P = np.column_stack([q.P, np.array([NEU.label(a) for a in q.arrays], float)])
    seq = np.array([q.electrons for q in Q])
    o = {v: np.array([E.order(q, q.P[:, col.index(v)]) for q in Q]) for v in col if v not in NEU.LABELS}
    err = {k: np.array([w @ (y - X @ np.array(list(b.values()))) ** 2 for X, y, w in (design(q, list(b), col) for q in Q)]) for k, b in rule["coefficients"].items()}
    var = np.array([w @ y ** 2 for _, y, w in (design(q, [HF], col) for q in Q)])
    R2 = {k: float(1 - v.sum() / var.sum()) for k, v in err.items()}
    ahead = lambda a, b: dict(value=float(o[a].mean()), reference=float(o[b].mean()), p=E.flips(o[a] - o[b], seq, 1, 20000)["p_better"])
    more = lambda a, b: dict(value=R2[a], reference=R2[b], p=E.flips((err[b] - err[a]) / var.mean(), seq, 2, 20000)["p_better"])
    D = {"N1 geometry orders the arrays better than the size of the same orbit": ahead(PRIMARY, SIZE),
         "N2 geometry improves Hartree-Fock with the size of the orbit": more("HF + size + geometry", "HF + size"),
         "N3 geometry improves everything conventional, with correlation and core polarization": more("known + geometry", "known"),
         "N4 geometry improves the same with the type of the electron": more("known + labels + geometry", "known + labels")}
    for d, p in zip(D.values(), E.holm([d["p"] for d in D.values()])):
        d["p_corrected"], d["passed"] = float(p), bool(p < .05)
    ex = E.exchange([q.arrays for q in Q], [q.electrons for q in Q], 2000, 5)
    z = np.mean([E.order(q, q.P[:, col.index(PRIMARY)][k]) for q, k in zip(Q, ex)], 0)
    C = {"NC1 Hartree-Fock orders the arrays better than the size": ahead(HF, SIZE), "NC2 geometry orders the arrays better than chance": dict(value=float(o[PRIMARY].mean()), reference=float(z.mean()), p=float((np.sum(z >= o[PRIMARY].mean() - 1e-12) + 1) / 2001)),
         "NC3 size improves Hartree-Fock": more("HF + size", "HF"), "NC4 correlation, polarization and the other estimates improve Hartree-Fock with the size": more("known", "HF + size")}
    return dict(atoms=len(Q), arrays=int(sum(len(q.y) for q in Q)), pairs=int(sum(q.far.sum() for q in Q)), endpoints=D, controls=C, order={v: float(x.mean()) for v, x in o.items()}, R2=R2,
                minus={v: E.flips(o[PRIMARY] - o[v], seq, 3, 20000) for v in (SIZE, "energy of the orbit", "HF eigenvalue", HF)},
                each=[dict(atom=q.name, arrays=len(q.y), geometry=float(o[PRIMARY][i]), size=float(o[SIZE][i]), HF=float(o[HF][i]), gain_N3=float((err["known"][i] - err["known + geometry"][i]) / var.sum()), gain_N4=float((err["known + labels"][i] - err["known + labels + geometry"][i]) / var.sum())) for i, q in enumerate(Q)])


def evaluate():
    from prospective import committed, sha
    J, rule = json.loads((LV / "predictions.json").read_text()), json.loads(RULE.read_text())
    assert committed(PRED) and committed(LV / "predictions.json") and sha(PRED) == J["predictions_sha256"], "commit the predictions first"
    T = measured(pd.read_csv(PRED))
    out = judge(T, rule)
    out["changed_after_freeze"] = [f for f, h in rule["code_sha256"].items() if sha(CT / f) != h]
    (E.OUT / "levels.json").write_text(json.dumps(out, indent=1) + "\n")
    T[["spectrum", "array", "new", "measured_cm", PRIMARY, SIZE, HF]].to_csv(E.OUT / "levels.csv", index=False, float_format="%.5g")
    print(json.dumps({k: v for k, v in out.items() if k != "each"}, indent=1))


if __name__ == "__main__":
    w = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    dict(freeze=freeze, fetch=fetch, predict=lambda: predict(w), evaluate=evaluate)[sys.argv[1]]()
