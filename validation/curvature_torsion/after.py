"""After the fact: what is behind the results of the two frozen tests? python after.py -> results/after.json

levels    part C. The constants are fitted again on the new arrays, always without the element that is predicted, and the gain is split by atom and by kind of array.
unopened  part B. Order of the arrays by charge of the ion, for the unopened lists and for all lists together; which lists carry the error of the regressions.
The tests themselves are levels.py evaluate and unused.py evaluate. Nothing here changes their verdicts."""
import json
import sys

import numpy as np
import pandas as pd

import unused as U  # first: later imports put a folder with another compare.py on the path
import energies as E
import levels as L
import neutral as NEU
from arrays import PRIMARY
from atom import shells

BASES = {"Hartree-Fock": [L.HF], "Hartree-Fock and size": [L.HF, L.SIZE], "conventional, correlation, polarization": L.KNOWN, "the same and labels": L.LABELED}


def atoms(T):
    c = [c for c in E.EVERY if c not in NEU.LABELS]
    Q = E.ions(T.assign(**{v: np.nan for v in c if v not in T}), least=1, top=10 ** 6, columns=c)
    for q in Q:
        q.P = np.column_stack([q.P, np.array([NEU.label(a) for a in q.arrays], float)])
    return Q


def frozen(Q, rule, base):
    """Gain of every atom with the constants of the frozen rule, as a share of the variance of all atoms."""
    err = {}
    for k in (base, base + " + geometry"):
        b = rule["coefficients"][k]
        err[k] = np.array([w @ (y - X @ np.array(list(b.values()))) ** 2 for X, y, w in (L.design(q, list(b), E.EVERY) for q in Q)])
    var = np.array([(lambda w, y: w @ (y - w @ y) ** 2)(q.w / q.w.sum(), q.y) for q in Q])
    return (err[base] - err[base + " + geometry"]) / var.sum(), var


def by_charge(Q):
    c, seq = np.array([q.charge for q in Q]), np.array([q.electrons for q in Q])
    o = {v: np.array([E.order(q, q.P[:, E.EVERY.index(v)]) for q in Q]) for v in (PRIMARY, "density ground rest", L.SIZE, "energy of the orbit", L.HF)}
    out = {}
    for k, (a, b) in {"all": (0, 99), **NEU.GROUPS}.items():
        m = (c >= a) & (c < b)
        if m.sum() > 1:
            out[k] = dict(lists=int(m.sum()), order={v: float(x[m].mean()) for v, x in o.items()}, minus_size=E.flips(o[PRIMARY][m] - o[L.SIZE][m], seq[m], 1, 20000))
    return out


def unopened():
    T, rule = pd.read_csv(U.PRED), json.loads(U.RULE.read_text())
    m = pd.read_csv(E.OUT / "unused.csv")  # measured means; the predictions there are rounded to fewer digits
    T = T.merge(m[["spectrum", "array"] + [c for c in m if c not in T]], on=["spectrum", "array"], how="left")
    Q = E.ions(T.assign(**{v: np.nan for v in NEU.BEYOND + NEU.LABELS}), least=1)
    old = E.ions(E.read().assign(**{v: np.nan for v in NEU.BEYOND + NEU.LABELS}))
    err = lambda q, k: (lambda X, y, w: w @ (y - X @ np.array(list(rule["coefficients"][k].values()))) ** 2)(*L.design(q, list(rule["coefficients"][k]), E.EVERY))
    e = np.array([[err(q, "HF"), err(q, "HF + geometry")] for q in Q])
    var = np.array([(lambda w, y: w @ (y - w @ y) ** 2)(q.w / q.w.sum(), q.y) for q in Q])
    i = np.argsort(-e[:, 0])
    k = np.setdiff1d(np.arange(len(Q)), i[:5])
    return dict(by_charge=by_charge(Q), all_lists_by_charge=by_charge(old + Q), neutral={q.name: dict(arrays=len(q.y), geometry=float(E.order(q, q.P[:, E.EVERY.index(PRIMARY)])), size=float(E.order(q, q.P[:, E.EVERY.index(L.SIZE)]))) for q in Q if q.charge == 0},
                regressions=dict(largest_errors_of_HF={Q[j].name: float(e[j, 0] / e[:, 0].sum()) for j in i[:5]}, R2_HF_without_them=float(1 - e[k, 0].sum() / var[k].sum()), R2_HF_and_geometry_without_them=float(1 - e[k, 1].sum() / var[k].sum())))


def levels(draws=1000):
    rule = json.loads(L.RULE.read_text())
    T = L.measured(pd.read_csv(L.PRED))
    outer = lambda c: max(s[0] for s in shells(c))
    T["n"] = [max(outer(a), outer(b)) for a, b in T.array.str.split(">")]
    d = [abs(np.array(NEU.label(a)[:4])) for a in T.array]
    T["d electron"] = [bool(x[2] or x[3]) for x in d]
    Q = atoms(T)
    seq = np.array([q.electrons for q in Q])
    R = dict(refitted={b: {v: E.beyond(Q, c, v, draws) for v in (PRIMARY, "density ground rest", "weight 1")} for b, c in BASES.items()}, influence={}, split={})
    old = NEU.group(NEU.table(), "neutral")
    R["both_sets"] = {b: E.beyond(old + Q, c, PRIMARY, draws) for b, c in BASES.items()}
    for b in ("HF + size", "known", "known + labels"):
        g, var = frozen(Q, rule, b)
        i = np.argsort(-np.abs(g))
        keep = lambda k: np.setdiff1d(np.arange(len(g)), i[:k])
        R["influence"][b] = dict(total=float(g.sum()), positive=int((g > 0).sum()), atoms=len(g), largest={Q[j].name: float(g[j]) for j in i[:5]}, without_the_largest={str(k): dict(total=float(g[keep(k)].sum()), **{a: x for a, x in E.flips(g[keep(k)], seq[keep(k)], 2, 20000).items() if a != "mean"}) for k in (1, 2, 3, 5)})
    kinds = {"one configuration used before": T.new == 1, "both configurations new": T.new == 2, "n up to 5": T.n <= 5, "n from 6 on": T.n > 5, "a d or f electron moves": T["d electron"], "an s and a p electron move": ~T["d electron"]}
    for k, m in kinds.items():
        q = atoms(T[m])
        o = {v: np.array([E.order(x, x.P[:, E.EVERY.index(v)]) for x in q]) for v in (PRIMARY, L.SIZE, L.HF, "energy of the orbit")}
        R["split"][k] = dict(atoms=len(q), arrays=int(m.sum()), order={v: float(x.mean()) for v, x in o.items()}, minus_size=E.flips(o[PRIMARY] - o[L.SIZE], np.array([x.electrons for x in q]), 1, 20000))
    return R


def main():
    R = dict(levels=levels(), unopened=unopened())
    each = json.loads((E.OUT / "levels.json").read_text())["each"]
    R["levels"]["order_by_least_number_of_arrays"] = {str(k): dict(atoms=len(q), geometry=float(np.mean([x["geometry"] for x in q])), size=float(np.mean([x["size"] for x in q]))) for k in (1, 4, 7, 13) for q in [[x for x in each if x["arrays"] >= k]]}
    (E.OUT / "after.json").write_text(json.dumps(R, indent=1) + "\n")
    for t in ("by_charge", "all_lists_by_charge"):
        for k, x in R["unopened"][t].items():
            print(t, k, x["lists"], {v: round(o, 3) for v, o in x["order"].items()}, {a: round(b, 4) for a, b in x["minus_size"].items()})
    print(R["levels"]["order_by_least_number_of_arrays"])
    print(R["unopened"]["neutral"], R["unopened"]["regressions"])


if __name__ == "__main__":
    main()
