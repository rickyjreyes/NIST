"""Neutral atoms, where the primary version does best: is it curvature, or known physics that Hartree-Fock leaves out? python neutral.py [workers]

After the fact: the group was singled out because figure 7 showed it. Lists analysed before, no unopened list. Writes results/neutral.json.
base columns   conventional estimates of the energy of an array (energies.py), Hartree-Fock with correlation and core polarization (corrections.py),
               the mean of the calculated lines (with the splitting of the configurations and their mixing),
               and labels of the jumping electron: change of the number of s, p, d, f electrons and of sum 1/n^2
Coefficients always come from the other elements of the group. Null: predictions exchanged between the arrays of an atom."""
import json
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

import energies as E
from arrays import PRIMARY, SENS, read
from atom import shells
from geometry import CT

HF, SIZE = "HF total energy", "size of the orbit"
BEYOND = ["HF + correlation", "HF + polarization", "HF + half the polarization"]
LABELS = ["change of s", "change of p", "change of d", "change of f", "change of 1/n2"]
GROUPS = {"neutral": (0, 1), "charge 1": (1, 2), "charge 2 and 3": (2, 4), "charge 4 to 8": (4, 9), "charge 9 and more": (9, 99)}
VERSIONS = [PRIMARY, *SENS, "orbit wave rest", "orbit ground electron", "orbit ground rest all", "loop ground rest", "loop wave rest", "ring ground rest", "density ground rest", "momentum of the orbit"]
E.EVERY += BEYOND + LABELS


def label(a):
    lo, up = (shells(c) for c in a.split(">"))
    f = lambda c: [sum(w for n, l, w in c if l == k) for k in range(4)] + [sum(w / n ** 2 for n, l, w in c)]
    return [x - y for x, y in zip(f(lo), f(up))]


def table():
    import pandas as pd
    T, C = read(), pd.read_csv(CT / "corrections.csv.gz").set_index(["spectrum", "configuration"])[["correlation", "polarization"]]
    lo, up = (C.reindex(list(zip(T.spectrum, T.array.str.split(">").str[i]))).to_numpy() for i in (0, 1))
    d = up - lo
    T["HF + correlation"], T["HF + polarization"], T["HF + half the polarization"] = T[HF] + d[:, 0], T[HF] + d[:, 1], T[HF] + d[:, 1] / 2
    return T


def group(T, name, **more):
    """Ions of a group with all columns of E.EVERY; the labels stay as they are, everything else is a logarithm."""
    a, b = GROUPS[name]
    Q = E.ions(T[(T.charge >= a) & (T.charge < b)], columns=[c for c in E.EVERY if c not in LABELS], **more)
    for q in Q:
        q.P = np.column_stack([q.P, np.array([label(x) for x in q.arrays], float)])
    return Q


BASES = {"Hartree-Fock": [HF], "Hartree-Fock and size": [HF, SIZE], "conventional": E.CONVENTIONAL, "conventional, correlation, polarization": E.CONVENTIONAL + ["HF lines"] + BEYOND, "the same and labels": E.CONVENTIONAL + ["HF lines"] + BEYOND + LABELS}


def added(job):
    name, base, v = job
    return name, base, v, E.beyond(group(table(), name), BASES[base], v, 1000)


def ordered(name):
    """Share of pairs in the right order: all estimates, and the primary version against the size and the energy of the same orbit."""
    out = {}
    T = table()
    for tag, t in (("together", T), ("survey", T[T.set == "survey"]), ("later", T[T.set == "later"])):
        Q = group(t, name)
        seq = np.array([q.electrons for q in Q])
        o = {v: np.array([E.order(q, q.P[:, E.EVERY.index(v)]) for q in Q]) for v in dict.fromkeys([HF, SIZE, "HF eigenvalue", "energy of the orbit", "Slater's rules", "hydrogen formula", *VERSIONS])}
        p = [q.P[:, E.EVERY.index(PRIMARY)] for q in Q]
        ex = E.exchange([q.arrays for q in Q], [q.electrons for q in Q], 4000, 5)
        z = np.mean([E.order(q, x[k]) for q, x, k in zip(Q, p, ex)], 0)
        out[tag] = dict(lists=len(Q), order={v: float(x.mean()) for v, x in o.items()}, p_chance=float((np.sum(z >= o[PRIMARY].mean() - 1e-12) + 1) / 4001),
                        minus={v: E.flips(o[PRIMARY] - o[v], seq, 1, 20000) for v in (SIZE, "energy of the orbit", HF)})
    return name, out


def main(workers=4):
    J = [("neutral", b, v) for b in BASES for v in (VERSIONS if b.startswith("conventional") else [PRIMARY])] + [(g, b, PRIMARY) for g in GROUPS if g not in ("neutral", "charge 4 to 8", "charge 9 and more") for b in BASES]
    J += [("neutral", "Hartree-Fock", v) for v in (*BEYOND, SIZE)]
    R = dict(order={}, beyond={})
    with ProcessPoolExecutor(workers) as ex:
        a, b = ex.map(ordered, GROUPS), ex.map(added, J)
        R["order"] = dict(a)
        for name, base, v, r in b:
            R["beyond"].setdefault(name, {}).setdefault(base, {})[v] = r
    (E.OUT / "neutral.json").write_text(json.dumps(R, indent=1) + "\n")
    show(R)


def show(R):
    for g, q in R["order"].items():
        for t, x in q.items():
            print(f"{g:18s} {t:9s} {x['lists']:3d} lists", " ".join(f"{k.split(' ')[0]}: {x['order'][k]:.3f}" for k in (PRIMARY, SIZE, "energy of the orbit", HF, "density ground rest")), f"p chance {x['p_chance']:.4f}", {k: (round(v["mean"], 3), v["p_better"], v["p_worse"]) for k, v in x["minus"].items()})
    for g, q in R["beyond"].items():
        for b, x in q.items():
            for v, r in x.items():
                print(f"{g:15s} {b:40s} {v:26s} {r['element']['R2_without']:.4f} gain {r['element']['gain']:+.4f} {[round(c, 4) for c in r['gain_95']]} p {r['p']:.4f}")


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 4)
