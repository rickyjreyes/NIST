"""Test 8 of PROTOCOL.md: how much do the predictions move with the assumptions? python assumptions.py [workers]. Writes results/assumptions.json, assumptions.csv.

For the two arrays with most lines of every survey list: k by rule R2 (two orbitals) and R3 (two arrays), with one assumption changed at a time.
Then the freedom that is left: the spread of k over the versions of PROTOCOL.md, and how often one of them hits the observed k by chance."""
import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import json
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

import geometry as G
from energies import OUT
from geometry import NoOrbit, Orbit, potentials

BASE = "as in the protocol"


def variants(a, i, U, wide, narrow):
    """sqrt(lambda_0) of shell i under every assumption"""
    n, l, _ = a.sh[i]
    out = {}

    def add(name, f):
        try:
            out[name] = float(np.sqrt(f()))
        except (NoOrbit, ValueError):
            out[name] = np.nan
    add(BASE, lambda: Orbit(U, n, l).ground())
    for w in (1 / 4, 1 / 3, 1 / 2, 1.0):
        add(f"weight of kappa^2 {w:.2f}", lambda: Orbit(U, n, l).ground(w))
    add("spin 1/2: weight 1/4, sign change after one period", lambda: min(Orbit(U, n, l).modes(1 / 4, anti=True)[0], Orbit(U, n, l).modes(1 / 4, odd=True, anti=True)[0]))
    add("exchange averaged over 35% in r", lambda: Orbit(wide, n, l).ground())
    add("exchange averaged over 10% in r", lambda: Orbit(narrow, n, l).ground())
    add("energy from Hartree-Fock, not quantized", lambda: Orbit(U, n, l, E=a.eps[i]).ground())
    add("relativistic orbit", lambda: Orbit(U, n, l, rel=True).ground())
    add("old quantum theory: L = l + 1, radial action n - l - 1", lambda: Bohr(U, n, l).ground())
    add("torsion from spin-orbit coupling", lambda: (lambda o: o.ground(tau2=2 / 3 * o.tau2()))(Orbit(U, n, l)))
    return out


class Bohr(Orbit):
    """Sommerfeld's orbit of the state j = l + 1/2: angular momentum l + 1. A circle for n = l + 1; then lambda_0 = (2/3)/r^2."""

    def __init__(self, U, n, l):
        self.shift = 1e-3 if n == l + 1 else 0.0  # a circle has no radial period; a tiny radial action stands in
        super().__init__(U, n, l)

    def quantize(self, want):
        self.L = self.l + 1.0
        return super().quantize(self.n - self.l - 1 + self.shift)


def one(name):
    from gaps import names_of
    from model import TOP, ion
    from atom import shells
    from terms import solve_all
    T = TABLE[TABLE.spectrum == name].sort_values("lines", ascending=False, kind="stable")
    Z, N = ion(name)
    pick = []
    for r in T.itertuples():
        A, B = (shells(c) for c in r.array.split(">"))
        if max(s[0] for s in A + B) <= TOP:
            pick.append(r)
        if len(pick) == 2:
            break
    if len(pick) < 2:
        return []
    confs = list(dict.fromkeys(c for r in pick for c in r.array.split(">")))
    at = solve_all(Z, confs, strict=False)
    if len(at) < len(confs):
        return []
    P = {c: (potentials(a), potentials(a, .35), potentials(a, .1)) for c, a in at.items()}

    def value(c, other):
        a, w = at[c], {s[:2]: s[2] for s in at[other].sh}
        i = [j for j, s in enumerate(a.sh) if s[2] > w.get(s[:2], 0)]
        return variants(a, i[0], P[c][0][i[0]], P[c][1][i[0]], P[c][2][i[0]]) if len(i) == 1 and a.sh[i[0]][2] - w.get(a.sh[i[0]][:2], 0) == 1 else None
    q = [[value(*r.array.split(">")), value(*r.array.split(">")[::-1])] for r in pick]
    if any(v is None for x in q for v in x):
        return []
    f = lambda a, b: 2 * np.pi / abs(np.log(abs(a / b)))
    return [dict(spectrum=name, assumption=k, two_orbitals=f(q[0][0][k], q[0][1][k]), two_arrays=f(q[0][0][k] - q[0][1][k], q[1][0][k] - q[1][1][k])) for k in q[0][0]]


TABLE = None


def spread():
    """Freedom of choice: lowest and highest k over the versions, and how often the observed k lies between them; best of all versions against
    the best for exchanged predictions."""
    from arrays import GEOMETRY
    K = pd.read_csv(OUT / "k_each.csv.gz")
    g, out = np.random.default_rng(20261225), {}
    for rule in ("R2", "R3", "R4"):
        c = [f"{rule} {v}" for v in GEOMETRY] + ([f"{rule} {v} all" for v in GEOMETRY] if rule != "R2" else [])
        P, k = K[c].to_numpy(float), K.observed.to_numpy(float)
        lo, hi = np.nanmin(P, 1), np.nanmax(P, 1)
        r, inside = hi / lo, lambda i: float(np.mean((lo[i] <= k) & (k <= hi[i])))
        e = np.abs(np.log(P / k[:, None]))
        z = np.array([np.nanmin(np.abs(np.log(P[g.permutation(len(P))] / k[:, None])), 1) < .03 for _ in range(500)])
        out[rule] = dict(versions=len(c), median_highest_over_lowest=float(np.nanmedian(r)), one_fixed_version_within_3pct=float(np.nanmean(e < .03)), best_of_all_within_3pct=float(np.mean(np.nanmin(e, 1) < .03)), best_of_all_exchanged=float(z.mean()),
                         observed_between_lowest_and_highest=inside(np.arange(len(k))), between_exchanged=float(np.mean([inside(g.permutation(len(k))) for _ in range(500)])))
    c = [x for x in K if x[:3] in ("R1 ", "R2 ", "R3 ", "R4 ") and any(x.endswith(v) or x.endswith(v + " all") for v in GEOMETRY)]
    P, k = K[c].to_numpy(float), K.observed.to_numpy(float)
    n = np.arange(1, 6)[None, None]
    e = lambda p: np.nanmin(np.abs(np.log(p[:, :, None] * n / k[:, None, None])), (1, 2)) < .03
    out["all rules, versions and n = 1 to 5"] = dict(choices=len(c) * 5, best_within_3pct=float(e(P).mean()), exchanged=float(np.mean([e(P[g.permutation(len(P))]).mean() for _ in range(200)])))
    return out


def main(workers):
    global TABLE
    from arrays import read
    TABLE = read()
    TABLE = TABLE[TABLE.set == "survey"]
    names = TABLE.spectrum.unique()
    with ProcessPoolExecutor(workers, initializer=init, initargs=(TABLE,)) as ex:
        R = pd.DataFrame([r for q in ex.map(one, names) for r in q])
    R.to_csv(OUT / "assumptions.csv", index=False, float_format="%.5g")
    out = dict(lists=int(R.spectrum.nunique()), assumptions={})
    b = R[R.assumption == BASE].set_index("spectrum")
    for k, d in R[R.assumption != BASE].groupby("assumption", sort=False):
        d = d.set_index("spectrum")
        out["assumptions"][k] = {c: (lambda v: dict(median_change=float(v.median()), within_3pct=float((v < .03).mean()), changed_by_factor_2=float((v > np.log(2)).mean())))(np.abs(np.log(d[c] / b[c])).dropna()) for c in ("two_orbitals", "two_arrays")}
    out["freedom"] = spread()
    (OUT / "assumptions.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))


def init(t):
    global TABLE
    TABLE = t


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 4)
