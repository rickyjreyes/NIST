"""Two effects that Hartree-Fock leaves out, for every configuration in the lists: python corrections.py [workers]. Writes corrections.csv.gz.

correlation    energy of the electron density in the local approximation, epsilon_c of Perdew and Zunger (1981), without spin polarization
polarization   -(alpha/2) <r^2/(r^2 + rc^2)^3> for every electron outside the core (Migdalek and Baylis 1978). Core: shells that are closed in all configurations of the ion and
               lie deeper than all others. alpha = (4/9) sum w <r^2>^2 over the core (Buckingham 1937), rc = <r> of its outermost shell.
Nothing is fitted and no wavelength is read. Electrons above n = 11 are continued from n = 10 and 11 as E(n) = E + B/n^3.
Purpose: does the geometry still improve conventional theory when these effects are included? (neutral.py)
"""
import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

from arrays import read
from geometry import CT
from atom import shells
from model import TOP, member, series, text
from terms import solve_all


def epsilon(rho):
    """Correlation energy per electron, hartree; rho in electrons per cubic bohr."""
    rs = (3 / (4 * np.pi * np.maximum(rho, 1e-30))) ** (1 / 3)
    s, L = np.sqrt(rs), np.log(rs)
    return np.where(rs >= 1, -.1423 / (1 + 1.0529 * s + .3334 * rs), .0311 * L - .048 + .002 * rs * L - .0116 * rs)


def energies(a, inner):
    """(correlation, polarization) of one self-consistent atom with the core `inner`, hartree."""
    r, w = a.b.r, a.b.w
    n = sum(q * p * p for q, p in zip(a.w, a.P))  # electrons per bohr of radius
    corr = float((w * n * epsilon(n / (4 * np.pi * r * r))).sum())
    inside = [i for i, s in enumerate(a.sh) if (s[0], s[1]) in inner]
    if not inside:
        return corr, 0.0
    m = lambda i, f: float((w * a.P[i] ** 2 * f).sum())
    alpha = 4 / 9 * sum(a.w[i] * m(i, r * r) ** 2 for i in inside)
    rc = m(max(inside, key=lambda i: a.eps[i]), r)
    cut = r ** 2 / (r ** 2 + rc ** 2) ** 3
    return corr, -alpha / 2 * sum(a.w[i] * m(i, cut) for i in range(len(a.sh)) if i not in inside)


def core(A):
    """Shells that are closed in all configurations {name: atom} and lie deeper than all others."""
    closed = set.intersection(*({(n, l) for n, l, w in a.sh if w == 4 * l + 2} for a in A.values()))
    out = {s for s in closed if all(a.eps[a.index(*s)] < min([e for e, t in zip(a.eps, a.sh) if (t[0], t[1]) not in closed], default=0) for a in A.values())}
    return set() if all({(n, l) for n, l, _ in a.sh} == out for a in A.values()) else out


def one(job):
    name, Z, confs = job
    want = {c: tuple(shells(c)) for c in confs}
    need = list(dict.fromkeys(q for c in want.values() for q in ((member(c, TOP), member(c, TOP - 1)) if series(c) else (c,))))
    try:
        A = solve_all(Z, [text(c) for c in need], strict=False)
    except Exception as e:
        return [dict(spectrum=name, configuration=type(e).__name__)]
    inner = core(A)
    E = {c: energies(a, inner) for c, a in A.items()}
    out = []
    for c, q in want.items():
        if not series(q):
            v = E.get(c)
        else:
            lo, hi = E.get(text(member(q, TOP - 1))), E.get(text(member(q, TOP)))
            x, y, n = TOP ** -3, (TOP - 1) ** -3, q[-1][0] ** -3
            v = None if lo is None or hi is None else tuple(h + (h - k) * (n - x) / (x - y) for h, k in zip(hi, lo))
        if v is not None:
            out.append(dict(spectrum=name, configuration=c, correlation=v[0], polarization=v[1], core=" ".join(f"{n}{'spdf'[l]}" for n, l in sorted(inner))))
    return out


def main(workers=4, charges=(0, 1, 2, 3)):
    T = read()
    J = [(n, int(d.Z.iloc[0]), list(dict.fromkeys(c for a in d.array for c in a.split(">")))) for n, d in T[T.charge.isin(charges)].groupby("spectrum", sort=False)]
    J.sort(key=lambda j: -j[1] * len(j[2]))
    with ProcessPoolExecutor(workers) as ex:
        R = pd.DataFrame([r for q in ex.map(one, J) for r in q])
    R.sort_values(["spectrum", "configuration"]).to_csv(CT / "corrections.csv.gz", index=False, float_format="%.8g", compression=dict(method="gzip", mtime=0))
    print(len(J), "lists;", len(R), "configurations;", int(R.correlation.isna().sum()), "failed")


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 4)
