"""First-principles map of the two resonance arrays for all d-shell ions: python dshell_map.py [workers]. Writes dshell_map.csv.

nd^N, n = 3, 4, 5, N = 1 to 9, charge 2 to 8. E_low: nd^(N-1) (n+1)s -> nd^(N-1) (n+1)p, no change of n. E_high: nd^N -> nd^(N-1) (n+1)p, n rises by one.
k1 = 2 pi / ln(E_high / E_low) is the interference frequency of first order; order m gives m k1. Average energies of the configurations, Hartree-Fock, nothing fitted.
"""
import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

from atom import CM
from model import SL, complete, text
from terms import solve_all

ROW = {3: ("Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr", 21), 4: ("Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe", 39), 5: ("Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn", 71)}
CORE = {3: 18, 4: 36, 5: 68}


def one(job):
    n, Z, N = job
    el = CORE[n] + N
    c = tuple(s for s in complete(f"{n}d{N}", el) if s[:2] != (n, 2))
    f = lambda *x: text(tuple(sorted(c + tuple(s for s in x if s[2]))))
    d, s, p = f((n, 2, N)), f((n, 2, N - 1), (n + 1, 0, 1)), f((n, 2, N - 1), (n + 1, 1, 1))
    a = solve_all(Z, [d, s, p], strict=False)
    if len(a) < 3:
        return None
    lo, hi = (a[p].E - a[s].E) * CM, (a[p].E - a[d].E) * CM
    i = a[p].index(n + 1, 1)
    r = lambda q, m, l: a[q].mean(a[q].index(m, l), 1)
    sym = ROW[n][0].split()[Z - ROW[n][1]]
    return dict(ion=f"{sym} {Z - el + 1}", element=sym, row=n, Z=Z, charge=Z - el, electrons=el, N=N, E_low=lo, E_high=hi, zeta_p=a[p].zeta(i) * CM, zeta_d=a[d].zeta(a[d].index(n, 2)) * CM, radius_d=r(d, n, 2), radius_s=r(s, n + 1, 0), radius_p=r(p, n + 1, 1))


if __name__ == "__main__":
    J = [(n, Z, N) for n in ROW for Z in range(ROW[n][1], ROW[n][1] + 16) for N in range(1, 10) if 2 <= Z - CORE[n] - N <= 8]
    with ProcessPoolExecutor(int(sys.argv[1]) if len(sys.argv) > 1 else 2) as ex:
        T = pd.DataFrame([r for r in ex.map(one, J) if r])
    T["ratio"] = T.E_high / T.E_low
    T["k1"] = np.where(T.ratio > 1, 2 * np.pi / np.log(T.ratio.clip(lower=1.0001)), np.nan)
    T.to_csv(SL / "dshell_map.csv", index=False, float_format="%.6g")
    print(len(J), len(T))
