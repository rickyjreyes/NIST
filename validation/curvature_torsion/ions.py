"""Geometry and predicted k for every ion with a known ground state, H to U: python ions.py [workers]. Writes ions.csv (finished rows are kept).

Nothing from any line list is used. a = least bound occupied orbital, b = lowest orbital that a photon can reach from it, both as classical
orbits in the field of the nucleus and the other N - 1 electrons of the ground state.
R1 two modes of the orbit a: k = 4 pi / ln(lambda_1/lambda_0).  R2 two orbitals: k = 4 pi / |ln(lambda_b/lambda_a)|.
"""
import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
import pandas as pd

from geometry import C, CT, FIELDS, MAPS, VERSIONS, NoOrbit, Orbit, gap2, potentials, shell
from atom import EV, LET
from ground import shell_list, table
from model import text
from terms import solve_all

FILE = CT / "ions.csv"
KEEP = ("eps", "energy", "a", "turns", "angle", "p2", "k1", "k2", "loop", "r", "rinv", "tau2", "second", "lam3")


def k_of(ratio, beta=.5):
    """2 pi / |beta ln ratio|: 4 pi / |ln ratio| for an energy that goes as sqrt(lambda)"""
    q = abs(beta * np.log(ratio))
    return 2 * np.pi / q if q > 0 else np.inf


def reached(U, sh, a):
    """Lowest orbital with l changed by one that has room and lies above orbital a."""
    n, l, _ = sh[a]
    full = {s[:2] for s in sh if s[2] == 4 * s[1] + 2}
    e0, best = Orbit(U, n, l).E, None
    for m in (l - 1, l + 1):
        if m < 0:
            continue
        for p in range(max(m + 1, n - 1), n + 4):
            if (p, m) in full:
                continue
            try:
                o = Orbit(U, p, m)
            except NoOrbit:
                continue
            if o.E > e0:
                if best is None or o.E < best.E:
                    best = o
                break
    return best


def one(job):
    name, v = job
    t = time.time()
    Z, N = v["Z"], v["Z"] - v["charge"]
    out = dict(ion=name, Z=Z, charge=v["charge"], electrons=N, ionization_energy=v["ie"])
    try:
        c = shell_list(v["conf"], N)
        if c is None:
            return out | dict(problem="no configuration")
        at = solve_all(Z, [text(c)], strict=False)
        if text(c) not in at:
            return out | dict(problem="no convergence")
        a = at[text(c)]
        i = int(np.argmax(a.eps))
        U = potentials(a)[i]
        s = np.array(shell(a, i, U))
        d = dict(zip(FIELDS, s))
        out |= dict(configuration=text(c[-4:]), outer=text((c[i],)), **{k: d[k] for k in KEEP}, zeta=a.zeta(i))
        out["k_two_modes"] = k_of(d["second"] / d["lam3"])
        for q in VERSIONS:
            out["ionization " + " ".join(q)] = MAPS[q[2]](gap2(s, q[0], q[1])) * EV
        b = reached(U, c, i)
        if b is not None:
            lam = b.ground()
            out |= dict(excited=f"{b.n}{LET[b.l]}", lam_excited=lam, energy_excited=b.E, k_two_orbitals=k_of(lam / d["lam3"]), k_two_orbitals_electron=k_of(lam / d["lam3"], 1.0),
                        k_two_orbits_energy=2 * np.pi / abs(np.log(b.E / d["energy"])), photon_geometry=(np.sqrt(d["lam3"]) - np.sqrt(lam)) * C * EV, photon_orbits=(b.E - d["energy"]) * EV)
        out["problem"] = ""
    except Exception as e:
        out["problem"] = f"{type(e).__name__}: {e}"[:80]
    out["seconds"] = round(time.time() - t, 1)
    return out


if __name__ == "__main__":
    I = table()
    done = pd.read_csv(FILE, keep_default_na=False, na_values=[""]).to_dict("records") if FILE.exists() else []
    have = {d["ion"] for d in done}
    todo = [(n, v) for n, v in I.items() if n not in have]
    if len(sys.argv) > 2:
        todo = todo[::int(sys.argv[2])]
    with ProcessPoolExecutor(int(sys.argv[1]) if len(sys.argv) > 1 else 2) as ex:
        for j, f in enumerate(as_completed([ex.submit(one, q) for q in todo])):
            done.append(f.result())
            if j % 100 == 99:
                print(j + 1, "of", len(todo), flush=True)
                pd.DataFrame(done).to_csv(FILE, index=False, float_format="%.7g")
    T = pd.DataFrame(done).sort_values(["Z", "charge"])
    T.drop(columns=["seconds"]).to_csv(FILE, index=False, float_format="%.7g")
    print(len(T), "ions;", int((T.problem.fillna("") != "").sum()), "without a result")
