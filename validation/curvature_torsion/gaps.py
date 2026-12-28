"""Geometry of all shells of all configurations named in the line lists: python gaps.py [workers] [names...]. Writes gaps/<spectrum>.npz; finished files are kept.

Input: nuclear charge, electron number and the names of the configurations. No wavelength is read.
A file holds the names of the configurations, their first row, and one row of geometry.FIELDS per shell. Electrons above n = 11 are continued
from n = 10 and 11 as a power of the effective quantum number, as in scaling_law/model.py.
"""
import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np

from geometry import CT, FIELDS, SL, potentials, shell
from atom import shells
from model import TH, TOP, defect, ion, member, series, text
from terms import solve_all

OUT = CT / "gaps"


def beyond(low, high, n, charge, energies):
    """Row of an electron with principal quantum number n > TOP from the rows of n = TOP - 1 and TOP."""
    q = defect(*energies, TOP - 1, TOP, charge)
    if q is None:
        return None
    x = np.log((n - q[1]) / (TOP - q[1])) / np.log((TOP - q[1]) / (TOP - 1 - q[1]))
    out = high.copy()
    k = [i for i, f in enumerate(FIELDS) if f not in ("n", "l", "w")]
    with np.errstate(all="ignore"):
        out[k] = high[k] * np.abs(high[k] / low[k]) ** x
    out[0] = n
    return np.where(np.isfinite(out), out, np.nan)


def geometry_of(Z, N, confs):
    """{configuration: rows [shells, FIELDS]} for configurations given as text."""
    want = {c: tuple(shells(c)) for c in confs}
    need = list(dict.fromkeys(q for c in want.values() for q in ((member(c, TOP), member(c, TOP - 1)) if series(c) else (c,))))
    A = solve_all(Z, [text(c) for c in need], strict=False)
    R = {}
    for c, a in A.items():
        U = potentials(a)
        R[c] = np.array([shell(a, i, U[i]) for i in range(len(a.sh))], float)
    out = {}
    for name, c in want.items():
        if not series(c):
            if name in R:
                out[name] = R[name]
            continue
        lo, hi = text(member(c, TOP - 1)), text(member(c, TOP))
        if lo in R and hi in R:
            i = [q[:2] for q in A[hi].sh].index((TOP, c[-1][1]))
            j = [q[:2] for q in A[lo].sh].index((TOP - 1, c[-1][1]))
            r = beyond(R[lo][j], R[hi][i], c[-1][0], Z - N + 1, (A[lo].E, A[hi].E))
            if r is not None:
                q = R[hi].copy()
                q[i] = r
                out[name] = q
    return out


def names_of(name):
    """Arrays of a spectrum: from the theory of the survey, or from the frozen label predictions of the later lists."""
    f = TH / f"{name}.npz"
    if f.exists():
        return [str(a) for a in np.load(f)["arrays"]]
    z = np.load(SL / "predictions" / "curves_b.npz")
    return [str(a) for a in z[f"{name}~arrays"]]


def everything():
    new = [k[:-7] for k in np.load(SL / "predictions" / "curves_b.npz").files if k.endswith("~arrays")]
    return [p.stem for p in sorted(TH.glob("*.npz"))] + new


def save(name, arrays):
    Z, N = ion(name)
    G = geometry_of(Z, N, list(dict.fromkeys(c for a in arrays for c in a.split(">"))))
    OUT.mkdir(exist_ok=True)
    if G:
        np.savez_compressed(OUT / f"{name}.npz", confs=np.array(list(G)), first=np.cumsum([0] + [len(r) for r in G.values()]), rows=np.concatenate(list(G.values())).astype(np.float64))
    return len(G)


def load(name):
    z = np.load(OUT / f"{name}.npz")
    r, f = z["rows"], z["first"]
    return {str(c): r[f[i]:f[i + 1]] for i, c in enumerate(z["confs"])}


def one(name):
    t = time.time()
    if (OUT / f"{name}.npz").exists():
        return name, "kept", 0
    try:
        n = save(name, names_of(name))
    except Exception as e:
        return name, f"{type(e).__name__}: {e}"[:200], time.time() - t
    return name, n, time.time() - t


if __name__ == "__main__":
    todo = sys.argv[2:] or everything()
    with ProcessPoolExecutor(int(sys.argv[1]) if len(sys.argv) > 1 else 2) as ex:
        for f in as_completed([ex.submit(one, n) for n in todo]):
            print(*f.result(), flush=True)
