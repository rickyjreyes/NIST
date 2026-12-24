"""Observed curve D(k) against the curve predicted by conventional atomic theory: python compare.py [workers]. Writes match/<spectrum>.npz.

Every curve lives on the grid KG (0.5 to 80); values below three cycles are nan.
obs       the NIST list
twin0/1   the two wave-free twins of the full survey
labels    theory, as many of the strongest lines per array as the list has
total     theory, the strongest lines of all arrays together
"""
import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import json
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from model import FS, SL, TH, select, theory
import fs_engine as F
from fs_data import lines as nist

OUT = SL / "match"


def full(S):
    c = np.full(len(F.KG), np.nan, np.float32)
    v = np.where(np.isfinite(S.curve_main), S.curve_main, 0)
    c[len(F.KG) - len(S.K):] = v
    return c


def trimmed(x):
    """The survey's rule: the outer 0.5% of lines at each end are left out."""
    x = np.sort(x)
    q = int(.005 * len(x))
    return x[q:len(x) - q]


def twin(S, name, i):
    from fs_twins import Twin
    S.cox = tuple(json.loads((FS / "results" / f"{name}.json").read_text())["cox"])
    return Twin(S, F.gen(name, 20, i))


def one(name):
    f = OUT / f"{name}.npz"
    if f.exists():
        return name, "kept"
    S = F.Spectrum(name, nist(name)[0]["wavenumber_cm"].to_numpy())
    q = dict(obs=full(S), k=S.k, A=S.A, phi=S.phi, R=S.R, lo=S.lo, N=S.N)
    for i in (0, 1):
        t = twin(S, name, i)
        q |= {f"twin{i}": full(t), f"k_twin{i}": t.k}
    d = theory(name) if (TH / f"{name}.npz").exists() else None
    if d is not None and len(d["x"]) >= 50:
        q["share"] = float(d["share"]) * float(d["covered"])
        for tag, i in (("labels", select(d)), ("total", select(d, False, S.N))):
            x = trimmed(d["x"][i])
            if np.log(x[-1] / x[0]) < .3:  # too short for three cycles
                continue
            T = F.Spectrum(name, x)
            q |= {tag: full(T), f"k_{tag}": T.k, f"A_{tag}": T.A, f"phi_{tag}": T.phi, f"N_{tag}": T.N}
    np.savez_compressed(f, **q)
    return name, "labels" in q


if __name__ == "__main__":
    import pandas as pd
    OUT.mkdir(exist_ok=True)
    names = sys.argv[2:] or [p.stem for p in TH.glob("*.npz")]
    with ProcessPoolExecutor(int(sys.argv[1]) if len(sys.argv) > 1 else 2) as ex:
        for r in ex.map(one, names):
            print(*r, flush=True)
