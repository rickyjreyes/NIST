"""Scan of every list with the survey's engine, unchanged: python observed.py [workers]. Writes observed/<spectrum>.npz (cached, not in the repository).

curve  D(k) on the survey's grid (nan below three cycles)     k, A, phi  highest peak, its amplitude and phase
y, base, lo                                                    counts in bins of ln x (160 per decade), smooth background, left end
twin   the same curve for a random list with the survey's clumps but no waves (survey spectra only)
"""
import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

import arrays
from geometry import CT, SL

OUT = CT / "observed"


def lines(name, new):
    import fs_data
    keep = fs_data.raw
    if new:
        from prospective import read_raw
        fs_data.raw = lambda n: read_raw(n)
    try:
        return fs_data.lines(name)[0]["wavenumber_cm"].to_numpy(float)
    finally:
        fs_data.raw = keep


def scan(name, x):
    import fs_engine as F
    from observed_theory import full
    S = F.Spectrum(name, x)
    return dict(curve=full(S), k=S.k, A=S.A, phi=S.phi, R=S.R, lo=S.lo, N=S.N, y=S.y, base=S.base), S


def one(job):
    name, new = job
    f = OUT / f"{name}.npz"
    if f.exists():
        return name, "kept"
    q, S = scan(name, lines(name, new))
    q |= dict(new=new)
    m = SL / "match" / f"{name}.npz"
    if not new and m.exists():
        z = np.load(m)
        assert abs(float(z["k"]) - S.k) < 1e-9, name  # the same scan as in the earlier study
        q |= dict(twin=z["twin0"], k_twin=z["k_twin0"])
    OUT.mkdir(exist_ok=True)
    np.savez_compressed(f, **q)
    return name, round(S.k, 2)


if __name__ == "__main__":
    with ProcessPoolExecutor(int(sys.argv[1]) if len(sys.argv) > 1 else 2) as ex:
        n = 0
        for r in ex.map(one, arrays.names()):
            n += 1
    print(n, "lists")
