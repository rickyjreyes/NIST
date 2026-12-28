"""Predictions for a spectrum whose list is not used at all: python transfer.py seen|unseen [workers]. Writes transfer/<spectrum>.npz.

Known: Z, charge, number of lines.
rule       d-shell ions (nd^N, 3 <= N <= 9, charge 2 or more) get the two resonance arrays nd^N -> nd^(N-1) (n+1)p and
           nd^(N-1) (n+1)s -> nd^(N-1) (n+1)p, and the strongest lines of both together.
neighbour  all others: the arrays, and how the lines are shared among them, come from the nearest spectrum of the same isoelectronic
           sequence in the survey (at most 3 in Z away). All energies and strengths are calculated for the new Z.
For the survey both ways are tried (the rule goes to <spectrum>~rule.npz). On 16 spectra with both, the rule was the better one
(mean match .55 against .43), so unseen d-shell ions use the rule.
"""
import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import re
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
import pandas as pd

from atom import shells
from model import FS, SL, TH, complete, ion, predict, select

OUT = SL / "transfer"


def pool():
    """Survey spectra whose arrays are known: name -> (Z, electrons, lines)."""
    R = pd.read_csv(FS / "ranking.csv").set_index("spectrum").lines
    q = {}
    for f in TH.glob("*.npz"):
        z = np.load(f)
        if float(z["share"]) * float(z["covered"]) >= .5 and R.get(f.stem, 0) >= 200:
            q[f.stem] = (*ion(f.stem), int(R[f.stem]))
    return q


def neighbour(name, Z, N, P):
    c = [(abs(z - Z), -n, k) for k, (z, e, n) in P.items() if e == N and k != name and abs(z - Z) <= 3]
    return min(c)[2] if c else None


def rule(Z, N, conf):
    """The two resonance arrays of a d-shell ion."""
    m = re.search(r"(\d)d(\d*)$", re.sub(r"^.*\]\.?", "", conf))
    if not m or Z - N < 2 or not 3 <= int(m[2] or 1) <= 9:
        return None
    n, w = int(m[1]), int(m[2] or 1)
    core = complete(f"{n}d{w}", N)
    core = tuple(s for s in core if s[:2] != (n, 2))
    f = lambda *x: tuple(sorted(core + x))
    d, s, p = f((n, 2, w)), f((n, 2, w - 1), (n + 1, 0, 1)), f((n, 2, w - 1), (n + 1, 1, 1))
    return pd.Series([1, 1], index=pd.MultiIndex.from_arrays([pd.Index([d, s], tupleize_cols=False), pd.Index([p, p], tupleize_cols=False)]))


def series(z, lines):
    """Arrays and line counts of a cached spectrum, scaled to another number of lines."""
    t, a = z["table"], z["arrays"]
    pairs = [tuple(tuple(shells(c)) for c in str(a[int(i)]).split(">")) for i in t[:, 0]]
    n = t[:, 1] * lines / t[:, 1].sum()
    i = pd.MultiIndex.from_arrays([pd.Index([p[0] for p in pairs], tupleize_cols=False), pd.Index([p[1] for p in pairs], tupleize_cols=False)])
    return pd.Series(n, index=i)


def one(job):
    name, lines, P, how = job
    t, f = time.time(), OUT / f"{name}{'~rule' if how == 'rule' else ''}.npz"
    if f.exists():
        return name, "kept", 0
    from ground import table
    if name not in table():  # beyond uranium: no ground state in the NIST table
        return name, None, 0
    Z, N = ion(name)
    d = rule(Z, N, table()[name]["conf"]) if how != "neighbour" else None
    k = neighbour(name, Z, N, P) if d is None and how != "rule" else None
    n = series(np.load(TH / f"{k}.npz"), lines) if k else d
    if n is not None and not k:
        n = n * lines  # keep enough lines of both arrays
    if n is None:
        return name, None, 0
    try:
        d = predict(Z, N, n)
        if d is None:
            return name, None, 0
        if k:  # counts are shares: round them, at least one line of every array that has half a line
            d["table"][:, 1] = np.floor(d["table"][:, 1] + .5)
            i = select(d)
        else:
            i = select(d, False, lines)
        np.savez_compressed(f, x=np.sort(d["x"][i]), source=k or "rule", table=d["table"], arrays=d["arrays"], lines=lines, available=len(d["x"]))
        return name, k or "rule", time.time() - t
    except Exception as e:
        return name, f"{type(e).__name__}: {e}"[:120], time.time() - t


def unseen():
    """Line counts of the lists that were never opened (60 to 199 lines)."""
    S = pd.read_csv(FS / "inventory_small.csv")
    S = S[S.reason.str.startswith("fewer") & S.lines.between(60, 199)]
    return dict(zip(S.spectrum.str.replace(" ", "_"), S.lines))


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    P = pool()
    if sys.argv[1] == "seen":
        R = pd.read_csv(FS / "ranking.csv")
        want = dict(zip(R.spectrum, R.lines))
        jobs = [(n, c, P, h) for h in ("neighbour", "rule") for n, c in want.items()]
    else:
        jobs = [(n, c, P, "best") for n, c in unseen().items()]
    with ProcessPoolExecutor(int(sys.argv[2]) if len(sys.argv) > 2 else 2) as ex:
        for f in as_completed([ex.submit(one, j) for j in jobs]):
            n, r, s = f.result()
            if r is not None:
                print(n, r, f"{s:.0f}s", flush=True)
    print("done")
