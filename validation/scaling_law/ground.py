"""Ground-state properties of all 255 spectra from Hartree-Fock: python ground.py [workers]. Writes ground.csv (finished rows are kept)."""
import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import re
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
import pandas as pd

from atom import CM, EV
from model import FS, SL, complete, text
from terms import solve_all

FILE = SL / "ground.csv"


def table():
    from fs_data import ionization
    return ionization()


def shell_list(conf, electrons):
    """[Xe].4f14.5d6 -> full configuration"""
    c = re.sub(r"\([^)]*\)|<[^>]*>|\?", "", conf)
    c = ".".join(x for x in c.split("].")[-1].split("]")[-1].split(".") if x)
    return complete(c, electrons)


def slater(sh, i):
    """Slater's screening constant for one electron of shell i."""
    group = lambda n, l: (n, "sp" if l < 2 else "spdfgh"[l])
    n, l, _ = sh[i]
    order = sorted({group(a, b) for a, b, _ in sh}, key=lambda g: (g[0], "sp d f g h".split().index(g[1])))
    s = 0.0
    for j, (a, b, w) in enumerate(sh):
        w = w - (i == j)
        g, h = group(a, b), group(n, l)
        if g == h:
            s += w * (.30 if n == 1 else .35)
        elif order.index(g) < order.index(h):
            s += w * (1.0 if l >= 2 or a < n - 1 else .85)
    return s


def one(name):
    t = time.time()
    I = table()
    v = I[name]
    Z, N = v["Z"], v["Z"] - v["charge"]
    c = shell_list(v["conf"], N)
    if c is None:
        return dict(spectrum=name, problem="no configuration")
    at = solve_all(Z, [text(c)], strict=False)
    if text(c) not in at:
        return dict(spectrum=name, problem="no convergence")
    a = at[text(c)]
    out = dict(spectrum=name, configuration=text(c))
    o = max(range(len(c)), key=lambda i: a.eps[i])  # least bound shell
    r = max(range(len(c)), key=lambda i: a.mean(i, 1))  # largest shell
    op = [i for i, s in enumerate(c) if s[2] < 4 * s[1] + 2]
    n, l, w = c[o]
    out |= dict(outer=text((c[o],)), energy_outer=-a.eps[o] * EV, radius_outer=a.mean(o, 1), radius_largest=a.mean(r, 1), radius_atom=float(np.sqrt(sum(s[2] * a.mean(i, 2) for i, s in enumerate(c)) / N)))
    dens = a.P[r] ** 2
    out["radius_peak"] = float(a.b.r[dens.argmax()])
    core = [i for i, s in enumerate(c) if s[0] < max(q[0] for q in c)]
    out["radius_core"] = max((a.mean(i, 1) for i in core), default=np.nan)
    out |= dict(zeff_energy=n * float(np.sqrt(max(-2 * a.eps[o], 0))), screening_slater=slater(c, o), zeff_slater=Z - slater(c, o))
    out["zeff_radius"] = (3 * n * n - l * (l + 1)) / 2 / a.mean(o, 1)  # hydrogenic <r> = (3n^2 - l(l+1)) / 2Z
    z = [a.zeta(i) * CM for i, s in enumerate(c) if s[1] and i in (op or [o])]
    out["spin_orbit"] = max(z, default=np.nan)
    f2 = [a.R(2, *[a.P[i]] * 4) * CM for i in op if c[i][1]]
    out["repulsion_F2"] = max(f2, default=np.nan)
    out["coupling_ratio"] = out["spin_orbit"] / out["repulsion_F2"] if f2 else np.nan
    nx = next((k for k, q in I.items() if q["Z"] == Z and q["charge"] == v["charge"] + 1), None)
    if N == 1:
        out["ionization_hf"] = -a.E * EV
    elif nx:
        d = shell_list(I[nx]["conf"], N - 1)
        b = solve_all(Z, [text(d)], strict=False) if d else {}
        if d and text(d) in b:
            out["ionization_hf"] = (b[text(d)].E - a.E) * EV
    out["problem"] = ""
    out["seconds"] = round(time.time() - t, 1)
    return out


if __name__ == "__main__":
    names = pd.read_csv(FS / "ranking.csv").spectrum.tolist()
    done = pd.read_csv(FILE).to_dict("records") if FILE.exists() else []
    todo = [n for n in names if n not in {d["spectrum"] for d in done}]
    with ProcessPoolExecutor(int(sys.argv[1]) if len(sys.argv) > 1 else 1) as ex:
        for f in as_completed([ex.submit(one, n) for n in todo]):
            done.append(f.result())
            print(done[-1]["spectrum"], done[-1].get("seconds"), done[-1]["problem"], flush=True)
            pd.DataFrame(done).to_csv(FILE, index=False, float_format="%.7g")
