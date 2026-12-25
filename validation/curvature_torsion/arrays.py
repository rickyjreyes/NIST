"""One row per transition array of every list: measured mean of ln(wavenumber), Hartree-Fock, and the energies of all geometric versions.

python arrays.py [workers]   writes arrays.csv.gz. Definitions: PROTOCOL.md, A1 to A5.
"""
import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import json
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

from geometry import C, CT, FIELDS, SL, VERSIONS, MAPS, WEIGHTS, gap2
from gaps import OUT as GAPS
from gaps import load
from atom import shells

FS = SL.parent / "full_survey"
CM = 219474.6313632
F = {k: i for i, k in enumerate(FIELDS)}

# value of one electron in a shell, in hartree up to one factor per ion; a photon carries a difference of these
VALUE = {" ".join(v): (lambda r, v=v: MAPS[v[2]](gap2(r, v[0], v[1]))) for v in VERSIONS}
SENS = {f"weight {w:.3g}": (lambda r, w=w: C * np.sqrt(gap2(r, weight=w))) for w in WEIGHTS if abs(w - 2 / 3) > 1e-9}
SENS |= {"mean curvature": lambda r: C * r[:, F["k1"]]}
AXIS = np.array([np.pi / 2, 3 * np.pi / 8, 45 * np.pi / 128, 175 * np.pi / 512, 11025 * np.pi / 32768])  # <1/sin theta> of the density with m = l = 0 to 4
SENS |= {"density around the axis": lambda r: C * AXIS[np.minimum(r[:, 1], 4).astype(int)] * r[:, F["rinv"]]}  # circles around the axis instead of the center
CONTROL = {"HF eigenvalue": lambda r: -r[:, F["eps"]], "energy of the orbit": lambda r: -r[:, F["energy"]], "size of the orbit": lambda r: C / r[:, F["a"]]}
MOMENTUM = "momentum of the orbit"  # sqrt<p^2>: the "wave" versions without their curvature term. Added after the first comparison, not in PROTOCOL.md
CONTROL[MOMENTUM] = lambda r: C * np.sqrt(r[:, F["p2"]])
GEOMETRY = list(VALUE)
PRIMARY = "orbit ground rest"


def photon(A, B, f, everything=False):
    """Energy set free when the electron returns from configuration B to A: value it has in A minus value in B. A, B: rows of the shells."""
    a, b = f(A), f(B)
    if everything:
        return float((A[:, 2] * a).sum() - (B[:, 2] * b).sum())
    wa, wb = ({(r[0], r[1]): r[2] for r in q} for q in (A, B))
    lost = sum(max(r[2] - wb.get((r[0], r[1]), 0), 0) * v for r, v in zip(A, a) if r[2] > wb.get((r[0], r[1]), 0))
    won = sum(max(r[2] - wa.get((r[0], r[1]), 0), 0) * v for r, v in zip(B, b) if r[2] > wa.get((r[0], r[1]), 0))
    return float(lost - won)


def measured(name, new=False):
    """Lines of a list by array: number, mean and standard deviation of ln x; the same for lines with an observed wavelength."""
    import fs_data
    from model import bare, complete, ion, text
    keep = fs_data.raw
    if new:
        from prospective import read_raw
        fs_data.raw = lambda n: read_raw(n)
    try:
        L = fs_data.lines(name)[0]
    finally:
        fs_data.raw = keep
    N = ion(name)[1]
    full = {c: (lambda q: text(q) if q else "")(complete(c, N) if c else None) for c in set(L["conf_i"].map(bare)) | set(L["conf_k"].map(bare))}
    a = L["conf_i"].map(bare).map(full) + ">" + L["conf_k"].map(bare).map(full)
    x = np.log(L["wavenumber_cm"].astype(float))
    c = next((c for c in L if c.startswith("obs_wl")), None)
    o = np.isfinite(fs_data.num(L[c])) if c else np.zeros(len(L), bool)
    g = x.groupby(a)
    q = pd.DataFrame(dict(found=g.size(), ln_measured=g.mean(), width_measured=g.std(ddof=0)))
    return q.join(x[o].groupby(a[o]).agg(["size", "mean"]).rename(columns=dict(size="observed", mean="ln_observed")), how="left")


def rows_of(name, group, Z, N, table, arrays, moments, M=None):
    """Rows of one list. table: array number, lines, Hartree-Fock energy; moments: mean ln x and width of the Hartree-Fock lines; M: measured()."""
    from candidates import NSTAR, slater_total  # noqa: F401
    G, total, rows = load(name) if (GAPS / f"{name}.npz").exists() else {}, {}, []
    ryd = lambda c: -sum(w * (Z - N + 1) ** 2 / 2 / n ** 2 for n, l, w in shells(c))
    for (i, lines, e), (mean, width, _) in zip(table, moments):
        a = arrays[int(i)]
        lo, up = a.split(">")
        q = dict(spectrum=name, set=group, Z=Z, charge=Z - N, electrons=N, array=a, lines=int(lines))
        q |= M.loc[a].to_dict() if M is not None and a in M.index else {}
        q |= {"HF lines": np.exp(mean) / CM if np.isfinite(mean) else np.nan, "HF width": width, "HF total energy": e / CM}
        for c in (lo, up):
            if c not in total:
                total[c] = slater_total(c, Z), ryd(c)
        q |= {"Slater's rules": total[up][0] - total[lo][0], "hydrogen formula": total[up][1] - total[lo][1]}
        if lo in G and up in G:
            for k, f in {**VALUE, **SENS, **CONTROL}.items():
                q[k] = photon(G[lo], G[up], f)
            for k in GEOMETRY:
                q[k + " all"] = photon(G[lo], G[up], VALUE[k], True)
            for k in (MOMENTUM, "size of the orbit"):
                q[k + " all"] = photon(G[lo], G[up], CONTROL[k], True)
        rows.append(q)
    return rows


def one(job):
    name, new = job
    from model import TH, ion
    Z, N = ion(name)
    if new:
        z = np.load(SL / "predictions" / "curves_b.npz")
        t, arrays, m = z[f"{name}~table"], [str(a) for a in z[f"{name}~arrays"]], z[f"{name}~moments"]
    else:
        from candidates import hf_moments
        z = np.load(TH / f"{name}.npz")
        t, arrays = z["table"], [str(a) for a in z["arrays"]]
        m = np.column_stack(hf_moments(name, z))
    return rows_of(name, "later" if new else "survey", Z, N, t, arrays, m, measured(name, new))


def names():
    """Lists whose configuration names cover half of the lines: (name, later?). The survey rule of candidates.py; the lists with frozen label predictions."""
    from candidates import table
    from model import TH
    out = []
    for n in table().spectrum:
        f = TH / f"{n}.npz"
        if f.exists():
            z = np.load(f)
            if float(z["share"]) * float(z["covered"]) >= .5:
                out.append((n, False))
    Q = pd.read_csv(SL / "prospective.csv").set_index("spectrum")
    new = [k[:-7] for k in np.load(SL / "predictions" / "curves_b.npz").files if k.endswith("~arrays")]
    return out + [(n, True) for n in new if np.isfinite(Q.k.get(n, np.nan))]


def main(workers=4):
    J = [j for j in names() if (GAPS / f"{j[0]}.npz").exists()]
    with ProcessPoolExecutor(workers) as ex:
        T = pd.DataFrame([r for q in ex.map(one, J) for r in q])
    T.to_csv(CT / "arrays.csv.gz", index=False, float_format="%.7g", compression=dict(method="gzip", mtime=0))
    print(len(J), "of", len(names()), "lists;", len(T), "arrays;", int(T.found.notna().sum()), "with lines;", int(T[PRIMARY].notna().sum()), "with geometry")
    return T


def read():
    return pd.read_csv(CT / "arrays.csv.gz")


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 4)
