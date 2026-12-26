"""Diatomic molecules from first principles (PROTOCOL.md, Part B): B3LYP / def2-TZVP energies along R, then the radial equation. Input: nuclear charges, masses, the grid of R. No spectroscopic number.

python sr_potential.py [workers]   -> cache/pes_<AB>.json, theory.csv
python sr_potential.py table       -> theory.csv from the cache"""
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.interpolate import make_interp_spline

SR = Path(__file__).resolve().parent
CACHE = SR / "cache"
ELEMENTS = "H Li Be B C N O F Na Mg Al Si P S Cl K Ca Cu Zn Ga Ge As Se Br Rb Sr Ag Cd In Sn Sb Te I Cs Ba Au Hg Tl Pb Bi".split()
PARTNERS = "H O F".split()
PAIRS = "H Li Be B C N O F Na Mg Al Si P S Cl".split()  # with themselves
COARSE = np.array([.75, .85, .95, 1.05, 1.2, 1.4, 1.7])  # times the sum of covalent radii
FINE = np.array([.65, .75, .83, .9, .96, 1.02, 1.1, 1.2, 1.35, 1.55, 1.85, 2.3])  # times the minimum
VMAX, NMAX = 3, 10
CM, BOHR, ME = 219474.6313632, .529177210903, 1822.888486209
D2 = 2.01410177812


def molecules():
    out = [(a, b) for b in PARTNERS for a in ELEMENTS if not (a in PARTNERS and PARTNERS.index(a) < PARTNERS.index(b)) and a != b]
    return out + [(a, a) for a in PAIRS]


def mass(a):
    from pyscf.data import elements as el
    exact = {"H": 1.00782503207, "D": D2, "Li": 7.0160045, "B": 11.0093054, "C": 12., "O": 15.9949146, "F": 18.9984032, "N": 14.003074}
    return exact.get(a) or float(el.ISOTOPE_MAIN[el.charge(a)])


def reduced(a, b):
    return mass(a) * mass(b) / (mass(a) + mass(b))


def energy(a, b, R, spin, start=None):
    from pyscf import dft, gto, lib
    lib.num_threads(1)
    ecp = {q: "def2-tzvp" for q in {a, b} if gto.charge(q) > 36}
    m = gto.M(atom=f"{a} 0 0 0; {b} 0 0 {R}", basis="def2-tzvp", ecp=ecp, spin=spin, verbose=0)
    f = (dft.RKS if spin == 0 else dft.UKS)(m).density_fit()
    f.xc, f.max_cycle = "b3lyp", 80
    f.grids.level = 3
    e = f.kernel(start)
    return (float(e) if f.converged else np.nan), f.make_rdm1()


def curve(a, b):
    """Coarse scan for two multiplicities, fine scan around the lower minimum"""
    from pyscf import gto
    from pyscf.data import radii
    f = CACHE / f"pes_{a}{b}.json"
    if f.exists():
        return
    R0 = (radii.COVALENT[gto.charge(a)] + radii.COVALENT[gto.charge(b)]) * BOHR
    odd, best, out = (gto.charge(a) + gto.charge(b)) % 2, None, dict(a=a, b=b)
    for spin in (odd, odd + 2):
        try:
            e, d = np.full(len(COARSE), np.nan), None
            for i, c in enumerate(COARSE):
                e[i], d = energy(a, b, R0 * c, spin, d)
            i = int(np.nanargmin(e))
            if i == 0:  # very short bond (N2)
                c = np.array([.58, .66])
                e = np.r_[[energy(a, b, R0 * q, spin)[0] for q in c], e]
                x, i = np.r_[c, COARSE], int(np.nanargmin(e))
            else:
                x = COARSE
            if 0 < i < len(e) - 1 and np.isfinite(e[i - 1:i + 2]).all():
                p = np.polyfit(np.log(x[i - 1:i + 2]), e[i - 1:i + 2], 2)
                m = (float(np.polyval(p, -p[1] / 2 / p[0])), spin, float(R0 * np.exp(-p[1] / 2 / p[0])))
                best = min(best, m) if best else m
        except Exception as x:
            out[f"error {spin}"] = repr(x)[:200]
    if best:
        e, d = np.full(len(FINE), np.nan), None
        o = np.argsort(np.abs(FINE - 1))
        for i in sorted(range(len(FINE)), key=lambda j: (FINE[j] < .99, abs(FINE[j] - 1))):  # outwards, then inwards
            if FINE[i] < .99 and d is not None and i == int(np.flatnonzero(FINE < .99)[-1]):
                d = None
            e[i], d = energy(a, b, best[2] * FINE[i], best[1], d)
        out |= dict(spin=best[1], R=(best[2] * FINE).tolist(), E=[None if not np.isfinite(x) else x for x in e])
    CACHE.mkdir(exist_ok=True)
    f.write_text(json.dumps(out))


def solve(R, E, mu, grid=700):
    """Levels E(v, N) in 1/cm, v to VMAX and N to NMAX, from the radial equation (sinc DVR)"""
    ok = np.isfinite(E)
    if ok.sum() < 9:
        return None
    R, E = np.asarray(R)[ok] / BOHR, np.asarray(E)[ok]
    V = make_interp_spline(np.log(R), E, k=5)
    lo, hi = R[0], R[-1]
    r = np.linspace(lo, hi, 4001)
    v = V(np.log(r))
    i = int(v.argmin())
    if not 0 < i < len(r) - 1 or (np.diff(v[:i]) > 0).any():
        return None
    # range where the potential stays below a limit well above the levels used
    w = np.sqrt(np.polyfit(r[i - 20:i + 21] - r[i], v[i - 20:i + 21], 2)[0] * 2 / (mu * ME))
    j = np.flatnonzero(v - v[i] < 14 * w)
    j = j[(j >= np.flatnonzero(np.diff(np.r_[0, (v - v[i] < 14 * w).astype(int)]) == 1)[0])]
    x = np.linspace(r[j[0]], r[j[-1]], grid)
    h, n = x[1] - x[0], np.arange(grid)
    d = n[:, None] - n[None]
    with np.errstate(divide="ignore"):
        T = np.where(d == 0, np.pi ** 2 / 3, 2. * (-1.) ** d / np.where(d == 0, 1, d) ** 2) / (2 * mu * ME * h * h)
    from scipy.linalg import eigh
    P = V(np.log(x)) - v[i]
    out = np.array([eigh(T + np.diag(P + N * (N + 1) / (2 * mu * ME * x * x)), eigvals_only=True, subset_by_index=[0, VMAX]) for N in range(NMAX + 1)]).T
    wall = min(P[-1], P[0])
    return out * CM if out[:, 0].max() < wall else None


def constants(L):
    """omega, omega x, B, alpha, D fitted to levels E(v, N)"""
    v, N = np.meshgrid(np.arange(VMAX + 1) + .5, np.arange(NMAX + 1), indexing="ij")
    j = (N * (N + 1)).ravel().astype(float)
    v = v.ravel()
    X = np.stack([np.ones_like(v), v, -v ** 2, j, -v * j, -j ** 2], 1)
    s = np.abs(X).max(0)
    return (np.linalg.lstsq(X / s, L.ravel(), rcond=None)[0] / s)[1:]


def table():
    T = []
    for a, b in molecules():
        f = CACHE / f"pes_{a}{b}.json"
        d = json.loads(f.read_text()) if f.exists() else {}
        for x, y in ([(a, b), ("D", b) if a == "H" else (a, "D")] if "H" in (a, b) else [(a, b)]):
            L = solve(d["R"], np.array(d["E"], float), reduced(x, y)) if "R" in d else None
            if L is not None:
                T.append(dict(a=x, b=y, unpaired=d["spin"], reduced_mass=reduced(x, y), **dict(zip(("omega", "omega_x", "B", "alpha", "D"), constants(L)))) | {f"E{v}_{n}": L[v, n] - L[0, 0] for v in range(VMAX + 1) for n in range(NMAX + 1)})
    T = pd.DataFrame(T)
    T.to_csv(SR / "theory.csv", index=False, float_format="%.8g")
    return T


if __name__ == "__main__":
    if sys.argv[1:] != ["table"]:
        with ProcessPoolExecutor(int(sys.argv[1]) if len(sys.argv) > 1 else 4) as ex:
            list(ex.map(curve, *zip(*molecules())))
    print(len(table()), "of", len(molecules()), "molecules")
