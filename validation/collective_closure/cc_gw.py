"""Black hole events, sensitivity and remnants (PROTOCOL.md, A5).

python cc_gw.py sensitivity <injection file>   condenses the LVK injections found below 1 false alarm per year -> data/found.npz
python cc_gw.py events <gwtc6_cumulative_clean.csv> <gwtc_v3_frozen...json>   -> data/events.csv, data/frozen.json"""
import hashlib
import json
import sys

import numpy as np
import pandas as pd
from cc_law import CC

DATA = CC / "data"
GEN = 1.0  # false alarms per year
K, AMP, PHASE = 9.7, .38534801946867075, 1.0982350914698238
A_COS, B_SIN, NORM = .17539820818119706, .34311596388867205, 1.051624662201406
ETA = .95162


def chirp(a, b):
    return (a * b) ** .6 / (a + b) ** .2


# ------------------------------------------------------------------ remnants of mergers (fits to numerical relativity)
def isco(a):
    """Energy at the innermost stable orbit of a black hole with spin a"""
    a = np.clip(a, -.9999, .9999)
    z1 = 1 + np.cbrt(1 - a * a) * (np.cbrt(1 + a) + np.cbrt(1 - a))
    z2 = np.sqrt(3 * a * a + z1 * z1)
    r = 3 + z2 - np.sign(a) * np.sqrt((3 - z1) * (3 + z1 + 2 * z2))
    return np.sqrt(1 - 2 / (3 * r))


def final_mass(m1, m2, s1, s2, c1, c2):
    """Barausse, Morozova, Rezzolla 2012. s: spin magnitudes, c: cosines to the orbital axis"""
    q = m2 / m1
    nu = q / (1 + q) ** 2
    a = (s1 * c1 + q * q * s2 * c2) / (1 + q) ** 2
    e = isco(a)
    return (m1 + m2) * (1 - ((1 - e) * nu + 4 * nu ** 2 * (4 * .04827 + 16 * .01707 * a * (a + 1) + e - 1)))


def final_spin(m1, m2, s1, s2, c1, c2, c12):
    """Barausse, Rezzolla 2009. c12: cosine between the spins"""
    q = m2 / m1
    nu = q / (1 + q) ** 2
    q2 = q * q
    l = 2 * np.sqrt(3) - 3.51712 * nu + 2.5763 * nu ** 2 + -.1229 / (1 + q2) ** 2 * (s1 ** 2 + s2 ** 2 * q2 * q2 + 2 * s1 * s2 * q2 * c12) + (.4537 * nu - 2.8904 + 2) / (1 + q2) * (s1 * c1 + s2 * q2 * c2)
    a = np.sqrt(np.maximum(s1 ** 2 + (s2 * q2) ** 2 + 2 * s1 * s2 * q2 * c12 + 2 * (s1 * c1 + s2 * q2 * c2) * l * q + (l * q) ** 2, 0)) / (1 + q) ** 2
    return np.minimum(a, .998)


def recoil(m1, m2, x1, x2, g):
    """Lousto and others 2012, km/s. x: spin vectors, z along the orbital axis"""
    q = m2 / m1
    nu = q / (1 + q) ** 2
    vm = 1.2e4 * nu ** 2 * (1 - q) / (1 + q) * (1 - .93 * nu)
    d = (q[:, None] * x2 - x1) / (1 + q[:, None])
    S = (x1 + q[:, None] ** 2 * x2) / (1 + q[:, None]) ** 2
    vs = 6.9e3 * nu ** 2 * d[:, 2]
    t = 2 * S[:, 2]
    vp = 16 * nu ** 2 * np.hypot(d[:, 0], d[:, 1]) * (3677.76 + 2481.21 * t + 1792.45 * t ** 2 + 1506.52 * t ** 3) * np.cos(g.uniform(0, 2 * np.pi, len(q)))
    x = np.deg2rad(145)
    return np.sqrt(vm ** 2 + 2 * vm * vs * np.cos(x) + vs ** 2 + vp ** 2)


# ------------------------------------------------------------------ data
def comoving(z, kappa=3):
    """dV/dz (1+z)^(kappa-1), normalized up to z = 2; flat universe, matter 0.3065"""
    g = np.linspace(0, 3, 3001)
    e = np.sqrt(.3065 * (1 + g) ** 3 + .6935)
    d = np.r_[0, np.cumsum((1 / e[1:] + 1 / e[:-1]) / 2 * np.diff(g))]
    v = d ** 2 / e * (1 + g) ** (kappa - 1)
    return np.interp(z, g, v) / np.trapezoid(v[g <= 2], g[g <= 2])


def sensitivity(path):
    """Share of sources that are found, on a grid of ln(chirp mass) and mass ratio: injections found by any search below GEN per year, reweighted to
    spins of uniform size and direction and a merger rate growing as (1+z)^3. Smoothed by a polynomial in both variables"""
    import h5py
    with h5py.File(path) as f:
        d, total = f["events"], float(f.attrs["total_generated"])
        far = [n for n in d.dtype.names if n.endswith("_far")]
        q = [n for n in d.dtype.names if n.startswith("lnpdraw_mass1")][0]
        keep = []
        for i in range(0, len(d), 200000):
            x = d[i:i + 200000]
            x = x[np.min([x[n] for n in far], 0) < GEN]
            s = [np.log(4 * np.pi * sum(x[f"spin{j}{c}"] ** 2 for c in "xyz")) for j in "12"]
            keep.append(np.array([x["mass1_source"], x["mass2_source"], np.log(x["weights"]) - x[q] - s[0] - s[1] + np.log(comoving(x["redshift"]))]))
    m1, m2, w = np.concatenate(keep, 1)
    ok = (m1 > 3) & (m2 > 3)
    l, r, u = np.log(chirp(m1, m2))[ok], np.log(m2 / m1)[ok], (np.exp(w) / total / (m1 * m2))[ok]
    L, R = np.arange(1., 5.3, .1), np.log([.15, .3, .45, .6, .75, .9, 1.])
    h, h2 = (np.histogram2d(l, r, (L, R), weights=u ** p)[0] for p in (1, 2))
    x, y = (L[1:] + L[:-1]) / 2, (R[1:] + R[:-1]) / 2
    e, n = h / (.1 * np.diff(R)[None]), h ** 2 / np.maximum(h2, 1e-300)
    X, Y = np.meshgrid(x, y, indexing="ij")
    inside = np.exp(X) * 2 ** .2 * np.exp(Y / 2) > 3.4  # the whole cell has a second mass above 3
    ok = (n > 20) & inside
    t = lambda a, b: np.stack([((a - 3.2) / 2) ** i * b ** j for i in range(8) for j in range(3)], -1)
    c = np.linalg.lstsq(t(X, Y)[ok] * np.sqrt(np.minimum(n, 400))[ok][:, None], np.log(e[ok]) * np.sqrt(np.minimum(n, 400))[ok], rcond=None)[0]
    res = (t(X, Y) @ c - np.log(np.where(ok, e, 1)))[ok]
    json.dump(dict(coefficients=c.tolist(), found=int(len(m1)), used=int(len(l)), generated=total, rms_of_fit=float(np.sqrt(np.average(res ** 2, weights=np.minimum(n, 400)[ok]))), file=str(path).split("/")[-1], source="https://zenodo.org/records/19500052"), open(DATA / "sensitivity.json", "w"), indent=1)
    print(open(DATA / "sensitivity.json").read()[-250:])


_C = None


def found(l, q):
    """ln of the share of sources found (up to a constant) for ln(chirp mass) l and mass ratio q"""
    global _C
    if _C is None:
        _C = np.array(json.loads((DATA / "sensitivity.json").read_text())["coefficients"])
    x, y = (np.clip(l, 1.1, 5.1) - 3.2) / 2, np.log(np.clip(q, .15, 1))
    return sum(_C[3 * i + j] * x ** i * y ** j for i in range(8) for j in range(3))


def events(table, frozen):
    T = pd.read_csv(table)
    T = T[(T.is_primary_entry.astype(str) == "True") & T.M_chirp.notna() & (T.p_astro >= .5)].copy()
    F = json.loads(open(frozen).read())
    T["set"] = np.where(T.catalog_version == "GWTC-5.0", "GWTC-5", np.where(T.catalog_version == "GWTC-6.0", "GWTC-6", "training"))
    T["error"] = (T.M_chirp_upper - T.M_chirp_lower) / (2 * 1.645 * T.M_chirp)
    T[["commonName", "catalog_version", "set", "M_chirp", "error", "mass_1_source", "mass_2_source", "redshift", "chi_eff"]].sort_values("commonName").to_csv(DATA / "events.csv", index=False, float_format="%.6g")
    json.dump(dict(train_ell=F["train_ell"], bandwidth=F["selected_bandwidth"], sources={p.split("/")[-1]: hashlib.sha256(open(p, "rb").read()).hexdigest() for p in (table, frozen)}, repository="https://github.com/rickyjreyes/GWTC"), open(DATA / "frozen.json", "w"))
    a, b = np.sort(np.log(T.M_chirp[T.set == "training"])), np.sort(F["train_ell"])
    print(T.set.value_counts().to_dict(), "training as frozen:", len(a), len(b), len(a) == len(b) and np.allclose(a, b))


if __name__ == "__main__":
    DATA.mkdir(exist_ok=True)
    {"sensitivity": sensitivity, "events": events}[sys.argv[1]](*sys.argv[2:])
