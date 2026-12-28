"""Candidate laws for k, all scored the same way: python candidates.py [null draws]. Writes candidates.csv.

Every law gives each spectrum a score function s(k) between 0 and 1. Its predictive density for the best k is
    p(k) = p0(k) exp(b s(k)) / sum,   b >= 0,
p0 being the distribution of k over the spectra outside the fold (kernel estimate, cut at three cycles). b and every constant of the law are fitted
on the other folds. Gain = mean of ln p(k)/p0(k) over the held-out spectra: 0 means that the law knows nothing. Where a law says nothing it gets 0.

Folds: leave one element out; leave one isoelectronic sequence out.
p: k drawn from p0 for every spectrum, and the whole fit repeated.  Twins: the same law on the wave-free twins of the survey.
"""
import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import json
import sys

import numpy as np
import pandas as pd

from model import FS, SL, TH, bare
import fs_engine as F
from relations import holm

KG = F.KG
C = np.arange(0, len(KG), 4)  # coarse grid for the normalization
KC = KG[C]
BETA = np.r_[0, np.geomspace(.25, 24, 28)]
BB = np.array([0, .5, 1, 1.5, 2.2, 3, 4, 6, 9])  # for laws that name one k
TAU = np.array([.03, .08, .2])
HAT = np.geomspace(2, 400, 220)
K_STAR = 4 * np.pi / np.log(1.5)
K1 = 1 / np.linspace(1 / 40, 1 / 3, 400)  # base frequencies of the harmonic law


def table():
    R = pd.read_csv(FS / "ranking.csv").merge(pd.read_csv(FS / "properties.csv").drop(columns=["k", "stable", "amplitude", "lines", "unseen"]), on="spectrum")
    G = pd.read_csv(SL / "ground.csv").drop(columns=["configuration"])
    R = R.merge(G, on="spectrum", how="left")
    R = R[R.lines >= 200].sort_values(["Z", "charge"]).reset_index(drop=True)
    R["length"] = 2 * np.pi * R.cycles / R.k  # range of the list in ln x
    R["stage"] = R.charge + 1
    return R


class Data:
    """k of every spectrum and its distribution p0 outside the fold."""

    def __init__(self, T, k, fold):
        self.T, self.n, self.fold = T, len(T), fold
        self.kmin = np.maximum(KG[0], 6 * np.pi / T.length.to_numpy())
        k = np.asarray(k, float)
        d, r = (KC[:, None] - k[None]) / 4, (KC[:, None] - (2 * KG[-1] - k)[None]) / 4
        ker = np.exp(-d * d / 2) + np.exp(-r * r / 2)  # reflected at 80
        out = (fold[None] != fold[:, None]).astype(float)
        p = out @ ker.T + 1e-3 * out.sum(1)[:, None]
        p = np.where(KC[None] >= self.kmin[:, None] - .07, p, 0)
        self.P0 = p / p.sum(1, keepdims=True)
        self.set(k)

    def set(self, k):
        self.k = np.asarray(k, float)
        self.j = np.abs(KG[None] - self.k[:, None]).argmin(1)

    def draw(self, g):
        c = self.P0.cumsum(1)
        return KC[np.minimum((g.random(self.n)[:, None] > c).sum(1), len(KC) - 1)]

    def norms(self):
        """ln sum p0 exp(b bump(k; h, tau)) for h on HAT: [spectra, tau, beta, h]"""
        if not hasattr(self, "_n"):
            d = (np.log(KC)[None] - np.log(HAT)[:, None])[None] / TAU[:, None, None]
            u = np.exp(-d * d / 2)
            self._n = np.log(np.stack([np.exp(b * u).reshape(-1, len(KC)) @ self.P0.T for b in BB], 1)).reshape(len(TAU), len(HAT), len(BB), self.n).transpose(3, 0, 2, 1)
        return self._n


class Curves:
    """A law that gives a whole curve s(k); only b is fitted."""

    def __init__(self, S):
        self.S = np.where(np.isfinite(S), S, 0)
        self.applies = int((self.S.max(1) > 0).sum())

    def gains(self, D):
        if getattr(self, "of", None) is not D.P0:
            self.of = D.P0
            self.Z = np.log(np.stack([(D.P0 * np.exp(b * self.S[:, C])).sum(1) for b in BETA]))
        return BETA[:, None] * self.S[np.arange(D.n), D.j][None] - self.Z


class Points:
    """A law that names one k for every spectrum, for each setting of its constants: hats(D) -> [settings, spectra]."""

    def __init__(self, hats, applies=None):
        self.hats, self.applies = hats, applies

    def gains(self, D):
        H = np.atleast_2d(self.hats(D))
        self.applies = int(np.isfinite(H).any(0).sum())
        N, i = D.norms(), np.arange(D.n)
        ok = np.isfinite(H) & (H > 0)
        lh = np.log(np.where(ok, H, 10.0))
        q = np.clip(np.round((lh - np.log(HAT[0])) / np.log(HAT[1] / HAT[0])).astype(int), 0, len(HAT) - 1)
        d = np.log(D.k)[None] - np.log(HAT)[q]
        out = []
        for a, t in enumerate(TAU):
            u = np.exp(-d * d / 2 / t / t)
            for m, b in enumerate(BB):
                out.append(np.where(ok, b * u - N[i[None], a, m, q], 0))
        return np.concatenate(out)


class Harmonics:
    """k = n k1 with one k1 between 3 and 40 for all spectra: s = (1 + cos(2 pi k / k1)) / 2."""
    applies = None

    def gains(self, D):
        self.applies = D.n
        if getattr(self, "of", None) is not D.P0:
            self.of, s = D.P0, (1 + np.cos(2 * np.pi * KC[None] / K1[:, None])) / 2
            self.Z = np.log(np.stack([np.exp(b * s) @ D.P0.T for b in BB]))  # [b, k1, spectra]
        u = (1 + np.cos(2 * np.pi * D.k[None] / K1[:, None])) / 2
        return (BB[:, None, None] * u[None] - self.Z).reshape(-1, D.n)


def held_out(G, fold):
    """Settings chosen on the other folds; gain of every spectrum."""
    t, out = G.sum(1), np.zeros(G.shape[1])
    for v in np.unique(fold):
        m = fold == v
        out[m] = G[(t - G[:, m].sum(1)).argmax()][m]
    return out


# ------------------------------------------------------------------- laws that name one k
def universal(D):
    return np.repeat(np.geomspace(8, 78, 160)[:, None], D.n, 1)


def over_length(D):
    return np.geomspace(19, 420, 160)[:, None] / D.T.length.to_numpy()[None]


def power(col):
    def f(D):
        x = np.log(np.maximum(D.T[col].to_numpy(float), 1e-9))
        x = x - np.nanmedian(x)
        a, s = np.meshgrid(np.geomspace(10, 78, 24), np.linspace(-1.5, 1.5, 21))
        return a.ravel()[:, None] * np.exp(s.ravel()[:, None] * x[None])
    return f


def neighbour(key, near):
    def f(D):
        a, z, h = D.T[key].to_numpy(), D.T[near].to_numpy(float), np.full(D.n, np.nan)
        d = np.where((a[:, None] == a[None]) & ~np.eye(D.n, dtype=bool), np.abs(z[:, None] - z[None]), np.inf)
        m = d.min(1)
        for i in np.flatnonzero(m <= 2):
            h[i] = np.exp(np.log(D.k[d[i] == m[i]]).mean())
        return h
    return f


def refit(cols, D, k):
    """ln k = a + sum b_i ln x_i by a mixture fit (line plus uniform), refitted for every fold."""
    X = np.column_stack([np.ones(D.n)] + [np.log(np.maximum(D.T[c].to_numpy(float), 1e-9)) for c in cols])
    X = np.where(np.isfinite(X), X, 0)
    y, H = np.log(k), {}
    for v in np.unique(D.fold):
        t = np.flatnonzero(D.fold != v)
        w = np.ones(len(t))
        for _ in range(15):
            q = np.sqrt(w)[:, None]
            b = np.linalg.lstsq(X[t] * q, y[t] * q[:, 0], rcond=None)[0]
            r = y[t] - X[t] @ b
            s = max(.05, float(np.sqrt((w * r * r).sum() / w.sum())))
            p = np.exp(-r * r / 2 / s / s) / s / 2.5066
            w = p / (p + .5)
        H[v] = np.exp(X @ b)
    return H


class Regression:
    def __init__(self, cols):
        self.cols, self.applies = cols, None

    def held(self, D):
        H = refit(self.cols, D, D.k)
        self.applies, out = D.n, np.zeros(D.n)
        for v, h in H.items():
            G = Points(lambda _, h=h: h).gains(D)
            m = D.fold == v
            out[m] = G[(G.sum(1) - G[:, m].sum(1)).argmax()][m]
        return out


def run(law, D):
    return law.held(D) if isinstance(law, Regression) else held_out(law.gains(D), D.fold)


# ------------------------------------------------------------------- score functions
def comb(L, offset=0.0):
    """s = (1 + cos(k L)) / 2: highest where k L = 2 pi n."""
    L = np.asarray(L, float)
    S = (1 + np.cos(KG[None] * L[:, None] - offset)) / 2
    return np.where(np.isfinite(S), S, 0)


def from_match(T, tag):
    S = np.zeros((len(T), len(KG)))
    for i, n in enumerate(T.spectrum):
        f = SL / "match" / f"{n}.npz"
        if f.exists():
            z = np.load(f)
            if tag in z and float(z["share"]) >= .5:
                c = np.nan_to_num(z[tag].astype(float))
                S[i] = c / c.max()
    return S


def from_versions(T, folder="ordinary"):
    """Mean of the normalized curves of 200 theoretical versions (ordinary.py): what stays after the known error of the theory."""
    S = np.zeros((len(T), len(KG)))
    for i, n in enumerate(T.spectrum):
        f = SL / folder / f"{n}.npz"
        if f.exists():
            c = np.load(f)["score"]
            S[i, len(KG) - len(c):] = c
    return S


def array_curve(n, z, energy):
    """|sum_a N_a exp(i k ln E_a)|^2 with the arrays' line counts and energies from `energy(name, table)`."""
    e, w = energy(n, z)
    ok = np.isfinite(e) & (np.abs(e) > 0)
    s = np.abs((w[ok, None] * np.exp(1j * KG[None] * np.log(np.abs(e[ok]))[:, None])).sum(0)) ** 2
    return s / s.max()


def arrays_only(T, energy):
    S = np.zeros((len(T), len(KG)))
    for i, n in enumerate(T.spectrum):
        f = TH / f"{n}.npz"
        if not f.exists():
            continue
        z = np.load(f)
        if float(z["share"]) * float(z["covered"]) < .5:
            continue
        S[i] = array_curve(n, z, energy)
    return S


def hf_energy(n, z):
    return z["table"][:, 2], z["table"][:, 1]


def measured_logs(n):
    """ln x of the listed lines, grouped by array."""
    from fs_data import lines as nist
    from model import complete, ion, text
    L = nist(n)[0]
    N = ion(n)[1]
    name = {c: (lambda q: text(q) if q else "")(complete(c, N) if c else None) for c in set(L["conf_i"].map(bare)) | set(L["conf_k"].map(bare))}
    a = L["conf_i"].map(bare).map(name) + ">" + L["conf_k"].map(bare).map(name)
    return np.log(L["wavenumber_cm"]).groupby(a)


def gaussian_arrays(T, moments):
    """Closed form: |sum_a N_a exp(i k m_a - k^2 s_a^2 / 2)|^2 (1 - exp(-k^2 q^2 / 2))^2, with the mean m_a and the width s_a of ln x in
    every array and the width q of the survey's smooth background, which removes everything slower than itself."""
    S = np.zeros((len(T), len(KG)))
    q = F.etv.SIGMA * np.log(10) / 160
    for i, n in enumerate(T.spectrum):
        f = TH / f"{n}.npz"
        if f.exists():
            z = np.load(f)
            if float(z["share"]) * float(z["covered"]) >= .5:
                m, s, w = moments(n, z)
                ok = np.isfinite(m) & np.isfinite(s)
                a = (w[ok, None] * np.exp(1j * KG[None] * m[ok, None] - (KG[None] * s[ok, None]) ** 2 / 2)).sum(0)
                S[i] = np.abs(a) ** 2 * (1 - np.exp(-(KG * q) ** 2 / 2)) ** 2
                S[i] /= S[i].max()
    return S


def hf_moments(n, z):
    from model import select
    i = select(z)
    l, a = np.log(z["x"][i]), z["array"][i]
    t = z["table"]
    m = [l[a == int(r)] for r in t[:, 0]]
    return np.array([v.mean() if len(v) else np.nan for v in m]), np.array([v.std() if len(v) else np.nan for v in m]), t[:, 1]


def measured_moments(n, z):
    g = measured_logs(n)
    m, s = g.mean(), g.std(ddof=0)
    k = [str(z["arrays"][int(i)]) for i in z["table"][:, 0]]
    return np.array([m.get(c, np.nan) for c in k]), np.array([s.get(c, np.nan) for c in k]), z["table"][:, 1]


NSTAR = {1: 1.0, 2: 2.0, 3: 3.0, 4: 3.7, 5: 4.0, 6: 4.2, 7: 4.3}


def slater_total(conf, Z):
    from atom import shells
    from ground import slater
    sh = shells(conf)
    return -sum(w * ((Z - slater(sh, i)) / NSTAR.get(n, n - 2.7)) ** 2 / 2 for i, (n, l, w) in enumerate(sh))


def slater_energy(n, z):
    from model import ion
    Z = ion(n)[0]
    E = {c: slater_total(c, Z) for a in z["arrays"] for c in str(a).split(">")}
    return np.array([E[str(z["arrays"][int(i)]).split(">")[1]] - E[str(z["arrays"][int(i)]).split(">")[0]] for i in z["table"][:, 0]]) * 219474.63, z["table"][:, 1]


def rydberg_energy(n, z):
    """Hydrogen formula with the ion's charge: outer electron only."""
    from atom import shells
    from model import ion
    Z, N = ion(n)
    f = lambda c: -sum(w * (Z - N + 1) ** 2 / 2 / m ** 2 for m, l, w in shells(c))
    e = [[f(c) for c in str(z["arrays"][int(i)]).split(">")] for i in z["table"][:, 0]]
    return np.array([b - a for a, b in e]) * 219474.63, z["table"][:, 1]


def build(T):
    A = np.array(T.mass.fillna(2.5 * T.Z), float)
    nucleus = 1.2 * A ** (1 / 3) * 1e-5 / .529177  # Bohr radii
    ln = np.log
    return {
        # Wave Confinement Theory, and what follows from scale invariance
        "WCT: 4 pi / ln(3/2) for all": (Points(lambda D: np.full(D.n, K_STAR)), 0, "WCT"),
        "WCT: whole turns in the range of the list": (Curves(comb(T.length)), 0, "WCT"),
        "confinement between shell radii": (Curves(comb(2 * ln(T.radius_largest / T.radius_core))), 0, "WCT"),
        "confinement between nucleus and atom": (Curves(comb(2 * ln(T.radius_largest / nucleus))), 0, "WCT"),
        "scale invariance: one free k for all": (Points(universal), 1, "scale invariance"),
        "harmonics of one free base frequency": (Harmonics(), 1, "WCT"),
        "coverage: k = c / range": (Points(over_length), 1, "coverage"),
        "power law in Z": (Points(power("Z")), 2, "empirical"),
        "power law in charge + 1": (Points(power("stage")), 2, "empirical"),
        "power law in electron number": (Points(power("electrons")), 2, "empirical"),
        "power law in ionization energy": (Points(power("ionization_energy")), 2, "empirical"),
        "power law in effective charge": (Points(power("zeff_energy")), 2, "empirical"),
        "power law in radius": (Points(power("radius_largest")), 2, "empirical"),
        "power law in Z, charge, effective charge, radius": (Regression(["Z", "stage", "zeff_energy", "radius_largest"]), 5, "empirical"),
        "same k as the isoelectronic neighbour": (Points(neighbour("electrons", "Z")), 0, "empirical"),
        "same k as the neighbouring ion": (Points(neighbour("Z", "charge")), 0, "empirical"),
        # conventional atomic structure; no line position is used
        "arrays, hydrogen formula": (Curves(arrays_only(T, rydberg_energy)), 0, "atomic structure"),
        "arrays, Slater screening": (Curves(arrays_only(T, slater_energy)), 0, "atomic structure"),
        "arrays, Hartree-Fock energies": (Curves(arrays_only(T, hf_energy)), 0, "atomic structure"),
        "arrays, Hartree-Fock means and widths (closed form)": (Curves(gaussian_arrays(T, hf_moments)), 0, "atomic structure"),
        "lines, Hartree-Fock, strongest overall": (Curves(from_match(T, "total")), 0, "atomic structure"),
        "lines, Hartree-Fock, counts per array": (Curves(from_match(T, "labels")), 0, "atomic structure"),
        "lines, Hartree-Fock, averaged over its energy error": (Curves(from_versions(T)), 0, "atomic structure"),
        # uses the positions: a description, not a prediction
        "arrays, measured means and widths (closed form)": (Curves(gaussian_arrays(T, measured_moments)), 0, "description"),
    }


def main(draws=300, only=""):
    T = table()
    tw = {n: json.loads((FS / "twins" / f"{n}.json").read_text())["twins"] for n in T.spectrum}
    el, iso, st = T.Z.to_numpy(), T.electrons.to_numpy(), T.stable.to_numpy()
    D, E = Data(T, T.k, el), Data(T, T.k, iso)
    W = [Data(T, [tw[n][i]["k"] for n in T.spectrum], el) for i in (0, 1)]
    rows, each = [], {}
    for name, (law, free, kind) in build(T).items():
        if only not in name:
            continue
        a, b = run(law, D), run(law, E)
        w = np.mean([run(law, q) for q in W], 0)
        g, z, true = np.random.default_rng(7), [], D.k
        for _ in range(draws if not isinstance(law, Regression) else draws // 10):
            D.set(D.draw(g))
            z.append(run(law, D).sum())
        D.set(true)
        z = np.array(z)
        if isinstance(law, Curves):
            law.of = None
        each[name] = a
        rows.append(dict(law=name, kind=kind, constants=free, applies=law.applies, total_element=a.sum(), total_sequence=b.sum(), gain_element=a.mean(), gain_sequence=b.mean(), se=a.std() / np.sqrt(len(a)), gain_stable=a[st].mean(), gain_twins=w.mean(), total_twins=w.sum(), null_mean=z.mean(), null_max=z.max(), p=(np.sum(z >= a.sum()) + 1) / (len(z) + 1), draws=len(z)))
        print(f"{name:55s} n={law.applies:3d} total {a.sum():6.1f} sequences {b.sum():6.1f} twins {w.sum():5.1f} null {z.mean():5.1f} max {z.max():5.1f} p {rows[-1]['p']:.4f}", flush=True)
    Q = pd.DataFrame(rows)
    q = Q.kind != "description"
    Q.loc[q, "p_holm"] = holm(Q.p[q].to_numpy())
    Q = Q.sort_values("total_element", ascending=False)
    if not only:
        Q.to_csv(SL / "candidates.csv", index=False, float_format="%.5g")
        pd.DataFrame(each, index=T.spectrum).to_csv(SL / "candidates_each.csv", float_format="%.4g")


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 300, sys.argv[2] if len(sys.argv) > 2 else "")
