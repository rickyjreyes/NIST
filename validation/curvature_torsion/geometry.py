"""Curvature and torsion of atomic orbitals, and the eigenvalues of H = -d2/ds2 + a (kappa^2 + tau^2) on the curves they define. Atomic units.

Four curves follow from an atom without a choice of numbers (derivation: MANUSCRIPT.md, sections 3 and 4):

orbit   the classical orbit that belongs to a level (n, l): angular momentum l + 1/2, radial action n - l - 1/2, in the potential of the
        Hartree-Fock atom. The same curve for all m, defined for every l, curvature positive everywhere, torsion zero for a central force.
loop    the streamlines of the probability current of the electron, spin included: circles around the axis, curvature 1/(r sin theta),
        torsion zero. The orbital state with m = l and spin up, averaged with the current itself.
ring    one circle with the mean radius <r> of the orbital: the crudest version.
density one circle with the mean curvature <1/r> of the orbital, averaged with the density.

shell(a, i) gives the numbers of one shell; gap(row, version) turns them into sqrt(lambda), an inverse length.
"""
import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import sys
from math import pi, sqrt
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.linalg import eigh_tridiagonal
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import brentq

CT = Path(__file__).resolve().parent
SL = CT.parent / "scaling_law"
sys.path[:0] = [str(SL)]
from atom import C, EV, threej0  # noqa: E402

TRIAD = 2 / 3  # equal weights of tangent, normal and binormal
SPIN = 1 / 4  # a spin-1/2 that is locked to the frame
NODES = 480  # points on half a radial period
WEIGHTS = (1 / 4, 1 / 3, 1 / 2, 2 / 3, 1.0)  # factors of kappa^2 whose eigenvalues are kept


# ------------------------------------------------------------------- the potential of a Hartree-Fock atom
def potentials(a, width=.2):
    """Local potential of one electron of every shell: nucleus, the other N - 1 electrons, and its exchange with them as a local average.

    The exchange operator divided by the orbital is singular at the nodes. Numerator and density are therefore averaged over the distance between
    nodes: a Gaussian of the given width in ln r. Falls off as -(Z - N + 1)/r."""
    b, sh = a.b, a.sh
    D = [p * p for p in a.P]
    J = [b.Y(0, d) for d in D]
    tot = sum(w * j for w, j in zip(a.w, J))
    x = np.linspace(np.log(b.r[0]), np.log(b.r[-1]), 2000)
    r = np.exp(x)
    on = lambda y: CubicSpline(np.log(b.r), y)(x)
    mean = lambda y: gaussian_filter1d(np.interp(x, np.log(b.r), y), width / (x[1] - x[0]), mode="nearest")
    vn, U = on(-b.r * b.vn), []
    for i, (_, l, wi) in enumerate(sh):
        ex = J[i] * D[i]  # exchange density: whatever is not the direct field of the N - 1 others
        if not a.closed[i]:
            own = J[i] - sum((2 * l + 1) / (4 * l + 1) * threej0(l, k, l) ** 2 * b.Y(k, D[i]) for k in range(2, 2 * l + 1, 2))
            ex = (wi - 1) * (own - J[i]) * D[i]
        for j, (_, lj, wj) in enumerate(sh):
            if j == i and not a.closed[i]:
                continue
            pp = a.P[i] * a.P[j]
            for k in range(abs(l - lj), l + lj + 1, 2):
                ex = ex - wj * .5 * threej0(l, k, lj) ** 2 * b.Y(k, pp) * pp
        d = mean(D[i])
        e = mean(ex) / np.maximum(d, 1e-300)
        i0, i1 = np.flatnonzero(d > 1e-12 * d.max())[0], np.flatnonzero(d > 1e-4 * d.max())[-1]
        e[:i0], e[i1:] = e[i0], e[i1] * (r[i1] / r[i1:]) ** 4  # outside the orbital the ratio has no meaning
        U.append(Field(r, (on(b.r * (tot - J[i])) - vn) / r + e, a.Z - a.N + 1))
    return U


class Field:
    """Central potential U(r) as a spline of -r U in ln r; -charge / r outside the grid."""

    def __init__(self, r, U, charge):
        i = np.r_[True, np.diff(np.log(r)) > 1e-9]
        self.s = CubicSpline(np.log(r[i]), -r[i] * U[i])
        self.lo, self.hi, self.charge = r[i][0], r[i][-1], charge
        self.q0 = float((-r * U).max())  # nuclear charge

    def __call__(self, r):
        """U and dU/dr"""
        r = np.asarray(r, float)
        x = np.log(np.clip(r, self.lo, self.hi))
        q, dq = self.s(x), self.s(x, 1)
        q, dq = np.where(r > self.hi, self.charge, q), np.where((r > self.hi) | (r < self.lo), 0, dq)
        return -q / r, (q - dq) / r ** 2


def coulomb(Z):
    r = np.geomspace(1e-7, 1e4, 4000)
    return Field(r, -Z / r, Z)


# ------------------------------------------------------------------- classical orbits
class NoOrbit(Exception):
    pass


class Orbit:
    """The orbit of level (n, l) in the field U on NODES points of half a radial period: r, arc length ds, curvature kappa, momentum p.

    kappa = |v x a| / v^3 = L U' / (r p^3) for a central force. E fixes the energy instead of the radial action.
    rel=True: p^2 = 2(E - U) + (E - U)^2/c^2 and kappa = gamma L U' / (r p^3); s electrons then have no orbit beyond Z = c/2.
    """

    def __init__(self, U, n, l, rel=False, nodes=NODES, E=None):
        self.U, self.n, self.l, self.L, self.c2 = U, n, l, l + .5, C * C if rel else np.inf
        self.t = (np.arange(nodes) + .5) * pi / nodes
        self.E = self.quantize(n - l - .5) if E is None else E
        q = self.path(self.E)
        if q is None:
            raise NoOrbit(f"n={n} l={l}")
        r, w = q
        u, du = U(r)
        k = self.E - u
        p2 = 2 * k + k * k / self.c2
        pr2 = np.maximum(p2 - self.L ** 2 / r ** 2, 1e-300)
        self.r, self.p = r, np.sqrt(p2)
        self.ds = w * self.p / np.sqrt(pr2)
        self.gamma = 1 + k / self.c2
        self.kappa = self.gamma * self.L * du / (r * self.p ** 3)
        self.half = float(self.ds.sum())  # length of half a radial period
        self.action_r = float((np.sqrt(pr2) * w).sum() / pi)
        self.turns = float((self.p * self.ds).sum() / pi)  # de Broglie waves per radial period
        self.angle = float((self.L / r ** 2 / np.sqrt(pr2) * w).sum() / pi)  # turns around the nucleus per radial period: 1 for a closed ellipse
        self.time = self.ds * self.gamma / self.p
        self.a = (r[0] + r[-1]) / 2

    def F(self, x, E):
        r = np.exp(x)
        k = E - self.U(r)[0]
        return r * r * (2 * k + k * k / self.c2) - self.L ** 2

    def path(self, E):
        """Nodes, even in the angle t with ln r = mean - half range * cos t, and weights dr. None if the energy is too low for this L."""
        x = np.linspace(np.log(self.L ** 2 / 2 / (self.U.q0 + 1) / 60), np.log(8 * (2 * self.n) ** 2 / max(self.U.charge, 1) + 5), 700)
        f = self.F(x, E)
        i = np.flatnonzero(f > 0)
        if not len(i):
            j = int(f.argmax())
            x = np.linspace(x[max(j - 1, 0)], x[min(j + 1, len(x) - 1)], 400)
            f = self.F(x, E)
            i = np.flatnonzero(f > 0)
            if not len(i):
                return None
        cut = np.flatnonzero(np.diff(i) > 1)
        self.gapped = bool(len(cut))
        if self.gapped:  # a barrier: the well with the larger action
            i = max(np.split(i, cut + 1), key=lambda q: np.sqrt(f[q]).sum())
        g = lambda y: float(self.F(y, E))
        a = brentq(g, x[i[0] - 1], x[i[0]], xtol=1e-14) if i[0] else x[0]
        b = brentq(g, x[i[-1]], x[i[-1] + 1], xtol=1e-14) if i[-1] + 1 < len(x) else x[-1]
        m, h = (a + b) / 2, (b - a) / 2
        r = np.exp(m - h * np.cos(self.t))
        return r, r * h * np.sin(self.t) * (self.t[1] - self.t[0])

    def action(self, E):
        q = self.path(E)
        if q is None:
            return 0.0
        r, w = q
        k = E - self.U(r)[0]
        return float((np.sqrt(np.maximum(2 * k + k * k / self.c2 - self.L ** 2 / r ** 2, 0)) * w).sum() / pi)

    def quantize(self, want):
        hi = -self.U.charge ** 2 / 2 / (self.n + 40) ** 2
        lo = -.7 * self.U.q0 ** 2 / (want + self.L) ** 2 - 1
        f = lambda E: self.action(E) - want
        if f(lo) > 0 or f(hi) < 0:
            raise NoOrbit(f"n={self.n} l={self.l}")
        return brentq(f, lo, hi, xtol=1e-11 * abs(lo), rtol=1e-11, maxiter=200)

    # --------------------------------------------------------------- eigenvalues of H on the orbit
    def modes(self, a=TRIAD, count=1, odd=False, anti=False, tau2=0.0):
        """Lowest eigenvalues of -d2/ds2 + a kappa^2 + tau2 on one radial period, kappa being even about both turning points.
        Even or odd about the inner turning point; periodic, or with anti=True changing sign from one radial period to the next."""
        h = self.ds
        V = a * self.kappa ** 2 + tau2
        g = 2 / (h[1:] + h[:-1])
        d = (np.r_[g, 0] + np.r_[0, g]) / h + V
        if odd:
            d[0] += 2 / h[0] ** 2
        if odd != anti:
            d[-1] += 2 / h[-1] ** 2
        return eigh_tridiagonal(d, -g / np.sqrt(h[1:] * h[:-1]), select="i", select_range=(0, count - 1), eigvals_only=True)

    def ground(self, a=TRIAD, tau2=0.0):
        return float(self.modes(a, tau2=tau2)[0])

    def mean(self, f):
        """Average with the density along the orbit, i.e. with time."""
        return float((f * self.time).sum() / self.time.sum())

    def second(self, a=TRIAD):
        """Second lowest eigenvalue, periodic over one radial period."""
        return float(min(self.modes(a, 2)[1], self.modes(a, 1, odd=True)[0]))

    def tau2(self):
        """tau^2 along the orbit from spin-orbit coupling, averaged over the direction of the spin (MANUSCRIPT.md, eq. 12).

        tau = (1/L) d/dt (u x G), G = (v + r dr/dt (d/dr ln(U'/r)) / 2) / c^2, u = part of the spin in the plane, <u^2> = 1/2."""
        if not self.l:
            return 0 * self.p
        r, c2 = self.r, C * C
        du = self.U(r)[1]
        rt = np.sqrt(np.maximum(self.p ** 2 - (self.L / r) ** 2, 0))
        B = np.gradient(np.log(du / r), r) * rt / 2 / c2
        t = np.cumsum(self.time) - self.time / 2
        R = -du / c2 + np.gradient(B, t) * r + B * rt
        return (R ** 2 + (B * self.L / r) ** 2) / (4 * self.L ** 2)


# ------------------------------------------------------------------- one shell of an atom
FIELDS = ("n", "l", "w", "eps", "energy", "a", "half", "turns", "angle", "p2", "k1", "k2", "loop", "r", "rinv", "peak", "tau2", "second") + tuple(f"lam{i}" for i in range(len(WEIGHTS)))


def loop(a, i):
    """<1/rho^2> over the current of the state m = l, spin up (MANUSCRIPT.md, eq. 9). The Dirac current is sin^(2l+1) R_L (l R_p/r - R_p'),
    R_L being the large component and sigma.p R_p / 2c the small one. Without relativity both equal the orbital R = P/r."""
    b, l = a.b, a.sh[i][1]
    f, d = b.f[l], derivative(b, l)
    big = same = a.c[i]
    if b.rel:  # the stored orbitals are normalized without the small component; undo that, otherwise s electrons get a false cusp near the nucleus
        R, s = large(b, l)
        big, same = R @ a.c[i], s @ a.c[i]
    r = b.r
    j = np.abs((big @ f) * ((l + 1) * (same @ f) / r - same @ d) / r ** 2)
    return float((2 * l + 2) / (2 * l + 1) * (j @ b.w) / ((j * r * r) @ b.w))


def large(b, l):
    """Matrices that turn a stored orbital into the large component R_L and into R_p (exact two-component theory without spin-orbit terms)."""
    if not hasattr(b, "_large"):
        b._large = {}
    if l not in b._large:
        f, s = b.f[l], b.sr[l]
        g = derivative(b, l) - f / b.r
        T = .5 * ((g * b.w) @ g.T + l * (l + 1) * ((f * (b.w / b.r ** 2)) @ f.T))
        e, u = np.linalg.eigh(np.eye(len(T)) - s.T @ T @ s / (2 * C * C))
        b._large[l] = (u * np.sqrt(np.maximum(e, 0))) @ u.T, s
    return b._large[l]


def derivative(b, l):
    """dP/dr of the orthonormal radial functions, by differentiating the interpolating polynomial of every interval."""
    if not hasattr(b, "_d"):
        x = np.polynomial.legendre.leggauss(b.q)[0]
        V = np.polynomial.legendre.legvander(x, b.q - 1)
        D = np.array([np.polynomial.legendre.legval(x, np.polynomial.legendre.legder(np.eye(b.q)[j])) for j in range(b.q)]).T
        b._d = (D @ np.linalg.inv(V)).T
    f = b.f[l].reshape(len(b.f[l]), -1, b.q)
    return ((f @ b._d) / b.half[:, None]).reshape(b.f[l].shape)


def shell(a, i, U):
    """All numbers of shell i of the Hartree-Fock atom a in the potential U = potentials(a)[i], in the order of FIELDS."""
    n, l, w = a.sh[i]
    r = [loop(a, i), a.mean(i, 1), a.mean(i, -1), float(a.b.r[(a.P[i] ** 2).argmax()])]
    try:
        o = Orbit(U, n, l)
    except NoOrbit:
        return [n, l, w, a.eps[i]] + [np.nan] * 8 + r + [np.nan] * (2 + len(WEIGHTS))
    return [n, l, w, a.eps[i], o.E, o.a, o.half, o.turns, o.angle, o.mean(o.p ** 2), o.mean(o.kappa), o.mean(o.kappa ** 2)] + r + [o.mean(o.tau2()), o.second()] + [o.ground(q) for q in WEIGHTS]


def gap2(s, curve="orbit", mode="ground", weight=TRIAD):
    """lambda, the eigenvalue of H, for rows s [..., FIELDS]. mode "wave": the winding that belongs to the electron itself, namely l on a circle
    and its own de Broglie wave on the orbit (expectation value of H in that wave)."""
    f = lambda k: s[..., FIELDS.index(k)]
    if curve == "orbit":
        if mode == "wave":
            return f("p2") + weight * f("k2")
        return f(f"lam{int(np.argmin(np.abs(np.array(WEIGHTS) - weight)))}")
    k2 = f("loop") if curve == "loop" else f("rinv") ** 2 if curve == "density" else f("r") ** -2.0
    return (weight + (f("l") ** 2 if mode == "wave" else 0)) * k2


# energy of one electron from the eigenvalue, in hartree: rest energy hbar c sqrt(lambda), or kinetic energy of an electron
MAPS = {"rest": lambda lam: C * np.sqrt(lam), "electron": lambda lam: lam / 2}
VERSIONS = [(c, m, e) for c in ("orbit", "loop", "ring", "density") for m in ("ground", "wave") for e in MAPS]
PRIMARY = ("orbit", "ground", "rest")
