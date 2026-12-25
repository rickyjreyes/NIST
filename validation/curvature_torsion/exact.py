"""Exact and numerical checks of the derivation, mostly on hydrogen: python exact.py. Writes results/exact.json. No spectrum is used.

two_modes   the manuscript's k from the two lowest modes of one orbit, against its eccentricity
shape       sqrt(lambda_0) a on Kepler ellipses between the circle, sqrt(2/3), and the needle, pi/2
hydrogen    levels and lines by every version against the Bohr formula; the split of levels that have the same energy
coefficient the factor of kappa^2 that the Schroedinger equation would need: m (n - m)
closure     lowest and second eigenvalue when the orbit closes after N radial periods
torsion     spin-orbit torsion of an orbit against integration of the equations of motion
spin        |d psi/ds|^2 of a triad and of a spinor that follow the Frenet frame of a knot
shells      curvature and torsion of the current lines of random superpositions of states with the same energy
loops       closed form of the current average against quadrature
"""
import json
import sys
from math import pi, sqrt

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eigh_tridiagonal

from geometry import C, CT, EV, FIELDS, MAPS, VERSIONS, Orbit, coulomb, gap2

OUT = CT / "results"
ALPHA = 1 / C


# ------------------------------------------------------------------- Kepler ellipses
def ellipse(e2, weight=2 / 3, nodes=4000, periods=1, second=False):
    """Lowest eigenvalue on an ellipse with semi-axis a = 1, by the eccentric anomaly; e2 = eccentricity squared.
    second=True: the three lowest on a curve that closes after the given number of radial periods."""
    if not second:  # even about both ends of the long axis: half the ellipse is enough
        n = nodes
        t = (np.arange(n) + .5) * pi / n
    else:
        n = nodes * periods
        t = (np.arange(n) + .5) * 2 * pi * periods / n
    q = 1 - e2 * np.cos(t) ** 2
    h, V = np.sqrt(q) * (t[1] - t[0]), weight * (1 - e2) / q ** 3
    g = 2 / (h[1:] + h[:-1])
    d = (np.r_[g, 0] + np.r_[0, g]) / h + V
    o = -g / np.sqrt(h[1:] * h[:-1])
    if not second:
        return float(eigh_tridiagonal(d, o, select="i", select_range=(0, 0), eigvals_only=True)[0])
    from scipy.sparse import diags
    from scipy.sparse.linalg import eigsh
    w = 2 / (h[0] + h[-1])
    d[0] += w / h[0]
    d[-1] += w / h[-1]
    c = -w / sqrt(h[0] * h[-1])
    A = diags([d, o, o, [c], [c]], [0, 1, -1, n - 1, 1 - n], format="csc")
    return [float(v) for v in np.sort(eigsh(A, k=3, sigma=0, which="LM", return_eigenvectors=False))]


def shape():
    e2 = [0, .19, .36, .51, .64, .75, .84, .91, .96, .99, .999, .9999]
    g = [sqrt(ellipse(v, nodes=20000)) for v in e2]
    # other weights of kappa^2 (polarization of the field against the frame); pi^2/4 is the only one that is nearly blind to the shape, and no
    # polarization reaches it: tangent and normal give 1, binormal 0
    w = {str(round(q, 3)): [sqrt(ellipse(v, q, 8000)) for v in e2] for q in (1 / 4, 1 / 3, 1 / 2, 1, pi ** 2 / 4)}
    return dict(eccentricity=[sqrt(v) for v in e2], gap_times_a=g, circle=sqrt(2 / 3), needle=pi / 2, largest_ratio=pi / 2 / sqrt(2 / 3), other_weights=w)


def two_modes():
    """Rule R1 on ellipses that close after one round: k = 4 pi / ln(lambda_1/lambda_0). Any value from 4 pi / ln(5/2) upwards occurs."""
    e2 = [0, .1, .2, .3, .4, .5, .6, .7, .75, .8, .85, .9, .95]
    v = [ellipse(q, nodes=4000, second=True) for q in e2]
    f = lambda q: (lambda w: 4 * pi / np.log(w[1] / w[0]))(ellipse(1 - (q[1] + .5) ** 2 / q[0] ** 2, nodes=4000, second=True))
    return dict(eccentricity_squared=e2, k=[4 * pi / np.log(w[1] / w[0]) for w in v], circle=4 * pi / np.log(5 / 2), levels={f"{n}{'spdf'[l]}": f((n, l)) for n in range(1, 5) for l in range(n)},
                same_at_another_scale=[4 * pi / np.log(o.second() / o.ground()) for o in (Orbit(coulomb(Z), 2, 1) for Z in (1, 10, 100))], weight_for_ratio_3_over_2=2.0)


# ------------------------------------------------------------------- hydrogen
def row(n, l, Z=1.0):
    """The numbers of geometry.FIELDS for hydrogen, loops and radii in closed form or by quadrature."""
    from geometry import WEIGHTS
    o = Orbit(coulomb(Z), n, l, nodes=1920)
    r, R, dR = radial(n, l, Z)
    w = np.gradient(r)
    j = np.abs(l * R * R / r - R * dR)
    loop = (2 * l + 2) / (2 * l + 1) * (j * w).sum() / (j * r * r * w).sum()
    v = dict.fromkeys(FIELDS, np.nan) | dict(n=n, l=l, w=1, eps=-Z * Z / 2 / n ** 2, energy=o.E, a=o.a, half=o.half, p2=o.mean(o.p ** 2), k1=o.mean(o.kappa), k2=o.mean(o.kappa ** 2), loop=loop, r=(3 * n * n - l * (l + 1)) / 2 / Z, second=o.second())
    v |= {f"lam{i}": o.ground(q) for i, q in enumerate(WEIGHTS)}
    return np.array([v[f] for f in FIELDS], float)


def radial(n, l, Z=1.0):
    from scipy.special import eval_genlaguerre
    r = np.geomspace(1e-6, 60 * n * n, 60001) / Z
    x = 2 * Z * r / n
    a, b = eval_genlaguerre(n - l - 1, 2 * l + 1, x), (-eval_genlaguerre(n - l - 2, 2 * l + 2, x) if n - l > 1 else 0 * x)
    R = x ** l * np.exp(-x / 2) * a
    dR = 2 * Z / n * np.exp(-x / 2) * (l * x ** (l - 1.0) * a - x ** l * a / 2 + x ** l * b)
    s = sqrt((R * R * r * r * np.gradient(r)).sum())
    return r, R / s, dR / s


def hydrogen():
    L = {(n, l): row(n, l) for n in range(1, 5) for l in range(n)}
    out = dict(levels={}, lines={}, split={}, k={})
    for v in VERSIONS:
        name = " ".join(v)
        E = {q: float(MAPS[v[2]](gap2(s, v[0], v[1]))) * EV for q, s in L.items()}
        out["levels"][name] = {f"{n}{'spdf'[l]}": e for (n, l), e in E.items()}
        out["lines"][name] = dict(lyman_alpha=E[1, 0] - E[2, 1], lyman_beta=E[1, 0] - E[3, 1], beta_over_alpha=(E[1, 0] - E[3, 1]) / (E[1, 0] - E[2, 1]))
        out["split"][name] = dict(eV_2s_2p=E[2, 0] - E[2, 1], over_binding=(E[2, 0] - E[2, 1]) / E[2, 1], eV_3s_3d=E[3, 0] - E[3, 2])
    out["exact"] = dict(binding={n: EV / 2 / n ** 2 for n in range(1, 5)}, lyman_alpha=EV * 3 / 8, lyman_beta=EV * 4 / 9, beta_over_alpha=32 / 27, lamb_shift_eV=1057.845e6 * 4.135667696e-15)
    p = lambda a, b: 4 * pi / abs(np.log(a / b))
    f = lambda q, k: L[q][FIELDS.index(k)]
    out["k"] = dict(two_modes_1s=p(f((1, 0), "second"), f((1, 0), "lam3")), two_orbitals_1s_2p=p(f((1, 0), "lam3"), f((2, 1), "lam3")), two_lines=2 * pi / np.log(out["lines"]["orbit ground rest"]["beta_over_alpha"]), exact_two_lines=2 * pi / np.log(32 / 27), exact_two_levels=2 * pi / np.log(4))
    out["rest_over_binding_1s"] = out["levels"]["orbit ground rest"]["1s"] / (EV / 2)
    out["Z_where_circles_agree"] = 2 * sqrt(2 / 3) / ALPHA
    return out


def coefficient():
    """<p^2> = (m^2 + c) <1/rho^2> with <1/rho^2> = Z^2 / (n^3 m): c = m (n - m). Checked by quadrature."""
    from scipy.special import lpmv
    x, w = np.polynomial.legendre.leggauss(200)
    out = []
    for n in range(2, 6):
        for l in range(1, n):
            r, R, _ = radial(n, l)
            r2 = (R * R * np.gradient(r)).sum()
            for m in range(1, l + 1):
                P = lpmv(m, l, x) ** 2
                k2 = r2 * (w * P / (1 - x * x)).sum() / (w * P).sum()
                out.append(dict(n=n, l=l, m=m, rho2=float(k2), closed_form=1 / (n ** 3 * m), coefficient=float(1 / n ** 2 / k2 - m * m), m_times_n_minus_m=m * (n - m)))
    return out


def loops():
    out = []
    for n in range(1, 6):
        k = row(n, n - 1)[FIELDS.index("loop")]
        out.append(dict(n=n, l=n - 1, quadrature=float(k), closed_form=4 / (n * (2 * n - 1)) ** 2))
    return out


# ------------------------------------------------------------------- boundary conditions, torsion, spin
def closure():
    out = []
    for N in (1, 2, 3, 5, 8):
        v = ellipse(.75, nodes=1400, periods=N, second=True)
        out.append(dict(radial_periods=N, lambda0=v[0], lambda1=v[1], k_two_modes=4 * pi / np.log(v[1] / v[0])))
    return out


def torsion():
    """Mean tau^2 with the spin fixed along x and along y, over the second half and first half of two periods, against Orbit.tau2."""
    out = []
    for Z, n, l in ((10, 2, 1), (10, 3, 2), (10, 4, 2)):
        o, c2, got = Orbit(coulomb(Z), n, l), C * C, []
        r0 = n * n / Z * (1 - sqrt(1 - o.L ** 2 / n ** 2))
        for s in (np.array([sqrt(.5), 0, 0]), np.array([0, sqrt(.5), 0])):
            def rhs(t, y):
                x, p = y[:3], y[3:]
                r = sqrt(x @ x)
                xi, L = Z / r ** 3 / 2 / c2, np.cross(x, p)
                return np.r_[p + xi * np.cross(s, x), -Z * x / r ** 3 + 3 * xi / r ** 2 * (L @ s) * x - xi * np.cross(p, s)]
            t = np.linspace(0, 4 * o.time.sum(), 16001)
            y = solve_ivp(rhs, (0, t[-1]), np.r_[r0, 0, 0, 0, o.L / r0, 0], rtol=1e-11, atol=1e-14, t_eval=t, method="DOP853").y.T
            v = np.array([rhs(0, q)[:3] for q in y])
            a = np.gradient(v, t[1], axis=0, edge_order=2)
            j, c = np.gradient(a, t[1], axis=0, edge_order=2), np.cross(v, a)
            got.append((((c * j).sum(1) / (c * c).sum(1))[4000:12000] ** 2).mean())
        out.append(dict(Z=Z, n=n, l=l, formula=o.mean(o.tau2()), integrated=float(np.mean(got)), tau2_over_kappa2=o.mean(o.tau2()) / o.mean(o.kappa ** 2)))
    return out


def spin():
    """A trefoil: rate of turn of the Frenet triad and of a spinor that follows it, against (2/3)(k^2+t^2) and (1/4)(k^2+t^2)."""
    n = 20000
    t = np.arange(n) * 2 * pi / n
    r = np.c_[(2 + np.cos(3 * t)) * np.cos(2 * t), (2 + np.cos(3 * t)) * np.sin(2 * t), np.sin(3 * t)]
    k = 1j * np.fft.fftfreq(n, 1 / n)[:, None]
    d = lambda f: np.fft.ifft(k * np.fft.fft(f, axis=0), axis=0).real
    v = np.linalg.norm(d(r), axis=1)
    D = lambda f: d(f) / v[:, None]
    T = D(r)
    N = D(T)
    kap = np.linalg.norm(N, axis=1)
    N = N / kap[:, None]
    B = np.cross(T, N)
    tau = -(D(B) * N).sum(1)
    w2 = kap ** 2 + tau ** 2
    triad = (D(T) ** 2 + D(N) ** 2 + D(B) ** 2).sum(1) / 3
    s = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])  # Pauli matrices
    # lift of the frame to SU(2): quaternion of the rotation that takes the axes to T, N, B, continuous along the curve
    q = np.empty((n, 4))
    from scipy.spatial.transform import Rotation
    q = Rotation.from_matrix(np.stack([T, N, B], 2)).as_quat()
    f = np.cumprod(np.r_[1, np.where((q[1:] * q[:-1]).sum(1) < 0, -1, 1)])
    q = q * f[:, None]
    turn = -1 if q[-1] @ q[0] < 0 else 1  # sign after one round: boundary condition of a spinor
    U = q[:, 3, None, None] * np.eye(2) - 1j * np.einsum("ni,ijk->njk", q[:, :3], s)
    psi = U @ np.array([.6, .8j])
    dp = (np.roll(psi, -1, 0) * np.r_[np.ones(n - 1), turn][:, None] - np.roll(psi, 1, 0) * np.r_[turn, np.ones(n - 1)][:, None]) / (2 * t[1] * v[:, None])
    rate = (np.abs(dp) ** 2).sum(1)
    return dict(triad_over_w2=[float((triad / w2).min()), float((triad / w2).max())], spinor_over_w2=[float((rate / w2).min()), float((rate / w2).max())], sign_after_one_round=int(turn), circle_lowest_vector=sqrt(2 / 3), circle_lowest_spinor=sqrt(1 / 2))


# ------------------------------------------------------------------- superpositions of states with the same energy
def lines_of(psi, x, w, h=1e-3):
    """kappa^2 and tau^2 of the lines of the current Im(psi* grad psi) at points x with weights w times |j|. psi(x) -> value, gradient."""
    def t(y):
        f, g = psi(y)
        j = np.imag(np.conj(f)[..., None] * g)
        a = np.linalg.norm(j, axis=-1)
        return j / np.maximum(a, 1e-300)[..., None], a
    def along(y):
        u = t(y)[0]
        return (t(y + h * u)[0] - t(y - h * u)[0]) / 2 / h
    u, a = t(x)
    k = along(x)
    j = (along(x + h * u) - along(x - h * u)) / 2 / h
    k2 = (k * k).sum(-1)
    t2 = ((np.cross(u, k) * j).sum(-1) / np.maximum(k2, 1e-300)) ** 2
    w = w * a
    return k2, t2, w / w.sum()


def shells(draws=300):
    """States of one l-shell (same energy, same radial function): (2/3) <kappa^2> r^2 of the current lines, averaged with the current.
    The lines lie on spheres. <tau^2> is not averaged: it diverges logarithmically at the saddle points that the current of almost every
    superposition has (MANUSCRIPT.md, section 3.2)."""
    g = np.random.default_rng(20261225)
    z, wz = np.polynomial.legendre.leggauss(48)
    f = (np.arange(96) + .5) * 2 * pi / 96
    s = np.sqrt(1 - z * z)
    x = np.stack([np.outer(s, np.cos(f)), np.outer(s, np.sin(f)), np.outer(z, np.ones(96))], -1).reshape(-1, 3)
    w = np.repeat(wz, 96)
    def p(c):
        return lambda y: (y @ c, np.broadcast_to(c, y.shape))
    def d(M):
        return lambda y: (np.einsum("...i,ij,...j", y, M, y), 2 * y @ M)
    def random_d():
        c = g.normal(size=5) + 1j * g.normal(size=5)
        a, b, e, q, u = c
        return np.array([[q - u / sqrt(3), a, b], [a, -q - u / sqrt(3), e], [b, e, 2 * u / sqrt(3)]])
    def value(psi):
        """(2/3) <kappa^2>, and the median of tau^2/kappa^2, both over the current."""
        k2, t2, v = lines_of(psi, x, w)
        q, i = t2 / k2, np.argsort(t2 / k2)
        return float(2 / 3 * (v * k2).sum()), float(q[i][np.searchsorted(v[i].cumsum(), .5)])
    out = dict(p=dict(m1=value(p(np.array([1, 1j, 0])))[0], random=[value(p(g.normal(size=3) + 1j * g.normal(size=3)))[0] for _ in range(20)]))
    out["d"] = dict(m2=value(d(np.array([[1, 1j, 0], [1j, -1, 0], [0, 0, 0]])))[0], m1=value(d(np.array([[0, 0, 1], [0, 0, 1j], [1, 1j, 0]])))[0])
    q = np.array([value(d(random_d())) for _ in range(draws)])
    out["d"] |= dict(random_percentiles={str(v): float(np.percentile(q[:, 0], v)) for v in (0, 5, 50, 95, 100)}, median_tau2_over_kappa2=float(np.median(q[:, 1])))
    return out


def main():
    OUT.mkdir(exist_ok=True)
    R = {f.__name__: f() for f in (shape, two_modes, hydrogen, coefficient, closure, torsion, spin, shells, loops)}
    (OUT / "exact.json").write_text(json.dumps(R, indent=1) + "\n")
    return R


if __name__ == "__main__":
    json.dump(main(), sys.stdout, indent=1)
