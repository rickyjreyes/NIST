"""Hartree-Fock atoms, average of configuration, scalar relativistic (spin-free X2C). Atomic units.

Conventional atomic physics without any line list: energies, orbitals, Slater integrals, spin-orbit constants and radii from Z and the configuration.
B-spline basis on Gauss-Legendre points. Energy functional: Slater's average of a configuration.
"""
import os
import re
from functools import lru_cache
from math import factorial, sqrt

import numpy as np
from scipy.interpolate import BSpline
from scipy.linalg import eigh
from scipy.special import erf

C = 137.035999084
CM = 219474.6313632  # hartree to 1/cm
EV = 27.211386245988
LET = "spdfghiklm"
CORES = {"He": "1s2", "Ne": "[He]2s2.2p6", "Ar": "[Ne]3s2.3p6", "Kr": "[Ar]3d10.4s2.4p6", "Xe": "[Kr]4d10.5s2.5p6", "Rn": "[Xe]4f14.5d10.6s2.6p6"}


@lru_cache(None)
def threej0(a, b, c):
    """(a b c; 0 0 0)"""
    J = a + b + c
    if J % 2 or not abs(a - b) <= c <= a + b:
        return 0.0
    g, f = J // 2, factorial
    return (-1) ** g * sqrt(f(J - 2 * a) * f(J - 2 * b) * f(J - 2 * c) / f(J + 1)) * f(g) / (f(g - a) * f(g - b) * f(g - c))


def shells(conf):
    """'[Xe]4f14.5d6.6p' -> [(n, l, occupation)]"""
    m = re.match(r"\[(\w\w)\]", conf)
    out = shells(CORES[m[1]]) if m else []
    for n, l, w in re.findall(r"(\d+)([a-z])(\d*)", conf[m.end():] if m else conf):
        out.append((int(n), LET.index(l), int(w or 1)))
    return [s for s in out if s[2]]


class Basis:
    """B-splines (order p) with nodes, weights and one-electron matrices for every l; spin-free X2C for the nucleus."""

    def __init__(self, Z, zeta, nmax, lmax=4, p=9, h=.36, rel=True):
        self.Z, self.p, self.rel = Z, p, rel
        rmax = (2.2 * nmax ** 2 + 14 * nmax) / zeta
        b = [0.0, 2e-5 if rel else 2e-3 / Z]
        while b[-1] < rmax:
            b.append(b[-1] + min(h * b[-1], .9 * sqrt(b[-1] / zeta), 6 * nmax / zeta))
        b = np.array(b)
        q = 10
        x, w = np.polynomial.legendre.leggauss(q)
        half = np.diff(b) / 2
        self.r = r = (half[:, None] * (x + 1) + b[:-1, None]).ravel()
        self.w = w_ = (half[:, None] * w).ravel()
        # integral of the interpolating polynomial from the left end of an interval to each node
        V = np.polynomial.legendre.legvander(x, q - 1)
        I = np.array([np.polynomial.legendre.legval(x, np.polynomial.legendre.legint(np.eye(q)[j], lbnd=-1)) for j in range(q)]).T
        self.part, self.half, self.q = I @ np.linalg.inv(V), half, q
        # finite nucleus, Gaussian charge
        A = 1.0 if Z == 1 else 2.0 * Z + .0058 * Z ** 2.15
        rn = (.836 * A ** (1 / 3) + .57) * 1.8897261e-5
        xi = sqrt(1.5) / rn
        self.vn = -Z * erf(xi * r) / r if rel else -Z / r
        self.dvn = Z * (erf(xi * r) / r ** 2 - 2 * xi / sqrt(np.pi) * np.exp(-(xi * r) ** 2) / r) if rel else Z / r ** 2
        self.f, self.h, self.sr = [], [], []
        c2 = C * C
        for l in range(lmax + 1):
            # inner knots only for s functions; the first spline kept starts as r^(l+1), so no rounding noise is amplified near the nucleus
            bl = np.r_[0.0, b[b > (.02 * l / Z if l else 0.0)]]
            t = np.r_[[0.0] * (p - 1), bl, [bl[-1]] * (p - 1)]
            n = len(t) - p
            keep = np.arange(l + 1, n - 1)
            B = BSpline.design_matrix(r, t, p - 1).toarray()[:, keep].T
            c = np.eye(n)[:, keep]
            dB = BSpline(t, c, p - 1).derivative()(r).T
            S = (B * w_) @ B.T
            s, U = np.linalg.eigh(S)
            O = (U / np.sqrt(s)).T
            f, df = O @ B, O @ dB  # orthonormal radial functions P(r)
            g, N = df - f / r, len(f)
            T = .5 * ((g * w_) @ g.T + l * (l + 1) * ((f * (w_ / r ** 2)) @ f.T))
            Vm = (f * (w_ * self.vn)) @ f.T
            self.f.append(f)
            if not rel:
                self.h.append(T + Vm)
                self.sr.append(np.eye(N))
                continue
            W = (g * (w_ * self.vn)) @ g.T + l * (l + 1) * ((f * (w_ * self.vn / r ** 2)) @ f.T)
            H = np.block([[Vm, T], [T, W / (4 * c2) - T]])
            M = np.block([[np.eye(N), np.zeros((N, N))], [np.zeros((N, N)), T / (2 * c2)]])
            e, v = eigh(H, M)
            A_, B_ = v[:N, N:], v[N:, N:]
            X = np.linalg.solve(A_.T, B_.T).T
            St = np.eye(N) + X.T @ T @ X / (2 * c2)
            L = T @ X + X.T @ T - X.T @ T @ X + Vm + X.T @ W @ X / (4 * c2)
            a, u = np.linalg.eigh(St)
            R = (u / np.sqrt(a)) @ u.T
            self.h.append(R @ L @ R)
            self.sr.append(X @ R)

    def split(self, f):
        """Integrals of f [..., nodes] from 0 to every node and from every node to the end; the second is summed from outside, so nothing cancels."""
        g = f.reshape(*f.shape[:-1], len(self.half), self.q)
        full = (g * self.w.reshape(len(self.half), self.q)).sum(-1)
        inner = (g @ self.part.T) * self.half[:, None]
        before = np.cumsum(full, -1) - full
        after = np.cumsum(full[..., ::-1], -1)[..., ::-1] - full
        return (before[..., None] + inner).reshape(f.shape), (after[..., None] + full[..., None] - inner).reshape(f.shape)

    def cumulative(self, f):
        return self.split(f)[0]

    def Y(self, k, rho):
        """Y^k(r)/r of a radial density rho."""
        r = self.r
        return self.split(rho * r ** k)[0] * r ** (-k - 1.0) + self.split(rho * r ** (-k - 1.0))[1] * r ** k


class Atom:
    """Self-consistent orbitals of one configuration."""

    def __init__(self, Z, conf, basis=None, start=None, rel=True, tol=2e-8, maxiter=120):
        self.Z, self.conf = Z, conf
        self.sh = shells(conf) if isinstance(conf, str) else list(conf)
        self.w = np.array([s[2] for s in self.sh], float)
        self.N = int(self.w.sum())
        self.b = b = basis or Basis(Z, Z - self.N + 1, max(s[0] for s in self.sh), rel=rel)
        ls = [s[1] for s in self.sh]
        self.closed = [s[2] == 4 * s[1] + 2 for s in self.sh]
        if start:
            P = [start.get((n, l)) for n, l, _ in self.sh]
        else:
            P = [None] * len(self.sh)
        if any(p is None for p in P):
            # Thomas-Fermi-like screened start
            zeff = lambda r: 1 + (self.Z - 1 + 0.0) / (1 + 1.13 * r * self.Z ** (1 / 3)) ** 2
            q = max(self.Z - self.N + 1, 1)
            v = b.vn * 0 - (np.maximum(q, zeff(b.r) - 1 + q * 0) / b.r) - b.vn
            for i, (n, l, _) in enumerate(self.sh):
                if P[i] is None:
                    e, u = np.linalg.eigh(b.h[l] + (b.f[l] * (b.w * v)) @ b.f[l].T)
                    P[i] = u[:, n - l - 1]
        self.c = P
        E0, hist, best = 0.0, [], None
        self.c = self.orth(self.c)
        for it in range(maxiter):  # DIIS on the Fock matrices of all shells together
            F, E = self.fock()
            res = []
            for i, (_, l, _) in enumerate(self.sh):
                v = F[i] @ self.c[i]
                for j in range(len(self.sh)):
                    if self.sh[j][1] == l and (j <= i or self.closed[j] == self.closed[i]):
                        v = v - (self.c[j] @ v) * self.c[j]
                res.append(v * sqrt(self.w[i]))
            res = np.concatenate(res)
            err = float(np.abs(res).max())
            if os.environ.get('HF_TRACE'):
                print(it, E, err)
            if it > 2 and abs(E - E0) < tol * (1 + abs(E) * 1e-3) and err < 2e-4:
                break
            E0 = E
            hist = (hist + [(F, res)])[-8:]
            if len(hist) > 1:
                m = len(hist)
                A = np.ones((m + 1, m + 1))
                A[m, m] = 0
                A[:m, :m] = [[x[1] @ y[1] for y in hist] for x in hist]
                A[:m, :m] /= max(A[0, 0], 1e-300)
                A[:m, :m] += 1e-12 * np.eye(m)
                q = np.linalg.solve(A, np.r_[np.zeros(m), 1.0])[:m]
                F = [sum(x * h_[0][i] for x, h_ in zip(q, hist)) for i in range(len(self.sh))]
            new = self.solve(F)
            mix = 1.0 if it > 3 or err < .05 else .5
            self.c = self.orth([(a if a @ c > 0 else -a) * mix + (1 - mix) * c for a, c in zip(new, self.c)])
        self.converged, self.iterations = it < maxiter - 1, it
        F, self.E = self.fock()
        self.eps = [float(c @ f @ c) for c, f in zip(self.c, F)]
        self.P = [c @ b.f[s[1]] for c, s in zip(self.c, self.sh)]

    def orth(self, c):
        out = []
        for i, v in enumerate(c):
            for j in range(i):
                if self.sh[j][1] == self.sh[i][1]:
                    v = v - (out[j] @ v) * out[j]
            out.append(v / np.linalg.norm(v))
        return out

    def fock(self):
        b, sh = self.b, self.sh
        P = [c @ b.f[s[1]] for c, s in zip(self.c, sh)]
        n = len(sh)
        J = [b.Y(0, p * p) for p in P]
        tot = sum(w * j for w, j in zip(self.w, J))
        E = 0.0
        # exchange of all shells for every l that occurs, for "closed" operators
        ls = sorted({s[1] for s in sh})
        X = {}
        for l in ls:
            for j in range(n):
                lj, m = sh[j][1], np.zeros((len(b.f[l]),) * 2)
                fp = b.f[l] * P[j]
                for k in range(abs(l - lj), l + lj + 1, 2):
                    m += .5 * threej0(l, k, lj) ** 2 * (fp * b.w) @ b.Y(k, fp).T
                X[l, j] = (m + m.T) / 2
        F = []
        for i in range(n):
            l, wi = sh[i][1], self.w[i]
            if self.closed[i]:
                f = b.h[l] + (b.f[l] * (b.w * tot)) @ b.f[l].T - sum(self.w[j] * X[l, j] for j in range(n))
                E += .5 * wi * (self.c[i] @ (b.h[l] + f) @ self.c[i])
            else:
                own = J[i].copy()
                for k in range(2, 2 * l + 1, 2):
                    own -= (2 * l + 1) / (4 * l + 1) * threej0(l, k, l) ** 2 * b.Y(k, P[i] ** 2)
                f = b.h[l] + (b.f[l] * (b.w * (tot - wi * J[i] + (wi - 1) * own))) @ b.f[l].T - sum(self.w[j] * X[l, j] for j in range(n) if j != i)
                E += .5 * wi * (self.c[i] @ (b.h[l] + f) @ self.c[i])
            F.append(f)
        return F, float(E)

    def solve(self, F):
        new, sh = [], self.sh
        for i, (n, l, _) in enumerate(sh):
            below = [j for j in range(i) if sh[j][1] == l]
            if self.closed[i] and all(self.closed[j] for j in below):  # closed shells of one l share their operator
                new.append(np.linalg.eigh(F[i])[1][:, n - l - 1])
            elif below:
                Q = np.linalg.qr(np.array([new[j] for j in below]).T, mode="complete")[0][:, len(below):]
                new.append(Q @ np.linalg.eigh(Q.T @ F[i] @ Q)[1][:, n - l - 1 - len(below)])
            else:
                new.append(np.linalg.eigh(F[i])[1][:, n - l - 1])
        return new

    # --------------------------------------------------------------- integrals
    def index(self, n, l):
        return next(i for i, s in enumerate(self.sh) if s[:2] == (n, l))

    def R(self, k, a, b_, c, d):
        """Slater integral R^k(ab, cd) of orbitals given as P arrays."""
        return float((a * c * self.b.Y(k, b_ * d)) @ self.b.w)

    def zeta(self, i):
        """Spin-orbit constant in the field of the nucleus and the other electrons."""
        b, l = self.b, self.sh[i][1]
        if l == 0:
            return 0.0
        rho = sum((w - (j == i)) * p * p for j, (w, p) in enumerate(zip(self.w, self.P)))
        dv = b.dvn - b.cumulative(rho) / b.r ** 2
        X = b.sr[l]
        g = (X @ self.c[i]) @ b.f[l] if b.rel else self.P[i]
        return float((g * g * dv / b.r) @ b.w) / (2 * C * C)

    def mean(self, i, power=1):
        return float((self.P[i] ** 2 * self.b.r ** power) @ self.b.w)

    def orbitals(self):
        return {s[:2]: c for s, c in zip(self.sh, self.c)}
