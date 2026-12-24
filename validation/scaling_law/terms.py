"""Levels and electric dipole lines of a few configurations, from Hartree-Fock orbitals. No line list is used.

Every configuration keeps its own orbitals and its own average energy; electrostatic integrals beyond the average are multiplied by SCALE,
the usual reduction for neglected correlation (Cowan). Configurations of one parity interact.
"""
import ctypes
import subprocess
from math import sqrt
from pathlib import Path

import numpy as np

from atom import CM, Atom, Basis, shells, threej0

HERE = Path(__file__).resolve().parent
SCALE = .85
_dll = None


def lib():
    global _dll
    if _dll is None:
        so, src = HERE / "build" / "libterms.so", HERE / "terms.cpp"
        if not so.exists() or so.stat().st_mtime < src.stat().st_mtime:
            so.parent.mkdir(exist_ok=True)
            subprocess.run(["g++", "-O3", "-march=native", "-fPIC", "-shared", str(src), "-o", str(so)], check=True)
        _dll = ctypes.CDLL(str(so))
    return _dll


p_ = lambda a: a.ctypes.data_as(ctypes.c_void_p)
i32 = lambda a: np.ascontiguousarray(a, np.int32)


def solve_all(Z, confs, rel=True, strict=True):
    """One self-consistent atom per configuration, all in one basis. Starts from the orbitals of the ones before; from scratch if that fails."""
    sh = [shells(c) for c in confs]
    N = {sum(s[2] for s in x) for x in sh}
    assert len(N) == 1, "configurations with different electron numbers"
    b = Basis(Z, Z - N.pop() + 1, max(s[0] for x in sh for s in x), lmax=max(s[1] for x in sh for s in x), rel=rel)
    out, start = {}, {}
    for c in confs:
        a = None
        for st in (dict(start) or None, None):
            try:
                a = Atom(Z, c, basis=b, start=st)
            except np.linalg.LinAlgError:
                a = None
            if a is not None and a.converged:
                break
        if a is None or not a.converged:
            assert not strict, f"no convergence for {Z} {c}"
            continue
        start = {**start, **a.orbitals()}
        out[c] = a
    return out


class Parity:
    """Configurations of one parity: Hamiltonian, levels, wave functions at the lowest M."""

    def __init__(self, atoms, confs, sh, scale=SCALE, shift=None, zeta_scale=1.0):
        self.confs, self.sh, self.atoms = confs, sh, [atoms[c] for c in confs]
        ns, nc = len(sh), len(confs)
        self.occ = np.zeros((nc, ns), int)
        for i, a in enumerate(self.atoms):
            for n, l, w in a.sh:
                if (n, l) in sh:
                    self.occ[i, sh.index((n, l))] = w
        self.so = [(s, l, m, x) for s, (n, l) in enumerate(sh) for m in range(-l, l + 1) for x in (-1, 1)]
        self.a = [i32([q[j] for q in self.so]) for j in range(4)]
        self.nk = 2 * max(l for _, l in sh) + 1
        R = np.zeros((nc, nc, ns, ns, ns, ns, self.nk))
        z = np.zeros((nc, ns))
        P = [{s: at.P[at.index(*s)] for s in sh if s in [q[:2] for q in at.sh]} for at in self.atoms]
        b = self.atoms[0].b
        for i in range(nc):
            for s in range(ns):
                if self.occ[i, s]:
                    z[i, s] = self.atoms[i].zeta(self.atoms[i].index(*sh[s])) * zeta_scale
            for j in range(nc):
                moved = np.abs(self.occ[i] - self.occ[j]).sum()
                if moved > 4:
                    continue
                for bb in range(ns):
                    for d in range(ns):
                        if not (self.occ[i, bb] and self.occ[j, d]):
                            continue
                        lb, ld = sh[bb][1], sh[d][1]
                        for k in range(abs(lb - ld), min(lb + ld, self.nk - 1) + 1, 2):
                            y = None
                            for a in range(ns):
                                for c in range(ns):
                                    if not (self.occ[i, a] and self.occ[j, c]) or (k == 0 and a == c and bb == d):
                                        continue
                                    if threej0(sh[a][1], k, sh[c][1]) == 0:
                                        continue
                                    y = b.Y(k, P[i][sh[bb]] * P[j][sh[d]]) * b.w if y is None else y
                                    R[i, j, a, bb, c, d, k] = scale * float((P[i][sh[a]] * P[j][sh[c]]) @ y)
        self.R, self.z, self.P = R, z, P
        dets, cfg = self.determinants(999)
        diag = np.zeros(len(dets))
        self._h(dets, cfg, 1, diag)
        E = np.array([a.E for a in self.atoms])
        self.eav = E if shift is None else E + np.asarray(shift, float)
        self.offset = self.eav - np.array([diag[cfg == c].mean() for c in range(nc)])
        self.dimension = len(dets)
        self.M2 = int(self.occ[0].sum() % 2)
        self.dets, self.cfg = self.determinants(self.M2)
        n = len(self.dets)
        H = np.zeros((n, n))
        self._h(self.dets, self.cfg, 0, H)
        H[np.diag_indices(n)] += self.offset[self.cfg]
        self.asymmetry = float(np.abs(H - H.T).max())
        self.E, self.V = np.linalg.eigh(H)
        self.up, self.upc = self.determinants(self.M2 + 2)
        self.Jp = self.one(1, 0, self.up, self.upc, self.dets, self.cfg, np.zeros(1), self.occ.shape[0])
        M = self.M2 / 2
        w = self.Jp @ self.V if len(self.up) else np.zeros((1, n))
        jj = (w * w).sum(0) + M * (M + 1)
        self.J = np.round(np.sqrt(jj + .25) - .5 - M) + M
        self.J_error = float(np.abs(self.J * (self.J + 1) - jj).max())
        self.main = np.array([[(self.V[self.cfg == c] ** 2).sum(0)] for c in range(nc)])[:, 0]  # share of each configuration

    def determinants(self, M2):
        occ = i32(self.occ)
        f = lambda n, d, c: lib().determinants(len(self.so), p_(self.a[0]), p_(self.a[2]), p_(self.a[3]), len(self.sh), len(self.confs), p_(occ), M2, n, p_(d), p_(c))
        n = f(0, np.zeros(1, np.uint64), np.zeros(1, np.int32))
        d, c = np.zeros(max(n, 1), np.uint64), np.zeros(max(n, 1), np.int32)
        f(n, d, c)
        return d[:n], c[:n]

    def _h(self, dets, cfg, diagonal, H):
        lib().hamiltonian(len(self.so), *(p_(x) for x in self.a), len(self.sh), len(self.confs), self.nk, p_(np.ascontiguousarray(self.R)), p_(np.ascontiguousarray(self.z)), len(dets), p_(dets), p_(cfg), diagonal, p_(H))

    def one(self, kind, q, d1, c1, d2, c2, r, nc2):
        T = np.zeros((max(len(d1), 1), len(d2)))
        r = np.ascontiguousarray(r, float)
        lib().onebody(kind, q, len(self.so), *(p_(x) for x in self.a), len(self.sh), 0, nc2, p_(r), len(d1), p_(d1), p_(c1), len(d2), p_(d2), p_(c2), p_(T))
        return T


def threej1(J1, J2, M1, q, M2):
    """(J1 1 J2; -M1 q M2) squared, by the closed formulas for a unit vector operator, M1 = M2 + q."""
    out = np.zeros(np.broadcast(J1, J2).shape)
    J1, J2 = np.broadcast_arrays(J1, J2)
    if q == 0:
        a = J1 == J2 + 1
        out[a] = ((J1 ** 2 - M1 ** 2) / np.maximum(J1 * (2 * J1 - 1) * (2 * J1 + 1), 1e-9))[a]
        a = J2 == J1 + 1
        out[a] = ((J2 ** 2 - M1 ** 2) / np.maximum(J2 * (2 * J2 - 1) * (2 * J2 + 1), 1e-9))[a]
        a = (J1 == J2) & (J1 > 0)
        out[a] = (M1 ** 2 / np.maximum(J1 * (J1 + 1) * (2 * J1 + 1), 1e-9))[a]
    else:  # q = +1, only J1 = J2 is needed
        a = (J1 == J2) & (J1 > 0)
        out[a] = ((J1 - M2) * (J1 + M2 + 1) / np.maximum(2 * J1 * (J1 + 1) * (2 * J1 + 1), 1e-9))[a]
    return out


def lines(A, B):
    """Every electric dipole line between parities A and B: wavenumber, gA, S, level numbers, J, main configurations."""
    b = A.atoms[0].b
    r = np.zeros((len(B.confs), len(A.confs), len(A.sh), len(A.sh)))
    for i in range(len(B.confs)):
        for j in range(len(A.confs)):
            for s in range(len(A.sh)):
                for t in range(len(A.sh)):
                    if B.occ[i, s] and A.occ[j, t] and abs(A.sh[s][1] - A.sh[t][1]) == 1:
                        r[i, j, s, t] = float((B.P[i][A.sh[s]] * A.P[j][A.sh[t]] * b.r) @ b.w)
    M = A.M2 / 2
    T0 = B.V.T @ A.one(0, 0, B.dets, B.cfg, A.dets, A.cfg, r, len(A.confs)) @ A.V
    JB, JA = np.meshgrid(B.J, A.J, indexing="ij")
    w = threej1(JB, JA, M, 0, M)
    S = np.where(w > 1e-9, T0 ** 2 / np.maximum(w, 1e-12), 0)
    if A.M2 == 0:
        T1 = A.one(0, 1, B.up, B.upc, A.dets, A.cfg, r, len(A.confs)) @ A.V
        U = B.Jp @ B.V / np.sqrt(np.maximum(B.J * (B.J + 1), 1e-9))
        w = threej1(JB, JA, 1, 1, 0)
        same = (JB == JA) & (JA > 0)
        S = np.where(same, (U.T @ T1) ** 2 / np.maximum(w, 1e-12), S)
    S[np.abs(JA - JB) > 1] = 0
    x = (B.E[:, None] - A.E[None]) * CM
    i, j = np.nonzero(S > 1e-9)
    s, dx = S[i, j], x[i, j]
    up = np.where(dx > 0, B.E[i], A.E[j]) * CM
    return dict(x=np.abs(dx), S=s, gA=2.0261e-6 * np.abs(dx) ** 3 * s, up=up - min(A.E[0], B.E[0]) * CM, b=i, a=j, reverse=dx < 0,
                ca=A.main[:, j].argmax(0), cb=B.main[:, i].argmax(0), Ja=A.J[j], Jb=B.J[i])


def spectrum(Z, even, odd, scale=SCALE, shift=None, zeta_scale=1.0, atoms=None):
    """Lines between two groups of configurations of opposite parity. shift: corrections to average energies in hartree, {configuration: value}."""
    atoms = atoms or solve_all(Z, list(even) + list(odd))
    act = []
    for a in atoms.values():
        for n, l, w in a.sh:
            full = all(any(s == (n, l, 4 * l + 2) for s in q.sh) for q in atoms.values())
            if not full and (n, l) not in act:
                act.append((n, l))
    act.sort()
    sh = lambda c: [(shift or {}).get(x, 0.0) for x in c]
    A, B = Parity(atoms, list(even), act, scale, sh(even), zeta_scale), Parity(atoms, list(odd), act, scale, sh(odd), zeta_scale)
    return A, B, lines(A, B)
