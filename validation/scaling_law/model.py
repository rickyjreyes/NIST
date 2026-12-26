"""Conventional atomic theory for a NIST spectrum: from configuration names to a predicted line list.

labels(name)    configurations and transition arrays named in a NIST list, with the number of lines in each. No line position is used.
theory(name)    Hartree-Fock + Slater-Condon lines of those arrays (one configuration at a time), cached in theory/.
ab_initio(...)  the same from Z and electron number alone, configurations by rule.
"""
import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

SL = Path(__file__).resolve().parent
FS = SL.parent / "full_survey"
sys.path[:0] = [str(FS), str(SL)]
from atom import CM, LET  # noqa: E402
from terms import SCALE, Parity, lines, solve_all  # noqa: E402

ORDER = [(1, 0), (2, 0), (2, 1), (3, 0), (3, 1), (3, 2), (4, 0), (4, 1), (4, 2), (5, 0), (5, 1), (4, 3), (5, 2), (6, 0), (6, 1)]  # closed shells of a core, from inside
TH = SL / "theory"


def bare(q):
    """Configuration without parent terms: 3d6.(5D).4s -> 3d6.4s"""
    return re.sub(r"\.+", ".", re.sub(r"\([^)]*\)|<[^>]*>|\{[^}]*\}|\[[^\]]*\]|[*?\"]", "", str(q))).strip(". ")


def complete(conf, electrons):
    """Adds the closed core to a bare label. None if the label is not a configuration of this ion."""
    t = conf.split(".")
    sh = []
    for x in t:
        m = re.fullmatch(r"(\d+)([spdfghiklm])(\d*)", x)
        if not m:
            return None
        n, l, w = int(m[1]), LET.index(m[2]), int(m[3] or 1)
        if l >= n or w > 4 * l + 2 or any(s[:2] == (n, l) for s in sh):
            return None
        sh.append((n, l, w))
    left = electrons - sum(s[2] for s in sh)
    core = []
    for n, l in ORDER:
        if left <= 0:
            break
        if not any(s[:2] == (n, l) for s in sh):
            core.append((n, l, 4 * l + 2))
            left -= 4 * l + 2
    if left:
        return None
    return tuple(sorted(core + sh))


def text(sh):
    return ".".join(f"{n}{LET[l]}{w}" for n, l, w in sh)


def parity(sh):
    return sum(l * w for _, l, w in sh) % 2


def ion(name):
    """Z and electron number"""
    from fs_data import ionization
    I = ion.table = getattr(ion, "table", None) or ionization()
    v = I[name]
    return v["Z"], v["Z"] - v["charge"]


def labels(name, L=None):
    """Arrays (lower, upper) of full configurations -> number of lines; share of the list covered."""
    if L is None:
        from fs_data import lines as nist
        L = nist(name)[0]
    Z, N = ion(name)
    lo, up = L["conf_i"].map(bare), L["conf_k"].map(bare)
    full = {c: complete(c, N) if c else None for c in set(lo) | set(up)}
    a = pd.Series([(full[x], full[y]) if full[x] and full[y] and parity(full[x]) != parity(full[y]) else None for x, y in zip(lo, up)])
    n = a.dropna().value_counts()
    return n, float(n.sum() / len(L))


def dimension(sh):
    from math import comb
    d = 1
    for _, l, w in sh:
        d *= comb(4 * l + 2, w)
    return d


def array_lines(atoms, A, B, cache, scale=SCALE):
    """Lines of one array, lower configuration A, upper B (tuples)."""
    act = tuple(sorted({s[:2] for c in (A, B) for s in c if s[2] < 4 * s[1] + 2 or any(q[:2] == s[:2] and q[2] != s[2] for q in (A if c is B else B)) or s[:2] not in [q[:2] for q in (A if c is B else B)]}))
    for c in (A, B):
        if (c, act, scale) not in cache:
            cache[c, act, scale] = Parity({text(c): atoms[text(c)]}, [text(c)], list(act), scale)
    return lines(cache[A, act, scale], cache[B, act, scale])


def defect(e1, e2, n1, n2, charge):
    """Series limit and quantum defect from two members of a Rydberg series: E = limit - charge^2 / 2 (n - d)^2."""
    from scipy.optimize import brentq
    f = lambda d: charge ** 2 / 2 * ((n1 - d) ** -2 - (n2 - d) ** -2) - (e2 - e1)
    lo, hi = -3.0, n1 - 1.5
    if f(lo) * f(hi) > 0:
        return None
    d = brentq(f, lo, hi)
    return e2 + charge ** 2 / 2 / (n2 - d) ** 2, d


def member(c, n):
    return c[:-1] + ((n, c[-1][1], 1),)


def series(c):
    """Configuration with one electron above n = TOP."""
    return c[-1][0] > TOP and c[-1][2] == 1


TOP = 11  # higher members of a series come from the quantum defect of n = 10 and 11


def theory(name, max_dim=13000, cover=.97, force=False, scale=SCALE):
    """Lines of the arrays named in the list; cached. Uses the names of the configurations and the number of lines, no line position."""
    f = TH / f"{name}.npz"
    if f.exists() and not force:
        z = np.load(f, allow_pickle=False)
        return dict(z)
    n, share = labels(name)
    if not len(n):
        return None
    d = predict(*ion(name), n, max_dim, cover, scale)
    if d is not None:
        d["share"] = share
        TH.mkdir(exist_ok=True)
        np.savez_compressed(f, **d)
    return d


def predict(Z, N, n, max_dim=13000, cover=.97, scale=SCALE):
    """Conventional atomic theory for given arrays. n: Series (lower, upper) -> number of lines.

    Returns x, gA, S and array number of the lines; a table (array, number of lines, energy) of the arrays."""
    keep, got = [], 0
    for (a, b), c in n.items():
        if dimension(a) <= max_dim and dimension(b) <= max_dim and max(s[1] for s in a + b) <= 4:
            keep.append((a, b, c))
            got += c
        if got >= cover * n.sum():
            break
    if not keep:
        return None
    confs = list(dict.fromkeys(c for a, b, _ in keep for c in (a, b)))
    need = list(dict.fromkeys(q for c in confs for q in ((member(c, TOP), member(c, TOP - 1)) if series(c) else (c,))))
    atoms = solve_all(Z, [text(c) for c in need], strict=False)
    E, stand, size = {}, {}, {}  # energy, configuration that lends the term structure, factor for the line strength
    for c in confs:
        if series(c):
            m = [text(member(c, TOP - 1)), text(member(c, TOP))]
            q = defect(atoms[m[0]].E, atoms[m[1]].E, TOP - 1, TOP, Z - N + 1) if all(x in atoms for x in m) else None
            if q:
                nu = c[-1][0] - q[1]
                E[c], stand[c], size[c] = q[0] - (Z - N + 1) ** 2 / 2 / nu ** 2, member(c, TOP), ((TOP - q[1]) / nu) ** 3
        elif text(c) in atoms:
            E[c], stand[c], size[c] = atoms[text(c)].E, c, 1.0
    out, cache, T = [], {}, []
    for i, (a, b, c) in enumerate(keep):
        if a not in E or b not in E or stand[a] == stand[b]:
            continue
        q = array_lines(atoms, stand[a], stand[b], cache, scale)
        move = (E[b] - atoms[text(stand[b])].E - E[a] + atoms[text(stand[a])].E) * CM
        q["x"], q["S"], q["gA"] = q["x"] + move, q["S"] * size[a] * size[b], q["gA"] * size[a] * size[b] * np.clip(1 + move / q["x"], 0, None) ** 3
        s = np.argsort(-q["gA"])
        s = s[q["x"][s] > 0][: max(200, 5 * int(c))]  # weaker lines are never used
        q = {k: v[s] for k, v in q.items()}
        out.append(np.c_[q["x"], q["gA"], q["S"], q["up"], np.full(len(q["x"]), i), q["reverse"]])
        T.append((i, c, (E[b] - E[a]) * CM))
    if not out:
        return None
    q = np.concatenate(out)
    return dict(x=q[:, 0], gA=q[:, 1], S=q[:, 2], array=q[:, 4].astype(np.int16), reverse=q[:, 5] > 0, table=np.array(T, float),
                arrays=np.array([f"{text(a)}>{text(b)}" for a, b, _ in keep]), covered=sum(t[1] for t in T) / n.sum(), eav=np.array([E.get(c, np.nan) for c in confs]), confs=np.array([text(c) for c in confs]))


def select(d, counts=True, total=None):
    """The strongest lines (by gA): as many per array as the list has, or `total` over all arrays."""
    if counts:
        i = np.concatenate([np.flatnonzero(d["array"] == a)[np.argsort(-d["gA"][d["array"] == a])[: int(c)]] for a, c, _ in d["table"]])
    else:
        i = np.argsort(-d["gA"])[:total]
    return i


if __name__ == "__main__":
    import time
    for n in sys.argv[1:]:
        t = time.time()
        d = theory(n)
        print(n, None if d is None else (len(d["x"]), "lines", len(d["table"]), "arrays", "share labelled", round(float(d["share"]), 2), "covered", round(float(d["covered"]), 2)), f"{time.time() - t:.0f}s", flush=True)
