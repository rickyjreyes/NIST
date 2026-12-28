"""Complete line lists from energy levels, measured and calculated (PROTOCOL.md, A10 and Part B).

A NIST line list holds the lines that somebody observed or calculated. The levels of an ion fix all its lines: every pair of levels of two configurations
that differ in one electron with l changed by one, with J changing by at most one (not 0 to 0). Each line counts once, as in the lists.

from_lines(name)        levels that occur in a NIST line list
theory_levels(name, L)  Hartree-Fock and Slater-Condon levels, as many per configuration and J as L has; no energy of L is used
observed(L)             the complete list of either
visible(x, g)           leaves out lines far below the mean energy of their group"""
import sys
from functools import lru_cache

from pc_groups import conf
from pc_lists import CT, lines, np, pd
from pc_measure import Scan

sys.path.append(str(CT))
NMAX, LMAX, MOST, LEAST = 11, 4, 60, 15  # largest n and l; configurations per ion, lowest n first; fewest levels
MIN_LINES, MIN_RANGE = 20, .3


def spins(j):
    """Values of 2J in a field of a NIST table"""
    out = []
    for x in str(j).split(","):
        try:
            a, _, b = x.strip().partition("/")
            out.append(int(round(2 * float(a) / float(b or 1))))
        except ValueError:
            return []
    return out


def named(c, electrons):
    from model import bare, complete, text
    q = bare(c)
    s = complete(q, electrons) if q else None
    return text(s) if s and max(x[0] for x in s) <= NMAX and max(x[1] for x in s) <= LMAX else None


def from_lines(name, group=None):
    """conf, J (twice), e of the levels in a line list. Levels with brackets or additions (calculated, uncertain) are left out"""
    L = lines(name, group)[0]
    q = pd.concat([pd.DataFrame(dict(c=L[f"conf_{a}"], t=L[f"term_{a}"], J=L[f"J_{a}"], e=L[f"E{a}(cm-1)"])).astype(str).apply(lambda s: s.str.strip()) for a in "ik"]).drop_duplicates()
    return tidy(q, name)


def tidy(q, name):
    from model import ion
    n = ion(name)[1]
    full = {c: named(c, n) for c in q.c.unique()}
    q = q.assign(conf=q.c.map(full), J2=q.J.map(spins))
    q = q[q.conf.notna() & (q.J2.map(len) == 1)]  # one definite J
    q["J2"] = q.J2.str[0].astype(int)
    if "e" in q:
        q["e"] = pd.to_numeric(q.e, errors="coerce")
        q = q[q.e.notna()]
    known = q.groupby("conf", sort=False).size()
    order = sorted(known.index, key=lambda c: (max(s[0] for s in conf(c)), c))[:MOST]
    return q[q.conf.isin(order)].reset_index(drop=True)


def jump(a, b):
    """One electron changes its shell and its l by one"""
    x, y = ({s[:2]: s[2] for s in conf(c)} for c in (a, b))
    d = {s: y.get(s, 0) - x.get(s, 0) for s in {*x, *y}}
    d = {s: v for s, v in d.items() if v}
    return sorted(d.values()) == [-1, 1] and abs(np.diff([s[1] for s in d])[0]) == 1


def pairs(L):
    """Groups (pairs of configurations) and the levels of each"""
    J = {c: d.J2.to_numpy() for c, d in L.groupby("conf", sort=False)}
    c = list(J)
    for i, a in enumerate(c):
        for b in c[i + 1:]:
            if jump(a, b):
                ok = (np.abs(J[a][:, None] - J[b][None]) <= 2) & (J[a][:, None] + J[b][None] > 0)
                if ok.any():
                    yield a, b, ok


def observed(L):
    """Wavenumber and group of every allowed line between the levels of L (conf, J2, e)"""
    E = {c: d.e.to_numpy(float) for c, d in L.groupby("conf", sort=False)}
    x, g, names = [], [], []
    for a, b, ok in pairs(L):
        d = np.abs(E[b][None] - E[a][:, None])[ok]
        d = d[d > 0]
        x.append(d)
        g.append(np.full(len(d), len(names)))
        names.append(f"{a}>{b}" if E[a].mean() < E[b].mean() else f"{b}>{a}")
    return (np.concatenate(x), np.concatenate(g), names) if x else (np.array([]), np.array([], int), [])


LIMIT = 6000  # largest number of states of a complex that is solved together


def complexes(confs):
    """Configurations of the same parity with the same number of electrons in every main shell (Layzer complex); too large ones are split"""
    from model import dimension, parity
    out = {}
    for c in confs:
        n = {}
        for s in conf(c):
            n[s[0]] = n.get(s[0], 0) + s[2]
        out.setdefault((parity(conf(c)), tuple(sorted(n.items()))), []).append(c)
    return [q for v in out.values() for q in ([v] if sum(dimension(conf(c)) for c in v) <= LIMIT else [[c] for c in v])]


@lru_cache(2)
def atoms_of(Z, confs):
    from terms import solve_all
    return solve_all(Z, sorted(confs, key=lambda c: (max(s[0] for s in conf(c)), c)), strict=False)


def theory_levels(name, L, mix=True):
    """Hartree-Fock and Slater-Condon levels for the configurations of L, the lowest ones per J, as many as L has. Same columns as L; no energy of L is used.

    mix: the configurations of a complex are solved together; a level belongs to its main configuration"""
    from atom import CM as HARTREE
    from model import dimension, ion
    from terms import Parity
    Z, _ = ion(name)
    n = L.groupby(["conf", "J2"]).size()
    confs = [c for c in dict.fromkeys(L.conf) if dimension(conf(c)) <= 13000]
    if len(confs) < 2:
        return None
    atoms = atoms_of(Z, tuple(confs))
    confs = [c for c in confs if c in atoms]
    out = []
    for C in complexes(confs) if mix else [[c] for c in confs]:
        sh = [{s[:2]: s[2] for s in conf(c)} for c in C]
        act = [s for s in sorted({s for q in sh for s in q}) if not all(q.get(s, 0) == 4 * s[1] + 2 for q in sh)]
        if not act:  # closed shells
            out.append(pd.DataFrame(dict(conf=C, J2=0, e=[atoms[c].E * HARTREE for c in C])))
            continue
        P = Parity(atoms, C, act)
        out.append(pd.DataFrame(dict(conf=np.array(C)[P.main.argmax(0)], J2=np.round(2 * P.J).astype(int), e=P.E * HARTREE)))
    T = pd.concat(out, ignore_index=True).sort_values("e", kind="stable")
    T["rank"] = T.groupby(["conf", "J2"]).cumcount()
    T = T[T["rank"] < [n.get(q, 0) for q in zip(T.conf, T.J2)]]
    return T.drop(columns="rank").reset_index(drop=True)


def visible(x, g):
    """Lines with at least a quarter of the mean energy of their group. Pairs of levels that nearly coincide give lines of tiny energy; strength goes with E^3"""
    n = np.bincount(g)
    m = np.bincount(g, x) / np.maximum(n, 1)
    return x >= m[g] / 4


def trimmed(x):
    x = np.sort(np.unique(x))
    q = int(.005 * len(x))
    return x[q:len(x) - q]


def scan(x):
    x = trimmed(x)
    if len(x) < MIN_LINES or np.log(x[-1] / x[0]) < MIN_RANGE:
        return None
    return Scan(x)
