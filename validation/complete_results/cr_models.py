"""The rules that are compared on molecules. Shared by cr_blind.py and cr_controls.py. Every rule reads calculated levels only."""
import sys
from pathlib import Path

CR = Path(__file__).resolve().parent
sys.path.insert(0, str(CR.parent / "scale_relations"))
sys.path.insert(1, str(CR.parent / "collective_closure"))
import sr_molecules as M
from sr_atoms import KG, NEAR, match, np, pd
from sr_potential import NMAX, VMAX

import cc_loops as L
from pc_groups import pair_rule
from pc_measure import kmin

RES = CR / "results"
CLASS = {"H": "hydride", "D": "hydride", "O": "oxide", "F": "fluoride", "Cl": "chloride", "Br": "bromide", "I": "iodide", "S": "sulfide", "Se": "sulfide", "N": "nitride", "C": "carbide"}


def kind(a, b):
    return "equal atoms" if a == b else "hydride" if {a, b} & {"H", "D"} else CLASS[b]


def matrix_of(row):
    return row[[f"E{v}_{n}" for v in range(VMAX + 1) for n in range(NMAX + 1)]].to_numpy(float).reshape(VMAX + 1, NMAX + 1)


def groups(E):
    """Line groups of a molecule: all lines with the same change of v. ln-mean, width, number"""
    out = []
    for d in range(VMAX + 1):
        x = np.concatenate([np.r_[np.abs(E[v + d, 1:] - E[v, :-1]), np.abs(E[v + d, :-1] - E[v, 1:]) if d else []] for v in range(VMAX + 1 - d)])
        l = np.log(x)
        out.append((l.mean(), l.std(), len(l)))
    return np.array(out).T


def pair(E, R, only=None):
    """Pair rule of physical_closure (one ratio, one integer); only=1: k = 2 pi / ln q, no integer. None if no k is allowed"""
    m, s, w = groups(E)
    q = np.array(pair_rule(m, s, w, 1e9, top=100000) or []).reshape(-1, 6)
    if only:
        i, j = np.unravel_index(np.argmax(np.triu(np.outer(w, w), 1)), (len(w),) * 2)
        return float(2 * np.pi * only / abs(m[i] - m[j]))
    q = q[q[:, 0] >= kmin(R) - 1e-9]
    return float(q[q[:, 5].argmax(), 0]) if len(q) else np.nan


def loop(R, weight=2 / 3, stretch=1.):
    """Curve of the modes of a circular loop, H = -d2/ds2 + weight (kappa2 + tau2), E = sqrt(lambda). weight 0: a ladder of whole numbers"""
    j = np.arange(200)
    E = np.sort(np.sqrt(np.r_[j, j[1:]] ** 2 + weight))
    P = L.template(E[E > 0], "modes, even", R)[0]
    return np.where(KG >= kmin(R) - 1e-9, np.interp(KG / stretch, KG, P), np.nan)


root = lambda P: np.sqrt(np.maximum(P, 0))


def partial(P, D, Q):
    """Correlation of the curves P and D after the part that Q explains is taken out of both (square roots, as in match)"""
    ok = np.isfinite(P) & np.isfinite(D) & np.isfinite(Q)
    p, d, q = (root(x[ok]) - root(x[ok]).mean() for x in (P, D, Q))
    p, d = p - q * (p @ q) / (q @ q), d - q * (d @ q) / (q @ q)
    return float(p @ d / np.sqrt((p @ p) * (d @ d)))


def loop_scores(D, Q, R):
    """D measured curve, Q conventional prediction. specific: match lost by stretching; curvature: weight 2/3 against 0; beyond: partial match given Q, minus stretched"""
    c, z = loop(R), loop(R, 0.)
    st = [loop(R, stretch=s) for s in L.STRETCH]
    return dict(loop=match(c, D), specific=match(c, D) - np.mean([match(x, D) for x in st]), ladder=match(z, D), curvature=match(c, D) - match(z, D), beyond=partial(c, D, Q) - np.mean([partial(x, D, Q) for x in st]))


def scan(E):
    S = M.V.scan(M.lines(E))
    return float(S.k), S.curve().astype(np.float32), float(S.R)
