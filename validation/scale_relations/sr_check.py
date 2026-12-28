"""The main result of the molecules once more, without the code of the study: python sr_check.py

Plain Fourier power of ln E with a smooth background removed, own list of lines, Pearson correlation of the curves, exchange among all molecules."""
from pathlib import Path

import numpy as np
import pandas as pd

SR = Path(__file__).resolve().parent
K = np.arange(4, 80, .04)


def curve(E):
    x = [abs(E[u, n + s] - E[v, n]) for v in range(4) for u in range(v, 4) for n in range(11) for s in (1, -1) if 0 <= n + s <= 10 and not (u == v and s < 0)]
    l = np.log([e for e in x if e > 0])
    P = np.abs(np.exp(1j * np.outer(K, l)).sum(1)) * (1 - np.exp(-(K * .0863) ** 2 / 2))
    P[K < 6 * np.pi / np.ptp(l)] = np.nan
    return P ** 2


def rotor(w, x, B, a, D):
    v, j = np.arange(4)[:, None] + .5, (np.arange(11) * np.arange(1, 12))[None]
    return w * v - x * v ** 2 + B * j - a * v * j - D * j ** 2


def match(a, b):
    ok = np.isfinite(a) & np.isfinite(b)
    return np.corrcoef(a[ok], b[ok])[0, 1]


T = pd.read_csv(SR / "theory.csv", keep_default_na=False).set_index(["a", "b"])
C = pd.read_csv(SR / "constants.csv", keep_default_na=False)
c = C[["omega", "omega_x", "B", "alpha", "D"]].to_numpy(float)
O = [curve(rotor(*q)) for q in c]
t = [T.loc[q] for q in zip(C.a, C.b)]
P = [curve(np.array([[q[f"E{v}_{n}"] for n in range(11)] for v in range(4)], float)) for q in t]
Q = [curve(rotor(q.omega / q.B, 0, 1, 0, 0)) for q in t]
k = lambda X: np.array([K[np.nanargmax(y)] for y in X])
rng = np.random.default_rng(5)
for name, X in (("first principles", P), ("omega / B alone", Q)):
    M = np.array([[match(p, o) for p in X] for o in O])
    H = np.abs(np.log(k(X)[None] / k(O)[:, None])) < .03
    z = [(M[np.arange(len(M)), p].mean(), H[np.arange(len(M)), p].mean()) for p in (rng.permutation(len(M)) for _ in range(2000))]
    print(f"{name}: curve {np.diag(M).mean():.2f}, exchanged {np.mean(z, 0)[0]:.2f}; k within 3% {np.diag(H).mean():.0%}, exchanged {np.mean(z, 0)[1]:.0%}; highest of 2,000 exchanges {np.max(z, 0)[0]:.2f}, {np.max(z, 0)[1]:.0%}")
