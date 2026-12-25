"""Numerical checks of the statements in DERIVATION.md: python cc_derive.py -> results/derivation.json"""
import json

import numpy as np

from cc_law import RES

K = np.arange(1., 80., .0005)


def power(mu, s, w, Q, k=K, theta=None):
    """P(k) of groups with centres mu, Gaussian widths s and weights w after a background of width Q is taken away"""
    f = w[:, None] * np.exp(-k ** 2 * s[:, None] ** 2 / 2 + 1j * k * mu[:, None])
    if theta is not None:
        f = f * np.exp(1j * theta(k))
    return np.abs(f.sum(0)) ** 2 * (1 - np.exp(-k ** 2 * Q ** 2 / 2)) ** 2


def peak(P, near, width):
    i = np.abs(K - near) < width
    return float(K[i][P[i].argmax()])


def shift(k, D, s, Q):
    """D2: displacement of the peak of two groups by their width s and by the background Q"""
    e = np.exp(-k ** 2 * Q ** 2 / 2)
    return 4 * k / D ** 2 * (Q ** 2 * e / (1 - e) - s ** 2)


def main():
    o, r = {}, np.random.default_rng(12)
    # D1 weights do not move the peak of two equal shapes; the sum over pairs is the power
    q = [peak(power(np.array([0, 1.]), np.zeros(2), np.array([1, v]), 50.), 2 * np.pi * 3, 2) for v in (.1, .3, 1., 4.)]
    o["weights: largest displacement"] = float(np.ptp(q))
    # D2
    T = []
    for D, s, Q, n in ((1.2, .02, .0863, 5), (.6436, .1, .19676, 1), (.6436, .05, .19676, 1), (1.8, .03, .0863, 9), (.9, .04, .0863, 4)):
        k = 2 * np.pi * n / D
        T.append(dict(separation=D, width=s, background=Q, n=n, k_n=k, formula=k + shift(k, D, s, Q), exact=peak(power(np.array([0, D]), np.array([s, s]), np.ones(2), Q), k, np.pi / D * .9)))
    o["two groups: shift"] = T
    # D3 a group split into halves by d: factor cos(kd/2), zero at pi/d
    o["split: factor at pi/d"] = float(abs(np.cos(np.pi / 2)))
    # D4 dilation and power
    m, s, w = r.normal(0, 1, 9), r.uniform(.01, .05, 9), r.uniform(.2, 1, 9)
    P = power(m, s, w, .0863)
    o["dilation: largest change"] = float(np.abs(power(m + np.log(7.3), s, w, .0863) - P).max() / P.max())
    b = .5
    a = power(b * m, b * s, w, b * .0863, K / b)
    o["power law: largest change"] = float(np.abs(a - P).max() / P.max())
    # D5 loops: sum over modes with 1/E weights is the spectral zeta function; size only turns the phase
    L = np.arange(400) ** 2 + 2 / 3
    k = np.linspace(5, 60, 400)
    S = lambda c: (c * L[:, None]) ** (-.5) * (c * L[:, None]) ** (.5j * k)
    o["loop size: largest change of the modulus"] = float(np.abs(np.abs(S(3.7).sum(0)) * np.sqrt(3.7) - np.abs(S(1.).sum(0))).max())
    # D6 mixed rungs sit half a turn off
    g = lambda r: .6 - np.log((1 + r) / 2) / (5 * np.log(r))
    o["mixed rung, turns"] = {str(v): float(g(v)) for v in (1.0001, 1.5, 1.7, 1.90324, 2.)}
    # D7 neighbour rungs with mixed weight c: amplitude of the fundamental and of the second harmonic
    rr = 1.90324
    k1, x = 2 * np.pi / np.log(rr), .6 * np.log(rr) - .2 * np.log((1 + rr) / 2)
    o["mixed share c: amplitudes"] = {str(c): [float(abs(2 + c * np.exp(1j * n * k1 * x)) / (2 + c)) for n in (1, 2)] for c in (0, .5, 1, 2)}
    (RES / "derivation.json").write_text(json.dumps(o, indent=1) + "\n")
    print(json.dumps(o, indent=1))


if __name__ == "__main__":
    main()
