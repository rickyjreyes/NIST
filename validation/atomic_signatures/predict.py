"""Frozen prediction for Fe II beyond 50,000 per cm.

python predict.py freeze            write predictions/Fe_II.json (done once, before any such line was seen)
python predict.py evaluate FILE     score a NIST line list with the frozen rule (not yet run)
"""
import json
import sys

import numpy as np
from scipy.signal import lfilter

from core import *  # noqa: F403

OUT = HERE / "predictions" / "Fe_II.json"
LO, HI, FINE = 50000.0, 100000.0, 16


def region(width):
    n = int(np.log(HI / LO) / width)
    edges = np.log(LO) + width * np.arange(n + 1)
    return edges, (edges[1:] + edges[:-1]) / 2


def score(Y, P):
    _, mid = region(P["bin_width_ln"])
    Y = np.atleast_2d(Y)
    B = etv.baseline_of(Y)
    m0 = fit(Y, B, mid, P["k"])[2]
    one = np.ones(len(Y))
    return frozen_score(Y, m0, P["A"] * np.cos(P["phi_ln"]) * one, -P["A"] * np.sin(P["phi_ln"]) * one, P["k"] * one, mid), m0


def simulate(g, T, env, P, harmonic):
    """Cox counts around the smooth envelope env [bins]."""
    _, mid = region(P["bin_width_ln"])
    n, w = len(mid), P["bin_width_ln"] / FINE
    s, L = P["cox"]
    rho = np.exp(-w / L)
    e = g.standard_normal((T, n * FINE)) * s * np.sqrt(1 - rho ** 2)
    e[:, 0] = g.standard_normal(T) * s
    x = np.exp(lfilter([1.0], [1.0, -rho], e, axis=1) - s * s / 2).reshape(T, n, FINE).mean(2)
    if harmonic:
        h = np.exp(P["A"] * np.cos(P["k"] * mid + P["phi_ln"]))
        x = x * h / ((env * h).sum() / env.sum())
    return g.poisson(env * x).astype(float)


def freeze():
    r = json.loads((HERE / "results" / "Fe_II.json").read_text())
    S = setup(load("Fe_II"))
    P = dict(spectrum="Fe II", region_per_cm=[LO, HI], k=r["k"], phi_ln=r["phi_ln"], A=r["A"], bin_width_ln=S.res[1].edges[1] - S.res[1].edges[0],
             cox=r["cox_settings"][0][1:], statistic="2 log likelihood ratio of the frozen harmonic against the 6-bin smoothed baseline",
             decision="supported if the statistic is positive and p < 0.05 against 10,000 Cox simulations; otherwise not supported",
             minimum_lines=1000, status="frozen; no Fe II line beyond 50,000 per cm has been downloaded or examined")
    n = np.arange(-40, 80)
    c = np.exp((2 * np.pi * n - P["phi_ln"]) / P["k"])
    P["crests_per_cm"] = [round(float(v), 1) for v in c if LO < v < HI]
    P["power"] = {}
    _, mid = region(P["bin_width_ln"])
    for q, N in enumerate((500, 1000, 2000, 4000)):
        env = np.full(len(mid), N / len(mid))
        t0 = score(simulate(etv.rng_for(950, 2 * q), 4000, env, P, False), P)[0]
        t1 = score(simulate(etv.rng_for(950, 2 * q + 1), 4000, env, P, True), P)[0]
        P["power"][str(N)] = float((t1 > max(0, np.quantile(t0, .95))).mean())
    OUT.parent.mkdir(exist_ok=True)
    OUT.write_text(json.dumps(P, indent=1) + "\n")
    return P


def evaluate(counts, P, sims=10000):
    t, m0 = score(counts, P)
    x = score(simulate(etv.rng_for(951, 0), sims, m0[0], P, False), P)[0]
    p = float(((x >= t[0]).sum() + 1) / (sims + 1))
    return dict(lines=int(counts.sum()), statistic=float(t[0]), p=p, eligible=bool(counts.sum() >= P["minimum_lines"]), supported=bool(t[0] > 0 and p < .05))


if __name__ == "__main__":
    if sys.argv[1] == "freeze":
        if OUT.exists():
            sys.exit("already frozen")
        print(json.dumps(freeze(), indent=1))
    else:
        P = json.loads(OUT.read_text())
        L = etv.canon.clean_lines(etv.canon.read_nist_csv(sys.argv[2]), ion=None)
        print(json.dumps(evaluate(np.histogram(L["ell"], region(P["bin_width_ln"])[0])[0].astype(float), P), indent=1))
