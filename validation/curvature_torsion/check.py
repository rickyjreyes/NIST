"""Second calculation of the main numbers: python check.py. Writes results/check.json.

It shares no code with the tests of this study. Taken over are only the potential U(r), the energy and the angular momentum of a level (part 1)
and the tables of array energies (parts 2 and 3).
1. Orbits from Newton's equations in Cartesian coordinates, curvature |v x a| / |v|^3, and the operator on a uniform grid of arc length.
2. Order of the arrays as the study counts it: arrays with 3 lines or more, at most the 25 largest of an ion; every pair has the product of its two
   numbers of lines as weight; pairs closer than 0.05 in ln E are left out; predictions further than 2.5 in ln E from the median of the ion are set
   to that limit. For new levels every array counts once. Then the same with every pair counted once, nothing left out and nothing cut.
3. k as the highest maximum of the interference law between 0.5 and 80, against the predictions for other lists."""
import json
import sys

import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh

from geometry import CT, Orbit, coulomb, potentials

VERSIONS = {"geometry": "orbit ground rest", "density": "density ground rest", "size": "size of the orbit", "HF": "HF total energy"}
LEVELS = {"Na I": (11, (("[Ne]3s1", 3, 0), ("[Ne]3p1", 3, 1), ("[Ne]3d1", 3, 2))), "Pt VIII": (78, (("[Xe]4f14.5d3", 5, 2), ("[Xe]4f14.5d2.6s1", 6, 0), ("[Xe]4f14.5d2.6p1", 6, 1)))}


def orbit(U, E, L, points=60000):
    """Semi-axis and sqrt(lambda_0) of the orbit with energy E and angular momentum L."""
    q = lambda r: 2 * (E - U(r)[0]) - L * L / r ** 2
    g = np.geomspace(1e-6, 1e3, 200000)
    c = np.flatnonzero(np.diff(np.sign(q(g))))
    near, far = brentq(q, g[c[0]], g[c[0] + 1], xtol=1e-14), brentq(q, g[c[-1]], g[c[-1] + 1], xtol=1e-12)

    def newton(t, y):
        r = np.hypot(y[0], y[1])
        a = -float(U(r)[1]) / r
        return [y[2], y[3], a * y[0], a * y[1], np.hypot(y[2], y[3])]

    closest = lambda t, y: y[0] * y[2] + y[1] * y[3]
    closest.terminal, closest.direction = True, 1
    s = solve_ivp(newton, (0, 1e5), [far, 0, 0, L / far, 0], events=closest, rtol=1e-11, atol=1e-13, dense_output=True, first_step=1e-6, method="DOP853")
    x, y, u, v, arc = s.sol(np.linspace(0, s.t_events[0][0], 400001))
    r = np.hypot(x, y)
    a = -U(r)[1] / r
    kappa = np.abs(u * a * y - v * a * x) / np.hypot(u, v) ** 3
    h = arc[-1] / points  # half a radial period with Neumann conditions
    V = 2 / 3 * np.interp((np.arange(points) + .5) * h, arc, kappa ** 2)
    off = np.full(points - 1, -1 / h ** 2)
    A = diags([off, np.r_[1, np.full(points - 2, 2), 1] / h ** 2 + V, off], [-1, 0, 1], format="csc")
    return (near + far) / 2, float(np.sqrt(eigsh(A, 1, sigma=0, which="LM")[0][0]))


def orbits():
    from terms import solve_all
    out = {}
    todo = [(f"H {n}{'spd'[l]}", coulomb(1), n, l) for n, l in ((1, 0), (2, 1), (3, 2))]
    for name, (Z, want) in LEVELS.items():
        A = solve_all(Z, [c for c, _, _ in want], strict=False)
        for c, n, l in want:
            todo.append((f"{name} {n}{'spd'[l]}", potentials(A[c])[[s[:2] for s in A[c].sh].index((n, l))], n, l))
    for name, U, n, l in todo:
        o = Orbit(U, n, l)
        a, g = orbit(U, o.E, o.L)
        out[name] = dict(a=o.a, a_check=a, gap=float(np.sqrt(o.ground())), gap_check=g)
    return out


def share(T, study, least):
    """Mean over the ions of the share of pairs in the right order; study: with the weights and limits of the study."""
    out = []
    T = T[np.isfinite(T.ln_measured) & (T.found >= least)]
    for n, d in T.groupby("spectrum", sort=False):
        d = d.sort_values("found", ascending=False, kind="stable")
        d = d if least == 1 and (d.found == 1).all() else d.head(25)
        i, j = np.triu_indices(len(d), 1)
        y, w = d.ln_measured.to_numpy(), d.found.to_numpy(float)
        W = w[i] * w[j] * (np.abs(y[i] - y[j]) > .05) if study else (y[i] != y[j]).astype(float)
        if W.sum() == 0:
            continue
        r = dict(name=n, charge=d.charge.iloc[0])
        for k, c in VERSIONS.items():
            if c not in d:
                continue
            x = np.log(d[c].abs().where(d[c] != 0)).to_numpy()
            x = np.clip(x, np.nanmedian(x) - 2.5, np.nanmedian(x) + 2.5) if study else x
            s = np.sign(x[i] - x[j]) * np.sign(y[i] - y[j])
            r[k] = float((W * np.where(np.isfinite(s), (s + 1) / 2, .5)).sum() / W.sum())
        out.append(r)
    q = pd.DataFrame(out)
    f = lambda q: dict(ions=len(q), **{k: float(q[k].mean()) for k in VERSIONS if k in q})
    return dict(f(q), neutral=f(q[q.charge == 0]))


def frequencies(T, S, draws=4000):
    """Share of the lists whose predicted k is within 10% of the measured one, and the same with predictions of other lists."""
    k, g, out = np.arange(.5, 80, .02), np.random.default_rng(1), {}
    S = S[np.isfinite(S.k_R4)].set_index("spectrum").k
    groups = {n: d for n, d in T.groupby("spectrum", sort=False) if n in S.index}
    for name, c in {**VERSIONS, "measured": None}.items():
        p = []
        for d in groups.values():
            m = d.ln_measured if c is None else np.log(d[c].abs().where(d[c] != 0))
            s, w = d["width_measured" if c is None else "HF width"].to_numpy(), d.lines.to_numpy(float)
            ok = np.isfinite(m.to_numpy()) & np.isfinite(s)
            A = (w[ok, None] * np.exp(1j * k * m.to_numpy()[ok, None] - (k * s[ok, None]) ** 2 / 2)).sum(0) * (1 - np.exp(-(k * .0863) ** 2 / 2))
            p.append(k[np.abs(A).argmax()])
        p, o = np.array(p), S[list(groups)].to_numpy()
        hit = lambda p: float(np.mean(np.abs(p / o - 1) < .1))
        out[name] = dict(lists=len(o), own=hit(p), others=float(np.mean([hit(g.permutation(p)) for _ in range(draws)])))
    return out


def tables():
    """Name -> table of the arrays, least number of lines in an array."""
    # levels.csv names the lower configuration first, the predictions could not know which one that is
    key = lambda T, turn: T.spectrum + " " + (T.array.map(lambda a: ">".join(sorted(a.split(">")))) if turn else T.array)
    lists, levels = pd.read_csv(CT / "results" / "unused.csv"), pd.read_csv(CT / "results" / "levels.csv")
    levels = levels.assign(ln_measured=np.log(levels.measured_cm), found=1, charge=0)
    out = {"earlier lists": (pd.read_csv(CT / "arrays.csv.gz"), 3)}
    for name, T, folder in (("unopened lists", lists, "unused"), ("new levels", levels, "levels")):  # the predictions as they were committed before
        P = pd.read_csv(CT / folder / "predictions.csv.gz")
        P = P.assign(key=key(P, folder == "levels"))[["key", *VERSIONS.values()]]
        out[name] = T.assign(key=key(T, folder == "levels"))[["key", "spectrum", "charge", "found", "ln_measured"]].merge(P, on="key", validate="one_to_one"), 1
    return out


def main():
    T = tables()
    out = dict(orbits=orbits(), order={n: {"as in the study": share(t, True, m), "every pair counts once": share(t, False, m)} for n, (t, m) in T.items()}, k_within_10pct=frequencies(T["earlier lists"][0], pd.read_csv(CT / "spectra.csv")))
    (CT / "results" / "check.json").write_text(json.dumps(out, indent=1) + "\n")
    for n, o in out["orbits"].items():
        print(f"{n:12s} sqrt(lambda_0) {o['gap']:.5f}, check {o['gap_check']:.5f}")
    for n, o in out["order"].items():
        for w, q in o.items():
            print(f"{n:15s} {w:22s}", {k: round(v, 4) for k, v in q.items() if k != "neutral"}, "neutral", {k: round(v, 3) for k, v in q["neutral"].items()})
    print({n: (round(q["own"], 3), round(q["others"], 3)) for n, q in out["k_within_10pct"].items()})


if __name__ == "__main__":
    sys.exit(main())
