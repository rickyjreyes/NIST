"""Test 2 and 4 of PROTOCOL.md: do the eigenvalues give the energies of the transition arrays? python energies.py [workers]. Writes results/energies.json, energies.csv.

Unit of the test: two arrays a, b of one ion, with the measured d = <ln x>_a - <ln x>_b and the predicted p = ln(E_a/E_b). One scale per ion drops out.
Weight N_a N_b, as in the interference law. At most the 25 arrays with most lines per ion; arrays with at least 3 lines.
order   share of pairs in the right order (0.5 by chance; pairs closer than 5% are left out), mean over ions
error   weighted median of |p - d| in an ion, median over ions
R2      share of the variance of ln x between the arrays of an ion that the prediction explains, one slope for all ions, the slope taken
        from the other elements (can be negative)
null    predictions exchanged between the arrays of the same ion. Ions of one isoelectronic sequence have the same arrays and similar errors, so an
        array gets the same partner in all of them (exchanging each ion alone would make chance look narrower than it is)
"""
import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import json
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

from arrays import CONTROL, GEOMETRY, MOMENTUM, PRIMARY, SENS, read
from geometry import CT

OUT = CT / "results"
CLASSES = [-1, 0, 1, 2, 3, 5, 8, 99], ["0", "1", "2", "3", "4-5", "6-8", "9+"]
ATOMIC = ["HF total energy", "HF lines", "HF eigenvalue", "energy of the orbit", "Slater's rules", "hydrogen formula"]
VERSIONS = GEOMETRY + [g + " all" for g in GEOMETRY]
PLAIN = ["size of the orbit", "size of the orbit all", MOMENTUM, MOMENTUM + " all"]  # the same orbit without curvature
CONVENTIONAL = ["HF total energy", "HF eigenvalue", "energy of the orbit", "size of the orbit", "size of the orbit all"]
EVERY = VERSIONS + list(SENS) + PLAIN + ATOMIC
FAR = 2.5  # ln E of an array is cut at this distance from the median of the ion


class Ion:
    pass


def exchange(arrays, sequence, draws, seed):
    """Random partners for the arrays of every ion: list of index arrays [draws, arrays of the ion]. The same arrays get the same partners throughout a sequence."""
    g, key, out = np.random.default_rng(seed), {}, []
    for names, q in zip(arrays, sequence):
        for a in names:
            if (q, a) not in key:
                key[q, a] = g.random(draws)
        s = np.argsort(np.array(names, dtype=str), kind="stable")
        t = np.argsort(np.array([key[q, names[i]] for i in s]), 0)
        o = np.empty((draws, len(names)), int)
        o[:, s] = s[t.T]
        out.append(o)
    return out


def flips(d, cluster, seed, draws=4000):
    """Is the mean difference d above or below zero? Signs flipped at random for whole clusters."""
    u, c = np.unique(cluster, return_inverse=True)
    s, o = np.bincount(c, d), float(np.mean(d))
    z = np.random.default_rng(seed).choice([-1.0, 1.0], (draws, len(u))) @ s / len(d)
    return dict(mean=o, p_better=float((np.sum(z >= o - 1e-15) + 1) / (draws + 1)), p_worse=float((np.sum(z <= o + 1e-15) + 1) / (draws + 1)))


def ions(T, measured="ln_measured", count="found", least=3, top=25, columns=EVERY):
    out = []
    for n, d in T[(T[count] >= least) & np.isfinite(T[measured])].groupby("spectrum", sort=False):
        d = d.sort_values(count, ascending=False, kind="stable").head(top)
        if len(d) < 2:
            continue
        q = Ion()
        q.name, q.Z, q.charge, q.electrons, q.set = n, int(d.Z.iloc[0]), int(d.charge.iloc[0]), int(d.electrons.iloc[0]), d["set"].iloc[0]
        q.y, q.w = d[measured].to_numpy(float), d[count].to_numpy(float)
        i, j = np.triu_indices(len(d), 1)
        q.i, q.j, q.d, q.W = i, j, q.y[i] - q.y[j], q.w[i] * q.w[j]
        q.far = np.abs(q.d) > .05
        if not q.far.any():
            continue
        with np.errstate(all="ignore"):
            P = np.log(np.abs(d[columns].to_numpy(float)))
        P[~np.isfinite(P)] = np.nan
        m = np.nanmedian(P, 0)
        q.P = np.clip(P, m - FAR, m + FAR)
        q.wrong = (d[columns].to_numpy(float) < 0)
        q.arrays = d.array.tolist()
        out.append(q)
    return out


def order(q, p):
    """Share of pairs in the right order for predictions p [..., arrays]."""
    s = (p[..., q.i] - p[..., q.j]) * q.d
    r = np.where(np.isfinite(s) & (s != 0), s > 0, .5)
    return (r * (q.W * q.far)).sum(-1) / (q.W * q.far).sum()


def median(v, w):
    ok = np.isfinite(v)
    if not ok.any():
        return np.nan
    i = np.argsort(v[ok])
    c = w[ok][i].cumsum()
    return float(v[ok][i][np.searchsorted(c, c[-1] / 2)])


def error(q, p):
    return median(np.abs(p[q.i] - p[q.j] - q.d), q.W)


def moments(q, X, y=None):
    """Within-ion sums for a regression of y on the columns X, every ion with weight one."""
    w = q.w / q.w.sum()
    X = np.where(np.isfinite(X), X, np.nanmean(X, 0) if len(X) else 0)
    X = np.where(np.isfinite(X), X, 0)
    X = X - w @ X
    y = q.y - w @ q.y
    return (X * w[:, None]).T @ X, (X * w[:, None]).T @ y, float(w @ y ** 2)


def held_out(M, fold):
    """R2 of the regression with coefficients from the other folds. M: list of (XX, Xy, yy)."""
    A, b, c = np.array([m[0] for m in M]), np.array([m[1] for m in M]), np.array([m[2] for m in M])
    left = np.empty(len(M))
    for v in np.unique(fold):
        t = fold == v
        s = A[~t].sum(0)
        beta = np.linalg.solve(s + 1e-9 * np.trace(s) * np.eye(len(s)), b[~t].sum(0))
        left[t] = c[t] - 2 * b[t] @ beta + np.einsum("i,nij,j->n", beta, A[t], beta)
    return 1 - left.sum() / c.sum(), left, c


def slope(M):
    s = sum(m[0] for m in M)
    return np.linalg.solve(s + 1e-12 * np.trace(s) * np.eye(len(s)), sum(m[1] for m in M))


def by_class(Q, v):
    c = pd.cut(pd.Series([q.charge for q in Q]), CLASSES[0], labels=CLASSES[1]).astype(str)
    return {k: float(np.nanmean(v[(c == k).to_numpy()])) for k in CLASSES[1] if (c == k).any()}


def score(Q, draws=2000, seed=1):
    """Every version on the ions Q."""
    el, seq = np.array([q.Z for q in Q]), np.array([q.electrons for q in Q])
    perm = exchange([q.arrays for q in Q], seq, draws, seed)
    out, O, L = {}, {}, {}
    for c, name in enumerate(EVERY):
        o = np.array([order(q, q.P[:, c]) for q in Q])
        z = np.mean([order(q, q.P[:, c][s]) for q, s in zip(Q, perm)], 0)
        M = [moments(q, q.P[:, [c]]) for q in Q]
        r2, left, c2 = held_out(M, el)
        e = np.array([error(q, q.P[:, c]) for q in Q])
        O[name], L[name] = o, left / c2.mean()
        out[name] = dict(order=float(o.mean()), order_chance=float(z.mean()), order_chance_sd=float(z.std()), order_p=float((np.sum(z >= o.mean()) + 1) / (draws + 1)), error=float(np.nanmedian(e)), R2=float(r2), slope=float(slope(M)[0]),
                         wrong_sign=float(np.mean([q.wrong[:, c].mean() for q in Q])), missing=float(np.mean([np.isnan(q.P[:, c]).mean() for q in Q])), order_by_charge=by_class(Q, o), error_by_charge=by_class(Q, e))
    for name in out:  # against the size of the same orbit, whole isoelectronic sequences flipped
        out[name]["order_minus_size"] = flips(O[name] - O["size of the orbit"], seq, seed)
        out[name]["R2_minus_size"] = flips(L["size of the orbit"] - L[name], seq, seed)
    return out


def beyond(Q, base, extra, draws=1000, seed=2):
    """Gain in held-out R2 when `extra` joins `base`; null: extra exchanged between the arrays of the ion. Leave one element, one sequence out."""
    b, x = [EVERY.index(c) for c in base], EVERY.index(extra)
    p, perm = len(b), exchange([q.arrays for q in Q], [q.electrons for q in Q], draws, seed)
    A, B, yy = np.zeros((draws + 1, len(Q), p + 1, p + 1)), np.zeros((draws + 1, len(Q), p + 1)), np.zeros(len(Q))
    for i, q in enumerate(Q):  # draw 0 is the real assignment
        w = q.w / q.w.sum()
        f = lambda v: np.where(np.isfinite(v), v, np.nanmean(v) if np.isfinite(v).any() else 0.0)
        X = np.column_stack([f(q.P[:, c]) for c in b])
        X = X - w @ X
        y = q.y - w @ q.y
        z = f(q.P[:, x])[np.vstack([np.arange(len(y)), perm[i]])]
        z = z - (z @ w)[:, None]
        A[:, i, :p, :p] = (X * w[:, None]).T @ X
        A[:, i, :p, p] = A[:, i, p, :p] = (z * w) @ X
        A[:, i, p, p] = (z * z) @ w
        B[:, i, :p], B[:, i, p], yy[i] = (X * w[:, None]).T @ y, (z * w) @ y, w @ y ** 2

    def left(fold, k):
        """Squared error per ion [draws, ions] with coefficients from the other folds, first k columns only."""
        a, c, out = A[..., :k, :k], B[..., :k], np.empty(B.shape[:2])
        for v in np.unique(fold):
            t = fold == v
            s = a[:, ~t].sum(1)
            s = s + 1e-9 * np.trace(s, axis1=1, axis2=2)[:, None, None] * np.eye(k)
            beta = np.linalg.solve(s, c[:, ~t].sum(1)[..., None])[..., 0]
            out[:, t] = yy[t] - 2 * np.einsum("dik,dk->di", c[:, t], beta) + np.einsum("dj,dijk,dk->di", beta, a[:, t], beta)
        return out
    out = {}
    for tag, fold in (("element", np.array([q.Z for q in Q])), ("sequence", np.array([q.electrons for q in Q]))):
        l0, l1 = left(fold, p)[0], left(fold, p + 1)
        r0, r1 = 1 - l0.sum() / yy.sum(), 1 - l1.sum(1) / yy.sum()
        out[tag] = dict(R2_without=float(r0), R2_with=float(r1[0]), gain=float(r1[0] - r0))
        if tag == "element":
            out["p"] = float((np.sum(r1[1:] >= r1[0]) + 1) / (draws + 1))
        else:  # bootstrap over sequences
            u = np.unique(fold)
            d = np.array([[(l0 - l1[0])[fold == v].sum(), yy[fold == v].sum()] for v in u])
            k = np.random.default_rng(seed).integers(0, len(u), (4000, len(u)))
            out["gain_95"] = [float(v) for v in np.percentile(d[k, 0].sum(1) / d[k, 1].sum(1), [2.5, 97.5])]
    out["coefficients"] = [float(v) for v in np.linalg.solve(A[0].sum(0), B[0].sum(0))]
    return out


def holm(p):
    p = np.asarray(p, float)
    i = np.argsort(p)
    q = np.empty(len(p))
    q[i] = np.minimum(1, np.maximum.accumulate(p[i] * (len(p) - np.arange(len(p)))))
    return q


def group(tag):
    """All versions on one group of lists."""
    T = read()
    if tag == "observed wavelengths only":
        Q = ions(T, "ln_observed", "observed")
        return tag, dict(ions=len(Q), versions={k: v for k, v in score(Q, 500).items() if k in [PRIMARY, "size of the orbit", *ATOMIC]})
    Q = ions(T if tag == "together" else T[T.set == tag])
    S = score(Q)
    for v, p in zip(VERSIONS, holm([S[v]["order_p"] for v in VERSIONS])):
        S[v]["order_p_holm"] = float(p)
    return tag, dict(ions=len(Q), arrays=int(sum(len(q.y) for q in Q)), pairs=int(sum(q.far.sum() for q in Q)), versions=S)


def added(v):
    """What version v adds to Hartree-Fock, to the size of the orbit, to both and to all conventional estimates."""
    Q, d = ions(read()), 1000
    out = {"Hartree-Fock": beyond(Q, ["HF total energy"], v, d)}
    if v != "size of the orbit":
        out |= {"Hartree-Fock and orbit size": beyond(Q, ["HF total energy", "size of the orbit"], v, d), "orbit size": beyond(Q, ["size of the orbit"], v, d)}
    if v in VERSIONS:
        out |= {"all conventional estimates": beyond(Q, CONVENTIONAL, v, d)}
    return v, out


def main(workers):
    R = {}
    with ProcessPoolExecutor(workers) as ex:
        a = ex.map(group, ["survey", "later", "together", "observed wavelengths only"])
        b = ex.map(added, [PRIMARY] + [g for g in VERSIONS if g != PRIMARY] + ["size of the orbit", "size of the orbit all", "mean curvature", "energy of the orbit"])
        R |= dict(a)
        R["beyond"] = dict(b)
    for k in ("Hartree-Fock", "Hartree-Fock and orbit size", "orbit size", "all conventional estimates"):
        for v, p in zip(VERSIONS, holm([R["beyond"][v][k]["p"] for v in VERSIONS])):
            R["beyond"][v][k]["p_holm"] = float(p)
    OUT.mkdir(exist_ok=True)
    (OUT / "energies.json").write_text(json.dumps(R, indent=1) + "\n")
    show(R)
    rows = []
    for q in ions(read()):
        for a in range(len(q.y)):
            rows.append(dict(spectrum=q.name, set=q.set, Z=q.Z, charge=q.charge, array=q.arrays[a], lines=int(q.w[a]), ln_measured=q.y[a], **{c: q.P[a, EVERY.index(c)] for c in (PRIMARY, "size of the orbit", "HF total energy")}))
    pd.DataFrame(rows).to_csv(OUT / "energies.csv", index=False, float_format="%.5g")


def show(R):
    for tag in ("survey", "later", "together", "observed wavelengths only"):
        print("==", tag, {k: v for k, v in R[tag].items() if k != "versions"})
        for k, v in sorted(R[tag]["versions"].items(), key=lambda q: -q[1]["order"]):
            print(f"  {k:28s} order {v['order']:.3f} (chance {v['order_chance']:.3f} +- {v['order_chance_sd']:.3f}, p {v['order_p']:.4f}) error {v['error']:.3f} R2 {v['R2']:.3f} slope {v['slope']:.2f} wrong sign {v['wrong_sign']:.2f} missing {v['missing']:.3f} | minus size: order {v['order_minus_size']['mean']:+.3f} p {v['order_minus_size']['p_better']:.4f}/{v['order_minus_size']['p_worse']:.4f} R2 {v['R2_minus_size']['mean']:+.3f} p {v['R2_minus_size']['p_better']:.4f}/{v['R2_minus_size']['p_worse']:.4f}")
    for v, d in R["beyond"].items():
        print(f"{v:28s}", {k: (round(x["element"]["R2_without"], 4), round(x["element"]["gain"], 4), round(x["sequence"]["gain"], 4), x["p"], round(x.get("p_holm", np.nan), 3), [round(c, 2) for c in x["coefficients"]]) for k, x in d.items()})


if __name__ == "__main__":
    if sys.argv[1:] == ["show"]:
        show(json.loads((OUT / "energies.json").read_text()))
    else:
        main(int(sys.argv[1]) if len(sys.argv) > 1 else 4)
