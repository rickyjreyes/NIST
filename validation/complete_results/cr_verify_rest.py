"""Second implementation of the other main numbers: python cr_verify_rest.py <gfall.dat>  -> results/verify_rest.json
1. Fe II in Kurucz's list: author's frozen test and the clumped lines. Own parser, histogram, fit, clump process and generator; only strength and range of the clumps are taken from the first run.
2. The 88 blind ions: own curves, own matches, own exchange of whole isoelectronic sequences. Line lists and frozen predictions are read with the functions of the studies.
3. Corrected p-values and sigma of results.csv: Holm from its definition; sigma from the error function.
4. Every file frozen in rule.json still has its hash; the predictions were committed before the constants."""
import csv
import hashlib
import json
import math
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

import cr_verify as V

HERE = Path(__file__).resolve().parent
K0 = 31.3265306122449


def fixed(Y, u, base):
    """improvement by a wave at K0 for each row of Y, amplitude, phase"""
    z = (u - u.mean()) / u.std()

    def fit(X):
        b = np.zeros((len(Y), X.shape[1]))
        b[:, 0] = np.log(np.maximum(Y.sum(1), 1e-12) / base.sum(1))
        for _ in range(60):
            m = base * np.exp(np.clip(b @ X.T, -10, 10))
            H = np.einsum("bt,cb,bs->cts", X, m, X, optimize=True) + 1e-8 * np.eye(X.shape[1])
            s = np.linalg.solve(H, ((Y - m) @ X - 1e-8 * b)[..., None])[..., 0]
            b += s
            if np.abs(s).max() < 1e-8:
                break
        m = base * np.exp(np.clip(b @ X.T, -10, 10))
        return 2 * (m - Y + np.where(Y > 0, Y * np.log(np.maximum(Y, 1e-300) / m), 0)).sum(1), b, m
    A = np.column_stack([np.ones_like(u), z])
    d0, _, m0 = fit(A)
    d1, b, _ = fit(np.column_stack([A, np.cos(K0 * u), np.sin(K0 * u)]))
    return d0 - d1, np.hypot(b[:, 2], b[:, 3]), np.arctan2(-b[:, 3], b[:, 2]), m0


def smooth(Y):
    t = np.arange(-24, 25)
    w = np.exp(-t ** 2 / 72.)
    w /= w.sum()
    p = np.pad(Y, ((0, 0), (24, 24)), mode="edge")
    return np.maximum(sum(w[i] * p[:, i:i + Y.shape[1]] for i in range(49)), 1e-12)


def kurucz(path):
    x = set()
    for line in open(path, encoding="latin-1"):
        if line[18:24].strip() == "26.01":
            a, b = float(line[24:36]), float(line[52:64])
            if min(a, b) >= 0 and 5721.4978 <= abs(a - b) <= 49990.73:
                x.add(abs(a - b))
    return np.array(sorted(x))


def nist():
    x = []
    for r in csv.DictReader(open(HERE.parents[1] / "data" / "Fe_lines.csv", newline="")):
        r = {k.strip(): v for k, v in r.items() if k}
        if r["sp_num"].strip('="') == "2":
            s = "".join(c for c in r["wn(cm-1)"] if c.isdigit() or c == ".")
            if s:
                x.append(float(s))
    return np.sort(x)


def clumps(job):
    x, s, L, seed, n = job
    l = np.log(x)
    m = math.ceil((l[-1] - l[0]) / V.CELL - 1e-9)
    R, lo = m * V.CELL, (l[0] + l[-1] - m * V.CELL) / 2
    y = np.histogram(np.clip(l, lo, lo + R), 4 * m, (lo, lo + R))[0][None].astype(float)
    u = lo + (np.arange(4 * m) + .5) * R / (4 * m)
    D, _, _, mu = fixed(y, u, smooth(y))
    if not n:
        return float(D[0])
    c = 60 * m
    e = np.exp(np.interp(lo + (np.arange(c) + .5) * R / c, u, np.log(mu[0])))
    e *= mu[0].sum() / e.sum()
    g, q, hit = np.random.default_rng(seed), math.exp(-R / c / L), 0
    for _ in range(n // 500):
        w = g.standard_normal((500, c))
        w[:, 1:] *= math.sqrt(1 - q * q)
        for i in range(1, c):
            w[:, i] += q * w[:, i - 1]
        r = e * np.exp(s * w - s * s / 2)
        Y = g.poisson(r.reshape(500, 4 * m, -1).sum(2)).astype(float)
        hit += int((fixed(Y, u, smooth(Y))[0] >= D[0]).sum())
    return hit


def frozen(x, n=20000):
    """author's test: 160 bins from the first to the last line, independent lines"""
    l = np.log(x)
    y, e = np.histogram(l, 160)
    y, u = y[None].astype(float), (e[1:] + e[:-1]) / 2
    D, A, f, mu = fixed(y, u, smooth(y))
    g, hit = np.random.default_rng(5), 0
    for _ in range(n // 2000):
        Y = g.poisson(mu, (2000, 160)).astype(float)
        hit += int((fixed(Y, u, smooth(Y))[0] >= D[0]).sum())
    return dict(lines=len(x), statistic=float(D[0]), amplitude=float(A[0]), phase=float(f[0]), exceedances=hit, draws=n, p=(hit + 1) / (n + 1))


def curve_of(x):
    return V.curve(x)


def ions(ex):
    import cr_controls as B  # sets the search paths
    import cc_blind as C
    import pc_blind as P
    import pc_levels as L
    lists = {}
    for raw, names in ((B.CR.parent / "physical_closure" / "levels" / "raw", [r["spectrum"] for r in csv.DictReader(open(B.CR.parent / "physical_closure" / "levels" / "blind.csv")) if r["calculated levels too"] == "False"]), (C.RAW, [r["spectrum"] for r in csv.DictReader(open(C.BL / "blind.csv"))])):
        P.RAW = raw
        for n in names:
            x, g, _ = L.observed(P.levels(n, True))
            lists[n] = x[L.visible(x, g)]
    pred = {}
    for f in (B.CR.parent / "physical_closure" / "levels" / "predictions.npz", C.PRED):
        z = np.load(f, allow_pickle=True)
        pred |= {a.split("~")[0]: z[a].astype(float) for a in z.files if a.endswith("~lines mixed")}
    first = {r["spectrum"]: r for r in csv.DictReader(open(HERE / "controls_ions.csv"))}
    N = [n for n in lists if n in first]
    S = list(ex.map(curve_of, [lists[n] for n in N]))
    e = np.array([int(first[n]["electrons"]) for n in N])
    M, H = np.zeros((len(N),) * 2), np.zeros((len(N),) * 2)
    for i, (d, R, k) in enumerate(S):
        ok = V.K >= max(V.K[0], 6 * np.pi / R) - 1e-9
        for j, n in enumerate(N):
            q = pred[n]
            M[i, j] = V.like(np.where(ok, q, np.nan), d)
            H[i, j] = abs(math.log(V.K[np.nanargmax(np.where(ok, q, np.nan))] / k)) < .03
    g, out = np.random.default_rng(777), dict(ions=len(N), same_k=float(np.mean([abs(s[2] - float(first[n]["k"])) < .01 for s, n in zip(S, N)])))
    U = np.unique(e)
    rows = {u: np.flatnonzero(e == u) for u in U}
    for name, X in (("curve", M), ("k within 3%", H)):
        tot = np.zeros(500000)
        for u in U:
            t = np.array([sum(np.nan_to_num(X[i, rows[w][min(a, len(rows[w]) - 1)]]) for a, i in enumerate(rows[u])) for w in U if w != u])
            tot += t[g.integers(0, len(t), 500000)]
        own = np.nansum(np.diag(X))
        r = int((tot >= own - 1e-12).sum())
        out[name] = dict(value=own / len(N), chance=tot.mean() / len(N), exceedances=r, draws=500000, p=(r + 1) / 500001)
    return out


def table():
    R = [r for r in csv.DictReader(open(HERE / "results.csv")) if r["null_adequate"] == "True"]
    p = [float(r["p_search"]) for r in R]
    worst = 0.
    for r, a in zip(R, p):
        h = min(1., max(b * sum(c >= b for c in p) for b in p if b <= a))
        worst = max(worst, abs(h / float(r["p_global"]) - 1))
        if float(r["p_local"]) < .5:
            worst = max(worst, 0. if abs(.5 * math.erfc(float(r["sigma_local"]) / 2 ** .5) / float(r["p_local"]) - 1) < .05 else 9.)
    return dict(statements=len(R), largest_relative_difference=worst)


def hashes():
    J = json.loads((HERE / "rule.json").read_text())
    F = J.get("sha256") or J.get("files")
    bad = [f for f, h in F.items() if hashlib.sha256((HERE / f).read_bytes()).hexdigest() != h]
    log = lambda f: subprocess.run(["git", "log", "--follow", "--diff-filter=A", "--format=%H %cI", "--", str(HERE / f)], capture_output=True, text=True, cwd=HERE).stdout.split("\n")[-2:-1] or [""]
    changed = subprocess.run(["git", "log", "--format=%H", "--", str(HERE / "predictions.npz")], capture_output=True, text=True, cwd=HERE).stdout.split()
    return dict(files=len(F), changed=bad, predictions_added=log("predictions.npz")[0], constants_added=log("constants.csv")[0], commits_touching_predictions=len(changed))


def main():
    x, n = kurucz(sys.argv[1]), nist()
    far = np.array([np.abs(n - a).min() > .1 for a in x])
    first = json.loads((HERE / "results" / "kurucz_clumped.json").read_text())
    out = {"author's test": frozen(x)}
    with ProcessPoolExecutor(3) as ex:
        for q, z in (("K2 all lines", x), ("K3 lines that NIST does not list", x[far])):
            f = first[q]
            job = lambda i, m: (z, f["clump_strength"], f["clump_range"], i, m)
            r = sum(ex.map(clumps, [job(i, 1000) for i in range(20)]))
            out[q] = dict(lines=len(z), statistic=clumps(job(0, 0)), exceedances=r, draws=20000, p=(r + 1) / 20001, first_p=f["p"], first_statistic=f["statistic"])
        out["88 ions"] = ions(ex)
    out["corrections"], out["frozen files"] = table(), hashes()
    (HERE / "results" / "verify_rest.json").write_text(json.dumps(out, indent=1, default=float) + "\n")
    print(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main()
