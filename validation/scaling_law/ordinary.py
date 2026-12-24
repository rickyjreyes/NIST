"""Is the observed peak what conventional atomic theory gives? python ordinary.py [workers]. Writes ordinary/<spectrum>.npz, ordinary.csv.

200 theoretical versions of every list: configuration energies moved by the known error of the theory (errors.json), line strengths multiplied by a
lognormal factor (sd 1), then the strongest lines of every array, as many as the list has. No wave is put in and no line position is used.
p_height: share of the versions whose highest peak per line is at least as high as the observed one.
"""
import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import json
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

from observed_theory import trimmed
from model import FS, SL, TH, ion, select
import fs_engine as F

OUT, T = SL / "ordinary", 200


def spread(charge):
    """sd of one configuration energy in 1/cm, from the 68% error of array energies in this charge class."""
    E = {r["charge"]: r["error_eV_68"] for r in json.loads((SL / "errors.json").read_text())}
    c = "9+" if charge > 8 else "6-8" if charge > 5 else "4-5" if charge > 3 else str(charge)
    return E[c] * 8065.544 / np.sqrt(2)


def versions(name, d, Z, N, counts=True, total=None, trials=T, key=30):
    """Curves [trials, K] of theoretical versions on the window of the central one."""
    g, sd = F.gen(name, key), spread(Z - N)
    conf = sorted({c for a in d["arrays"] for c in str(a).split(">")})
    pair = np.array([[conf.index(c) for c in str(a).split(">")] for a in d["arrays"]])
    a = d["array"].astype(int)
    x0 = trimmed(d["x"][select(d, counts, total)])
    if np.log(x0[-1] / x0[0]) < .3:
        return None
    S = F.Spectrum(name, x0)
    Y, sign, n = np.zeros((trials, S.n)), np.where(d["reverse"], -1.0, 1.0), np.zeros(trials)
    for t in range(trials):
        s = g.normal(0, sd, len(conf))
        x = np.abs(sign * d["x"] + s[pair[a, 1]] - s[pair[a, 0]])
        q = dict(d, gA=d["gA"] * np.exp(g.standard_normal(len(x))))
        l = np.log(np.maximum(x[select(q, counts, total)], 1e-9))
        l = l[(l > S.lo) & (l < S.lo + S.R)]
        Y[t], n[t] = np.histogram(l, S.n, (S.lo, S.lo + S.R))[0], len(l)
    return S, S.curve(F.MAIN, Y), n


def one(name):
    f = OUT / f"{name}.npz"
    if not f.exists():
        d = dict(np.load(TH / f"{name}.npz"))
        r = versions(name, d, *ion(name)) if float(d["share"]) * float(d["covered"]) >= .5 else None
        if r is None:
            return None
        S, C, n = r
        C = np.where(np.isfinite(C), C, 0)
        np.savez_compressed(f, K0=S.K[0], best=S.K[C.argmax(1)].astype(np.float32), height=(C.max(1) / n).astype(np.float32), score=(C / C.max(1, keepdims=True)).mean(0).astype(np.float32), central=S.k)
    return name


def main(workers):
    OUT.mkdir(exist_ok=True)
    R = pd.read_csv(FS / "ranking.csv").set_index("spectrum")
    names = [p.stem for p in TH.glob("*.npz") if R.lines.get(p.stem, 0) >= 200]
    with ProcessPoolExecutor(workers) as ex:
        done = [n for n in ex.map(one, names) if n]
    rows = []
    for n in done:
        z, r = np.load(OUT / f"{n}.npz"), R.loc[n]
        h = r.peak / r.lines
        rows.append(dict(spectrum=n, k=r.k, k_theory=float(z["central"]), height=h, height_theory=float(np.median(z["height"])), p_height=float((np.sum(z["height"] >= h) + 1) / (len(z["height"]) + 1)),
                         within_3pct=float(np.mean(np.abs(np.log(z["best"] / r.k)) < .03)), within_10pct=float(np.mean(np.abs(np.log(z["best"] / r.k)) < .1)), p_cox=r.p_cox, p_cox_holm=r.p_cox_holm, verdict=r.verdict))
    Q = pd.DataFrame(rows).sort_values("p_cox")
    Q.to_csv(SL / "ordinary.csv", index=False, float_format="%.5g")
    print(Q.head(16).round(4).to_string())
    print("p_height below .05:", (Q.p_height < .05).mean(), "below .01:", (Q.p_height < .01).mean(), "above .95:", (Q.p_height > .95).mean(), "n", len(Q))


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 2)
