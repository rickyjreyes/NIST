"""Is the observed peak what conventional atomic theory gives? python ordinary.py [workers]. Writes ordinary/<spectrum>.npz, ordinary.csv.
python ordinary.py deep [workers]: 20,000 versions for every spectrum with p_height below .03. Writes ordinary_deep.csv.
python ordinary.py excess: for the spectra that stay above theory, is it the position of the arrays or their shape? Writes ordinary_excess.csv.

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

from atom import shells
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


def deep_one(job):
    name, h, chunk = job
    S, C, n = versions(name, dict(np.load(TH / f"{name}.npz")), *ion(name), trials=2000, key=100 + chunk)
    return name, int(np.sum(np.where(np.isfinite(C), C, 0).max(1) / n >= h))


def deep(workers, chunks=10):
    Q = pd.read_csv(SL / "ordinary.csv").set_index("spectrum")
    names = list(Q.index[Q.p_height < .03])
    hits = dict.fromkeys(names, 0)
    with ProcessPoolExecutor(workers) as ex:
        for n, c in ex.map(deep_one, [(n, Q.height[n], i) for i in range(chunks) for n in names]):
            hits[n] += c
    D = pd.DataFrame([dict(spectrum=n, k=Q.k[n], k_theory=Q.k_theory[n], versions=2000 * chunks, higher=h, p_height=(h + 1) / (2000 * chunks + 1)) for n, h in hits.items()]).sort_values("p_height")
    p = D.p_height.to_numpy() * (len(Q) - np.arange(len(D)))  # Holm over all spectra that were tested
    D["p_holm"] = np.minimum(np.maximum.accumulate(p), 1)
    D.to_csv(SL / "ordinary_deep.csv", index=False, float_format="%.5g")
    print(D.to_string())


def excess(trials=2000):
    """Theory with the measured array means, and theory with the measured array shapes, against the observed height."""
    from fs_data import lines as nist
    from model import bare, complete, text
    D, rows = pd.read_csv(SL / "ordinary_deep.csv"), []
    for name in D.spectrum[D.p_holm < .05]:
        (Z, N), d, L = ion(name), dict(np.load(TH / f"{name}.npz")), nist(name)[0]
        l = np.log(L["wavenumber_cm"].to_numpy())
        full = {c: text(complete(c, N)) if c and complete(c, N) else None for c in {*L["conf_i"].map(bare), *L["conf_k"].map(bare)}}
        tag = np.array([f"{full[a]}>{full[b]}" for a, b in zip(L["conf_i"].map(bare), L["conf_k"].map(bare))])
        i, g = select(d), F.gen(name, 60)
        t, a = np.log(d["x"][i]), d["array"][i].astype(int)
        names = {j: str(d["arrays"][j]) for j in np.unique(a)}
        both = [j for j in names if (tag == names[j]).any()]
        height = lambda v: (lambda S: S.obs / S.N)(F.Spectrum(name, np.exp(np.sort(v))))
        theo = {j: t[a == j] for j in both}
        meas = {j: l[tag == names[j]] for j in both}
        out = dict(spectrum=name, arrays=len(both), lines=len(l), lines_in_arrays=sum(map(len, meas.values())), observed=height(l), observed_arrays_only=height(np.concatenate(list(meas.values()))), theory=height(np.concatenate(list(theo.values()))),
                   measured_means=height(np.concatenate([theo[j] - theo[j].mean() + meas[j].mean() for j in both])), measured_shapes=height(np.concatenate([meas[j] - meas[j].mean() + theo[j].mean() for j in both])),
                   one_line_per_array=height(np.concatenate([np.full(len(meas[j]), meas[j].mean()) for j in both])))
        # versions with the measured shapes, with the measured means, pure theory with series kept together, and pure theory with the error it really has in this spectrum
        conf = sorted({c for j in both for c in names[j].split(">")})
        sd, S = spread(Z - N), F.Spectrum(name, np.exp(l))
        # members of a Rydberg series (same core, same l) move together, by an energy that falls as 1/n^3
        key, scale = {}, {}
        for c in {c for a_ in d["arrays"] for c in str(a_).split(">")}:
            q = shells(c)
            n_, l_, w_ = q[-1]
            key[c] = (tuple(q[:-1]), l_) if w_ == 1 else c
            scale[c] = n_
        low = {k: min(scale[c] for c in key if key[c] == k) for k in set(key.values())}
        scale = {c: (low[key[c]] / scale[c]) ** 3 for c in key}
        sign, order = np.where(d["reverse"], -1.0, 1.0), sorted(low, key=str)
        pair = [str(a_).split(">") for a_ in d["arrays"]]
        own = float(np.quantile(np.abs([np.exp(meas[j]).mean() - np.exp(theo[j]).mean() for j in both]), .68)) / np.sqrt(2)
        out |= dict(error_eV_class=sd * np.sqrt(2) / 8065.544, error_eV_own=own * np.sqrt(2) / 8065.544)
        for how in ("shapes", "means", "series", "own_error"):
            Y, n = np.zeros((trials, S.n)), np.zeros(trials)
            for q in range(trials):
                if how == "shapes":
                    s = dict(zip(conf, g.normal(0, sd, len(conf))))
                    v = np.concatenate([np.log(np.maximum(np.abs(np.exp(meas[j] - meas[j].mean() + theo[j].mean()) + s[names[j].split(">")[1]] - s[names[j].split(">")[0]]), 1e-9)) for j in both])
                elif how in ("series", "own_error"):
                    if how == "series":
                        m = dict(zip(order, g.normal(0, sd, len(order))))
                        move = np.array([m[key[b_]] * scale[b_] - m[key[a_]] * scale[a_] for a_, b_ in pair])
                    else:
                        m = {c: e for c, e in zip(sorted(key), g.normal(0, own, len(key)))}
                        move = np.array([m[b_] - m[a_] for a_, b_ in pair])
                    w = dict(d, x=np.maximum(np.abs(sign * d["x"] + move[d["array"].astype(int)]), 1e-9), gA=d["gA"] * np.exp(g.standard_normal(len(d["x"]))))
                    v = np.log(w["x"][select(w)])
                else:  # measured means, theoretical shapes with uncertain strengths
                    w = dict(d, gA=d["gA"] * np.exp(g.standard_normal(len(d["x"]))))
                    k = select(w)
                    x, b = np.log(w["x"][k]), w["array"][k].astype(int)
                    v = np.concatenate([x[b == j] - x[b == j].mean() + meas[j].mean() for j in both])
                v = v[(v > S.lo) & (v < S.lo + S.R)]
                Y[q], n[q] = np.histogram(v, S.n, (S.lo, S.lo + S.R))[0], len(v)
            C = S.curve(F.MAIN, Y)
            h = np.where(np.isfinite(C), C, 0).max(1) / n
            for tag, o in (("", S.obs / S.N), ("_covered_lines", out["observed_arrays_only"])):  # the theory lacks states with l above 4 or very high n, and forbidden lines
                out[{"series": "p_series_together", "own_error": "p_own_error"}.get(how, f"p_measured_{how}") + tag] = float((np.sum(h >= o) + 1) / (trials + 1))
        rows.append(out)
    X = pd.DataFrame(rows)
    X.to_csv(SL / "ordinary_excess.csv", index=False, float_format="%.5g")
    print(X.round(4).T.to_string())


if __name__ == "__main__":
    if sys.argv[1:2] == ["excess"]:
        excess()
    elif sys.argv[1:2] == ["deep"]:
        deep(int(sys.argv[2]) if len(sys.argv) > 2 else 2)
    else:
        main(int(sys.argv[1]) if len(sys.argv) > 1 else 2)
