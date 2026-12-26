"""The five frozen predictions of PROTOCOL.md section 7: python fs_prospective.py. Written before any of the 161 unseen lists was downloaded.

Writes prospective.json. Clusters are isoelectronic sequences: ions with the same number of electrons share level structure and are not independent.
"""
import json

import numpy as np
import pandas as pd
from scipy.stats import norm, rankdata

from fs_data import ionization
from fs_engine import FS, K_STAR
from hp_engine import names

FLIPS = 100_000
g = np.random.default_rng(20261225)
z_of = lambda p: norm.isf(np.clip(np.asarray(p, float), 1e-9, 1 - 1e-9))


def flip(d, cluster):
    """One-sided sign-flip test of mean > 0 on cluster means."""
    m = pd.Series(np.asarray(d, float)).groupby(np.asarray(cluster)).mean().to_numpy()
    o, r = m.mean(), 0
    for _ in range(FLIPS // 10000):
        r += int((g.choice([-1.0, 1.0], (10000, len(m))) @ m / len(m) >= o - 1e-12).sum())
    return dict(mean=float(o), clusters=len(m), spectra=len(d), p=(r + 1) / (FLIPS + 1))


def partial(a, b, c, n=20000):
    """Rank correlation of a and b with c removed; permutation p, one-sided."""
    r = [rankdata(v) for v in (a, b, c)]
    res = lambda u: (lambda v: v - v.mean())(u - np.polyval(np.polyfit(r[2], u, 1), r[2]))
    x, y = res(r[0]), res(r[1])
    q = np.sqrt((x @ x) * (y @ y))
    s = np.array([x @ g.permutation(y) for _ in range(n)]) / q
    return float(x @ y / q), float((np.sum(s >= x @ y / q) + 1) / (n + 1))


def load():
    info, seen, T = ionization(), set(names()), []
    for f in sorted((FS / "results").glob("*.json")):
        d = json.loads(f.read_text())
        d |= dict(charge=info[f.stem]["charge"], electrons=info[f.stem]["Z"] - info[f.stem]["charge"], Z=info[f.stem]["Z"], unseen=f.stem not in seen)
        t = FS / "twins" / f.name
        d["tw"] = json.loads(t.read_text()) if t.exists() else None
        T.append(d)
    return T


def pc(d, key="scan"):
    q = d["nulls"]["cox"]
    return (q[key] + q["invalid"] + 1) / (q["trials"] + 1)


def main():
    T = load()
    U = [d for d in T if d["unseen"] and d["lines"] >= 200]
    out = dict(unseen=len(U))

    # P1 one universal frequency, k* = 4 pi / ln(3/2)
    V = [d for d in U if d["k_min"] <= K_STAR]
    dz = [z_of(pc(d, "star")) - np.mean(z_of([w["p_star"] for w in d["tw"]["twins"]])) for d in V]
    P1 = flip(dz, [d["electrons"] for d in V])
    ks, J = np.arange(10, 70.1, .5), []
    for d in V:
        c = np.load(FS / "curves" / f"{d['spectrum']}.npz")
        J.append(np.where(ks >= d["k_min"], z_of(np.interp(ks, c["k_coarse"], c["p_cox"])), np.nan))
    m = pd.DataFrame(J).groupby(np.array([d["electrons"] for d in V])).mean().mean().to_numpy()
    star = float(np.interp(K_STAR, ks, m))
    P1 |= dict(joint_score_at_k_star=star, share_of_other_frequencies_below=float((m[np.abs(ks - K_STAR) > 1.5] < star).mean()), best_joint_frequency=float(ks[m.argmax()]))
    P1["passes"] = bool(P1["p"] < .01 and P1["share_of_other_frequencies_below"] >= .95)
    out["P1_universal_frequency"] = P1

    # P2 each atom keeps its own note beyond 50,000 per cm
    W = [d for d in T if d["beyond"]]
    P2 = flip([z_of(d["beyond"]["p"]) - np.mean(z_of(d["tw"]["beyond"])) for d in W], [d["electrons"] for d in W])
    P2 |= dict(passes=bool(P2["p"] < .01), below_05=int(sum(d["beyond"]["p"] < .05 for d in W)))
    out["P2_own_note_continues"] = P2

    # P3 unseen spectra have higher peaks than clumping gives
    P3 = flip([z_of(pc(d)) - np.mean(z_of([w["p_scan"] for w in d["tw"]["twins"]])) for d in U], [d["electrons"] for d in U])
    P3 |= dict(passes=bool(P3["p"] < .01), below_05=int(sum(pc(d) < .05 for d in U)), below_01=int(sum(pc(d) < .01 for d in U)))
    out["P3_more_than_clumping"] = P3

    # P4 isoelectronic ions share their frequency curve (scaling of energies with nuclear charge only shifts ln x)
    I = [d for d in T if d["charge"] >= 3 and d["lines"] >= 200]
    ks = np.arange(20, 78.1, .25)
    X = []
    for d in I:
        c = np.load(FS / "curves" / f"{d['spectrum']}.npz")
        X.append(np.interp(ks, c["k"], np.log1p(np.maximum(c["d160"], 0))))
    C, e, u = np.corrcoef(X), np.array([d["electrons"] for d in I]), np.array([d["unseen"] for d in I])
    a, b = np.triu_indices(len(I), 1)
    w = u[a] | u[b]
    a, b = a[w], b[w]
    stat = lambda v: C[a, b][v[a] == v[b]].mean()
    o, z = stat(e), np.array([stat(g.permutation(e)) for _ in range(10000)])
    p = float((np.sum(z >= o) + 1) / 10001)
    out["P4_isoelectronic_curves"] = dict(spectra=len(I), pairs=int((e[a] == e[b]).sum()), mean_correlation=float(o), shuffled=float(z.mean()), p=p, passes=bool(p < .01))

    # P5 amplitude from random interference of transition arrays, no fitted constant
    Q = [d for d in U if d["amplitude_interference"]]
    A, S, N = (np.array([d[k] for d in Q]) for k in ("amplitude", "amplitude_interference", "lines"))
    rho, p = partial(A, S, N)
    r = float(np.median(A / S))
    out["P5_interference_amplitude"] = dict(spectra=len(Q), partial_rank_correlation=rho, p=p, median_ratio=r, scatter_ln=float(np.std(np.log(A / S))), passes=bool(p < .01 and rho > 0 and .8 <= r <= 1.25))
    H = [(d["coherence"][0]["agreement"], d["amplitude_interference"], d["lines"]) for d in Q if d["coherence"]]
    rho, p = partial(*np.array(H).T)
    out["P5b_which_spectra_are_coherent"] = dict(spectra=len(H), partial_rank_correlation=rho, p=p, passes=bool(p < .01 and rho > 0))
    (FS / "prospective.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
