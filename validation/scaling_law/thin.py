"""Survey lists thinned to the size of the new ones: python thin.py [workers]. Writes thinned.npz, thinned.json.

The new lists have 60 to 199 lines, the survey lists 200 to 10,000. The highest peak of a short list is noisier, so the background
distribution p0 of k and the weights b of the laws must come from short lists. Every survey list is thinned at random 4 times to a line
count drawn from those of the new lists, and scanned like a real one. Only the counts of the new lists are used.
thinned.json is the rehearsal: match, gain and coverage of the sets on these short lists, element by element left out.
"""
import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import json
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

from observed_theory import full, trimmed
from transfer import unseen
from model import SL
import fs_engine as F
from agreement import matrix, test
from candidates import BETA, KG, Curves, Data, from_match, table
from fs_data import lines as nist

COPIES, SUB = 4, 6
CLASSES = {"0-1": (0, 1), "2+": (2, 99)}


def one(name):
    x, g, n = nist(name)[0]["wavenumber_cm"].to_numpy(), F.gen(name, 60), np.array(sorted(unseen().values()))
    out = []
    for _ in range(COPIES):
        y = trimmed(g.choice(x, int(g.choice(n)), replace=False))
        if np.log(y[-1] / y[0]) < .3:  # would not be used in the test either
            out.append((np.nan, np.nan, len(y), np.full(len(KG[::SUB]), np.nan)))
            continue
        S = F.Spectrum(name, y)
        out.append((S.k, S.R, S.N, full(S)[::SUB]))
    return [np.array(v) for v in zip(*out)]


def short():
    """The survey as short lists: a table with up to COPIES rows per spectrum (`row` = row of the survey table), k of every row, the survey table."""
    T, z = table(), np.load(SL / "thinned.npz")
    assert list(z["spectrum"]) == list(T.spectrum)
    Q = pd.concat([T.assign(row=np.arange(len(T)), length=z["length"][:, i], short_k=z["k"][:, i]) for i in range(COPIES)], ignore_index=True)
    Q = Q[np.isfinite(Q.short_k)].reset_index(drop=True)
    return Q, Q.short_k.to_numpy(), T


def weights(S, fold="row"):
    """b for each charge class, from the short lists; S = one score curve per survey spectrum (or per short list)."""
    Q, k, _ = short()
    D = Data(Q, k, Q[fold].to_numpy())
    L = Curves(S if len(S) == len(Q) else S[Q.row])
    G, on, c = L.gains(D), L.S.max(1) > 0, Q.charge.to_numpy()
    return {n: float(BETA[G[:, on & (c >= lo) & (c <= hi)].sum(1).argmax()]) for n, (lo, hi) in CLASSES.items()}, G, D, L


def rehearse(S, g):
    """The endpoints of the frozen test on the short lists, every element predicted from the others."""
    from prospective import region
    Q, k, T = short()
    on = S.max(1) > 0
    z = np.load(SL / "thinned.npz")
    M = []
    for i in range(COPIES):
        m = on & np.isfinite(z["k"][:, i])
        M.append(test(matrix(z["curve"][m, i], np.where(S[m] > 0, S[m], np.nan)[:, ::SUB], 1), g, 5000))
    b, G, D, L = weights(S, "Z")
    c, own = Q.charge.to_numpy(), on[Q.row]
    gain, bb = np.zeros(len(Q)), np.zeros(len(Q))
    for lo, hi in CLASSES.values():
        m = own & (c >= lo) & (c <= hi)
        for v in np.unique(D.fold[m]):
            f = m & (D.fold == v)
            i = G[:, m & (D.fold != v)].sum(1).argmax()
            gain[f], bb[f] = G[i, f], BETA[i]
    hit = {.68: [], .90: []}
    for i in np.flatnonzero(own):
        p = D.P0[i] * np.exp(bb[i] * L.S[i, ::4])
        p /= p.sum()
        for w in hit:
            hit[w].append(any(u <= k[i] <= v for u, v in region(p, w)[0]))
    return dict(spectra=int(on.sum()), match=float(np.mean([m["mean"] for m in M])), shuffled=float(np.mean([m["shuffled"] for m in M])), z=float(np.mean([m["z"] for m in M])),
                gain_per_list=float(gain[own].mean()), gain_by_class={n: float(gain[own & (c >= lo) & (c <= hi)].mean()) for n, (lo, hi) in CLASSES.items()}, b_by_charge=b,
                inside_68=float(np.mean(hit[.68])), inside_90=float(np.mean(hit[.90])))


def transferred(T, how):
    """Score curves of transfer.py for the survey spectra ("neighbour" or "rule")."""
    from transfer_test import DIR, curve
    S = np.zeros((len(T), len(KG)))
    for i, n in enumerate(T.spectrum):
        f = DIR / f"{n}{'~rule' if how == 'rule' else ''}.npz"
        if f.exists():
            z = np.load(f)
            if (str(z["source"]) == "rule") == (how == "rule") and not (how == "rule" and int(z["available"]) < int(z["lines"])):
                q = curve(z["x"])
                if q:
                    c = np.nan_to_num(q[0].astype(float))
                    S[i] = c / c.max()
    return S


if __name__ == "__main__":
    T, g = table(), np.random.default_rng(20261224)
    if not (SL / "thinned.npz").exists():
        with ProcessPoolExecutor(int(sys.argv[1]) if len(sys.argv) > 1 else 2) as ex:
            r = list(ex.map(one, T.spectrum, chunksize=4))
        k, R, N, c = (np.array([q[i] for q in r]) for i in range(4))
        np.savez_compressed(SL / "thinned.npz", spectrum=T.spectrum.to_numpy(str), k=k, length=R, lines=N, curve=c.astype(np.float16))
    Q, k, _ = short()
    d = np.abs(np.log(k / Q.k.to_numpy()))
    out = dict(copies=COPIES, lists=len(Q), k_like_full_list={f"within_{p}pct": float((d < p / 100).mean()) for p in (3, 10)})
    for name, S in (("neighbour", transferred(T, "neighbour")), ("rule", transferred(T, "rule")), ("names", from_match(T, "labels"))):
        out[name] = rehearse(S, g)
        print(name, {a: (round(v, 3) if isinstance(v, float) else v) for a, v in out[name].items()}, flush=True)
    print(out["k_like_full_list"])
    (SL / "thinned.json").write_text(json.dumps(out, indent=1) + "\n")
