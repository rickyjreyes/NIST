"""After the fact, on the ions of the blind test: python pc_after.py [workers] -> results/after.json, levels/after.csv. None of this was predicted.

1. Is the predicted k one of the four highest peaks?
2. Which part of the theory matters? The same prediction without spin-orbit coupling, and with every group collapsed to its mean energy."""
import json
import sys
from concurrent.futures import ProcessPoolExecutor

import pc_blind as B
import pc_levels as V
from pc_closure import exchange
from pc_lists import PC, np, pd
from pc_measure import KG

DRAWS = 5000


def peaks(c, R, n=4):
    """k of the n highest peaks, at least 2 pi / R apart"""
    c, out = np.nan_to_num(np.asarray(c, float), nan=-1), []
    for i in np.argsort(-c, kind="stable"):
        if c[i] <= 0 or len(out) == n:
            break
        if (i in (0, len(c) - 1) or c[i] >= max(c[i - 1], c[i + 1])) and all(abs(KG[i] - k) >= 2 * np.pi / R for k in out):
            out.append(float(KG[i]))
    return out + [np.nan] * (n - len(out))


def variant(L, name, kind):
    import terms
    keep = terms.Parity
    if kind == "without spin-orbit":
        terms.Parity = lambda atoms, confs, sh: keep(atoms, confs, sh, zeta_scale=0.)
    try:
        T = V.theory_levels(name, L)
    finally:
        terms.Parity = keep
    if kind == "groups collapsed":
        T["e"] = T.groupby("conf").e.transform("mean")
    x, g, _ = V.observed(T)
    ok = V.visible(x, g)
    if kind == "groups collapsed":  # one line per group would be too few: keep the number of lines, take away the width
        x = x * np.exp(np.random.default_rng(1).normal(0, 1e-6, len(x)))
    return V.scan(x[ok])


def one(name):
    x, g, _ = V.observed(B.levels(name, True))
    S = V.scan(x[V.visible(x, g)])
    L = B.levels(name)
    out = dict(spectrum=name, k=S.k, peaks=peaks(S.curve(), S.R))
    a = S.curve()
    for kind in ("complete", "without spin-orbit", "groups collapsed"):
        q = variant(L, name, kind)
        if q is None:
            out[kind] = (np.nan, np.nan)
            continue
        b = q.curve()
        ok = np.isfinite(a) & np.isfinite(b)
        out[kind] = (q.k, float(np.corrcoef(a[ok], b[ok])[0, 1]))
    return out


def main(workers=4):
    T = pd.read_csv(PC / "levels" / "blind.csv")
    T = T[T["calculated levels too"].astype(str) == "False"].reset_index(drop=True)
    with ProcessPoolExecutor(workers) as ex:
        R = pd.DataFrame(list(ex.map(one, T.spectrum)))
    assert np.allclose(R.k, T.k, rtol=1e-4)
    P = exchange(T.electrons.to_numpy(), T.charge.to_numpy(), np.random.default_rng(16), DRAWS)
    S, out = np.array(R.peaks.tolist()), {}
    for rule, c in (("one ratio, one integer", "k, pairs mixed"), ("all groups", "k, groups mixed"), ("all calculated lines", "k, lines mixed")):
        p = T[c].to_numpy(float)
        with np.errstate(invalid="ignore"):
            H = (np.abs(np.log(p[None, :, None] / S[:, None])) < .03).any(2)
        z, at = np.array([H[np.arange(len(T)), q].mean() for q in P]), np.arange(len(T))
        out[f"one of the four highest peaks; {rule}"] = dict(value=float(H[at, at].mean()), chance=float(z.mean()), p=float((np.sum(z >= H[at, at].mean() - 1e-12) + 1) / (DRAWS + 1)))
    for kind in ("complete", "without spin-orbit", "groups collapsed"):
        T[f"k, {kind}"], T[f"match, {kind}"] = [q[0] for q in R[kind]], [q[1] for q in R[kind]]
        out[kind] = {"k within 3%": float((np.abs(np.log(T[f"k, {kind}"] / T.k)) < .03).mean()), "curve": float(T[f"match, {kind}"].mean())}
    for i in range(4):
        T[f"peak {i + 1}"] = S[:, i]
    T[["spectrum", "k"] + [c for c in T if c.startswith("peak ") or any(c.endswith(v) for v in ("complete", "spin-orbit", "collapsed"))]].to_csv(PC / "levels" / "after.csv", index=False, float_format="%.5g")
    (PC / "results" / "after.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 4)
