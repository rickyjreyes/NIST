"""Exponent, sequences, and progression against single interval (PROTOCOL.md, A6 and A7): python pc_inputs.py [workers]. Writes results/inputs.json, regular.csv."""
import json
import sys
from concurrent.futures import ProcessPoolExecutor

from pc_closure import moments, scans
from pc_groups import CLASSES, charge_class, conf
from pc_lists import PC, np, pd
from pc_measure import KG, QBG, kmin

DRAWS, TOP, STEP = 1000, 25, 4
SAME = .004  # centres closer than this in ln E are one group


def stretch(T, col, reps=500):
    """Slope of measured on calculated ln(E_b/E_a) through the origin; every ion counts once; interval from resampled isoelectronic sequences"""
    out = {}
    ok = np.isfinite(T.ln_measured) & np.isfinite(T[col]) & (T.found >= 2)
    T = T[ok]
    k = np.array([charge_class(q) for q in T.charge])
    g = np.random.default_rng(1)
    for c in range(len(CLASSES)):
        R = []
        for (s, e), d in T[k == c].groupby(["spectrum", "electrons"]):
            if len(d) < 2:
                continue
            i, j = np.triu_indices(len(d), 1)
            a, b = d[col].to_numpy(), d.ln_measured.to_numpy()
            x, y = a[i] - a[j], b[i] - b[j]
            m = np.abs(x) > .05
            if m.any():
                n = (x[m] ** 2).sum()
                R.append((e, (x[m] * y[m]).sum() / n, float(np.median(np.abs(y[m] - x[m])))))
        R = pd.DataFrame(R, columns=["e", "slope", "error"])
        U = R.groupby("e").slope.apply(np.array)
        z = [np.median(np.concatenate([U.iloc[i] for i in g.integers(0, len(U), len(U))])) for _ in range(reps)]
        out[f"{CLASSES[c]}+"] = dict(ions=len(R), slope=float(R.slope.median()), low=float(np.quantile(z, .025)), high=float(np.quantile(z, .975)), median_error_of_ln_q=float(R.error.median()))
    return out


def sequence_exponents(T):
    """p of E ~ (charge + 1)^p for every group followed through at least four ions of a sequence"""
    T = T[np.isfinite(T.ln_measured) & (T.found >= 2)]
    R = []
    for (n, a), d in T.groupby(["electrons", "array"]):
        if d.Z.nunique() < 4:
            continue
        x = np.log(d.charge.to_numpy(float) + 1)
        if np.ptp(x) < .4:
            continue
        p, c = np.polyfit(x, d.ln_measured, 1)
        lo, up = ({s[:2]: s[2] for s in conf(q)} for q in a.split(">"))
        v = {s: up.get(s, 0) - lo.get(s, 0) for s in {*lo, *up}}
        s, t = min(v, key=v.get), max(v, key=v.get)
        R.append((n, a, len(d), p, float(np.std(d.ln_measured - p * x - c)), t[0] - s[0]))
    R = pd.DataFrame(R, columns=["electrons", "array", "ions", "p", "scatter", "dn"])
    f = lambda d: dict(groups=len(d), sequences=int(d.electrons.nunique()), median=float(d.p.median()), q16=float(d.p.quantile(.16)), q84=float(d.p.quantile(.84)), scatter=float(d.scatter.median()))
    return dict(same_shell=f(R[R.dn == 0]), other_shell=f(R[R.dn != 0])), R


def height(M, s, w, K):
    a = (w[:, None] * np.exp(1j * K[None, None] * M[:, :, None] - (K[None, None] * s[None, :, None]) ** 2 / 2)).sum(1) / w.sum()
    return (np.abs(a) ** 2 * (1 - np.exp(-(K * QBG) ** 2 / 2)) ** 2).max(1)


def merge(m, s, w, tol=SAME):
    """Groups at the same energy count as one. In ions with one electron 2s-3p, 2p-3s and 2p-3d coincide, which random centres never do"""
    o = np.argsort(m)
    m, s, w = m[o], s[o], w[o]
    g = np.cumsum(np.r_[0, np.diff(m) > tol])
    W = np.bincount(g, w)
    M = np.bincount(g, w * m) / W
    return M, np.sqrt(np.maximum(np.bincount(g, w * (s ** 2 + m ** 2)) / W - M ** 2, 0)), W


def regular(job):
    """Are the centres of the groups more regular in ln E than random centres?"""
    name, m, s, w, R, k, phi = job
    o = np.argsort(-w)[:TOP]
    m, s, w = m[o], s[o], w[o]
    K = KG[KG >= kmin(R)][::STEP]
    g = np.random.default_rng([77, int.from_bytes(name.encode(), "big") % 2 ** 61])
    sd = max(np.sqrt(np.cov(m, aweights=w)), .05)
    h = height(m[None], s, w, K)[0]
    z = np.concatenate([height(g.choice(m, (100, len(m)), p=w / w.sum()) + g.normal(0, .5 * sd, (100, len(m))), s, w, K) for _ in range(DRAWS // 100)])
    # cycles occupied by groups at a crest of the observed wave
    u = (k * m - phi) / (2 * np.pi)
    crest = np.cos(2 * np.pi * u) > .5
    n = pd.Series(w[crest]).groupby(np.round(u[crest])).sum()
    n = n[n >= .05 * w.sum()]
    steps = np.diff(np.sort(n.index.to_numpy())) if len(n) > 1 else []
    return name, len(m), float((np.sum(z >= h) + 1) / (len(z) + 1)), float(w[crest].sum() / w.sum()), len(n), int(np.sum(np.asarray(steps) == 1))


def regularity(A, T, phase, merged, workers):
    J = []
    for n, d in A.groupby("spectrum"):
        if n in T.index:
            m, s, w = moments(d, "ln_measured")
            if len(m) >= 3 and merged:
                m, s, w = merge(m, s, w)
            if len(m) >= 3:
                J.append((n, m, s, w, T.R[n], T.k[n], float(phase[n])))
    with ProcessPoolExecutor(workers) as ex:
        R = pd.DataFrame(list(ex.map(regular, J, chunksize=4)), columns=["spectrum", "groups", "p", "lines_at_crest", "cycles_occupied", "adjacent_steps"])
    R.insert(1, "electrons", T.electrons[R.spectrum].to_numpy())
    R.insert(2, "charge", T.charge[R.spectrum].to_numpy())
    from scipy.stats import norm
    z = pd.Series(norm.isf(np.clip(R.p, 1e-3, 1 - 1e-3))).groupby(R.electrons.to_numpy()).mean()
    g = np.random.default_rng(2)
    f = np.array([(g.choice([-1, 1], len(z)) * z.to_numpy()).mean() for _ in range(20000)])
    one = R.electrons == 1
    return R, dict(lists=len(R), share_below_005=float((R.p < .05).mean()), one_electron_below_005=float((R.p[one] < .05).mean()), others_below_005=float((R.p[~one] < .05).mean()), share_below_050=float((R.p < .5).mean()), sequences=len(z), mean_z=float(z.mean()), p=float((np.sum(f >= z.mean()) + 1) / 20001),
                   cycles_occupied=R.cycles_occupied.value_counts().sort_index().to_dict(), three_or_more_in_a_row=float((R.adjacent_steps >= 2).mean()), lines_at_crest=float(R.lines_at_crest.median()))


def dilation(A, T, D):
    """E -> gE must leave the curve alone. Ions of a sequence with exactly the same groups and numbers of lines: does the curve stay the same?"""
    key = {}
    for n, d in A.groupby("spectrum"):
        if n in T.index:
            key.setdefault((int(T.electrons[n]), tuple(sorted(zip(d.array, d.found.fillna(0))))), []).append(n)
    at, out = {n: i for i, n in enumerate(T.index)}, []
    for (e, g), v in key.items():
        if len(v) < 3:
            continue
        c = np.array([D[at[n]] for n in v], float)
        ok = np.isfinite(c).all(0)
        r = np.corrcoef(c[:, ok])[np.triu_indices(len(v), 1)]
        k = T.k[v]
        out.append(dict(electrons=e, ions=len(v), Z=[int(T.Z[v].min()), int(T.Z[v].max())], groups=len(g), curves_correlate=float(r.mean()), lowest=float(r.min()), k=sorted({round(float(x), 1) for x in k})))
    return sorted(out, key=lambda q: -q["ions"])


def main(workers=2):
    A = pd.read_csv(PC / "groups.csv.gz")
    out = {"stretch, Hartree-Fock": stretch(A, "ln HF"), "stretch, with neighbour": stretch(A, "HF neighbour")}
    out["sequence exponents"], P = sequence_exponents(A)
    P.to_csv(PC / "exponents.csv", index=False, float_format="%.4g")
    T, D = scans()
    T = T.set_index("spectrum")
    out["dilation"] = dilation(A, T, D)
    S = pd.read_csv(PC / "spectra.csv").set_index("spectrum").phase
    out["regular, every group"] = regularity(A, T, S, False, workers)[1]
    R, out["regular"] = regularity(A, T, S, True, workers)
    R.to_csv(PC / "regular.csv", index=False, float_format="%.4g")
    (PC / "results" / "inputs.json").write_text(json.dumps(out, indent=1, default=int) + "\n")
    print(json.dumps(out, indent=1, default=int))


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 2)
