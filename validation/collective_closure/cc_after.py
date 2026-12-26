"""After the evaluation, descriptions only: python cc_after.py -> results/after.json

1 why the 14 ions did better than the 74 before; 2 Fe II with all its lines; 3 the main numbers again with separate code"""
import gzip
import json

import cc_blind as C
import cc_population as P
import pc_blind as B
import pc_levels as V
from cc_law import CC, KG, NEAR, OLD, PC, RES, np, pd
from pc_measure import BINS, SHIFTS, Scan, binned, reweighted


def shape(n, raw):
    """Number of configurations, groups and lines, and effective number of groups of the complete list of an ion"""
    B.RAW = raw
    L = B.levels(n, True)
    x, g, _ = V.observed(L)
    ok = V.visible(x, g)
    c = np.bincount(np.unique(g[ok], return_inverse=True)[1])
    return dict(spectrum=n, configurations=int(L.conf.nunique()), groups=len(c), effective=float(c.sum() ** 2 / (c ** 2).sum()), lines=int(ok.sum()), largest=float(c.max() / c.sum()))


def direct(x, k, trim=.005):
    """The scan written again without shared code. Counts in bins of ln x are fitted by background * exp(c0 + c1 ln x) with and without a wave
    (Poisson likelihood, Newton steps, all k at once); the result is twice the gain of ln likelihood"""
    l = np.sort(np.log(np.unique(x)))
    q = int(trim * len(l))  # for complete lists the outer 0.5% at each end are left out
    l = l[q:len(l) - q]
    u = np.log(10) / 40
    R = max(4, int(np.ceil((l[-1] - l[0]) / u - 1e-9))) * u
    n = int(round(R / u)) * 4
    lo = (l[0] + l[-1]) / 2 - R / 2
    m = lo + (np.arange(n) + .5) * R / n
    y = np.bincount(np.clip(((l - lo) / (R / n)).astype(int), 0, n - 1), minlength=n).astype(float)
    j = np.arange(-24, 25)
    G = np.exp(-j ** 2 / 72.)
    b = np.maximum((y[np.clip(np.arange(n)[:, None] + j, 0, n - 1)] * G).sum(1) / G.sum(), 1e-9)
    t = (m - m.mean()) / m.std()

    def gain(X):  # X: waves, bins, columns
        c = np.zeros((len(X), X.shape[2]))
        L = lambda c: (e := (X @ c[..., None])[..., 0], (y * e - b * np.exp(np.minimum(e, 50))).sum(1))
        e, v = L(c)
        for _ in range(60):
            mu = b * np.exp(np.minimum(e, 50))
            d = np.linalg.solve(np.einsum("kbi,kb,kbj->kij", X, mu, X, optimize=True) + 1e-9 * np.eye(X.shape[2]), np.einsum("kbi,kb->ki", X, y - mu)[..., None])[..., 0]
            s = np.ones(len(X))
            for _ in range(20):
                e2, v2 = L(c + s[:, None] * d)
                bad = v2 < v - 1e-9
                if not bad.any():
                    break
                s[bad] /= 2
            better = v2 - v
            c, e, v = c + s[:, None] * d, e2, v2
            if better.max() < 1e-7:
                break
        return v

    base = np.stack([np.ones(n), t], 1)[None]
    v0, z = gain(base)[0], np.zeros(len(k))
    use = np.flatnonzero(k >= 6 * np.pi / R)
    for i in np.array_split(use, 25):
        a = k[i][:, None] * m[None]
        z[i] = 2 * (gain(np.concatenate([np.repeat(base, len(i), 0), np.cos(a)[..., None], np.sin(a)[..., None]], 2)) - v0)
    return z


def main():
    raw0, out = PC / "levels" / "raw", {}
    a, b = pd.read_csv(C.BL / "blind.csv"), pd.read_csv(PC / "levels" / "blind.csv")
    b = b[b["calculated levels too"].astype(str) == "False"]
    T = pd.concat([d[["spectrum", "electrons", "charge", "k", "k, lines mixed", "match, lines mixed"]].merge(pd.DataFrame([shape(n, r) for n in d.spectrum]), on="spectrum").assign(test=t) for d, r, t in ((a, C.RAW, "new"), (b, raw0, "earlier"))])
    T["hit"] = np.abs(np.log(T["k, lines mixed"] / T.k)) < NEAR
    T.to_csv(C.BL / "both_tests.csv", index=False, float_format="%.5g")
    print(T[T.test == "new"].round(3).to_string())
    out["by number of configurations"] = {f"{u} to {v}": {t: [int(m.sum()), float(T.hit[m].mean()) if m.any() else None, float(T["match, lines mixed"][m].mean()) if m.any() else None] for t in ("new", "earlier") for m in [(T.test == t) & T.configurations.between(u, v)]} for u, v in ((2, 3), (4, 5), (6, 9), (10, 60))}
    out["medians"] = T.groupby("test")[["configurations", "groups", "effective", "lines", "largest", "charge"]].median().to_dict("index")
    out["both tests"] = dict(ions=len(T), hits=int(T.hit.sum()), share=float(T.hit.mean()), curve=float(T["match, lines mixed"].mean()))
    from scipy.stats import beta
    h, n = int(T.hit[T.test == "new"].sum()), int((T.test == "new").sum())
    out["interval of the 14"] = [float(beta.ppf(.025, h, n - h + 1)), float(beta.ppf(.975, h + 1, n - h))]
    # without the lists whose peak lies at the lowest allowed k, where a hit means little
    z, pred, obs = np.load(C.PRED), {}, {}
    for q in z.files:
        n, c = q.split("~")
        pred.setdefault(n, {})[c] = z[q]
    B.RAW = C.RAW
    for n in a.spectrum:
        x, g, _ = V.observed(B.levels(n, True))
        obs[n] = V.scan(x[V.visible(x, g)])
    edge = [n for n in obs if obs[n].k <= obs[n].K[0] * 1.02 or obs[n].N < 100]
    keep = {n: s for n, s in obs.items() if n not in edge}
    q = C.compare(keep, {n: pred[n] for n in keep}, {n: C.numbers(n)[1:] for n in keep})[0]
    out["without peaks at the edge and lists below 100 lines"] = dict(left_out=edge, ions=len(keep), curve=q["rules"][B.MAIN]["curve"], hits=q["rules"][B.MAIN]["k within 3%"], four=q["four highest peaks"], harmonics=q["harmonics"])
    # Fe II with all lines
    old = V.lines("Fe_II")[0].wavenumber_cm.to_numpy(float)
    f = C.BL / "tmp.csv"
    f.write_bytes(gzip.open(C.BL / "Fe_II_beyond.csv.gz").read())
    import fs_data
    new = np.exp(np.asarray(fs_data.etv.canon.clean_lines(fs_data.etv.canon.read_nist_csv(str(f)), ion=None)["ell"], float))
    f.unlink()
    S, O = Scan(np.r_[old, new[new > 5e4]]), Scan(old)
    out["Fe II"] = dict(lines_before=len(old), k_before=O.k, lines_all=S.N, k_all=S.k, k_next=[float(v) for v in C.peaks(S.curve(), S.R)], height_at_31_17=float(S.D[np.argmin(np.abs(S.K - O.k))] / S.top), new_lines=int((new > 5e4).sum()), highest=float(new.max()))
    x = np.r_[old, new[new > 5e4]]
    k = [binned(S.l, b, s, S.K) for b in BINS for s in SHIFTS]
    r = reweighted(S, np.random.default_rng(1), 400)
    near = lambda v, c: float((np.abs(np.log(v / c)) < NEAR).mean())
    win = {}
    for lo, hi in ((5e3, 5e4), (5e3, 1e5), (1e4, 1e5), (1.5e4, 1e5), (2e4, 1e5), (1e4, 8e4), (1e3, 1.2e5)):
        q = Scan(x[(x > lo) & (x < hi)])
        win[f"{lo:.0f} to {hi:.0f}"] = [q.N, q.k, [float(v) for v in C.peaks(q.curve(), q.R)]]
    allk = pd.read_csv(PC / "spectra.csv").k.to_numpy()
    null = [np.load(OLD / f"null_{t}_{i}.npz")["k"] for t in ("cox", "clusters") for i in range(20)]
    c = np.abs(np.log(allk / 9.7))
    T = V.table() if hasattr(V, "table") else __import__("pc_lists").table()
    el = pd.read_csv(PC / "spectra.csv").spectrum.map(dict(zip(T.spectrum, T.electrons))).to_numpy()
    out["Fe II"] |= dict(settings_low_high=[float(min(k)), float(max(k))], reweighted_near_9_7=near(r, 9.7), reweighted_near_31_17=near(r, O.k), windows=win,
                         lists_near_9_7={f"{t:.0%}": [int((c < t).sum()), float(np.mean([(np.abs(np.log(q / 9.7)) < t).sum() for q in null]))] for t in (.01, .03, .1, .2)},
                         sequences_near_9_7={f"{t:.0%}": sorted(int(v) for v in set(el[c < t])) for t in (.01, .03, .1, .2)}, lithium_like_lists=int((el == 3).sum()), without_lithium_like={f"{t:.0%}": int(((c < t) & (el != 3)).sum()) for t in (.01, .03, .1, .2)})
    # share of repeated mergers that the fitted ladder puts into each range of the spin comparison
    q = json.loads((RES / "models.json").read_text())["parameters"]["ladder, r = 1.9032"]
    g, w = P.LG, np.array(q["shares"])
    M = np.array([P.norm(g, np.log(q["first"]) + P.position(i, j, P.RUNG), q["width"]) for i, j in P.PAIRS]) * w[1:, None]
    wide, out["ladder: repeated mergers"] = w[0] * P.norm(g, 3., .8), {}
    for t, v in json.loads((RES / "spin.json").read_text())["rungs"].items():
        i = (g > np.log(v["chirp_mass"][0])) & (g < np.log(v["chirp_mass"][1]))
        rep = np.array([max(p) > 1 for p in P.PAIRS])
        out["ladder: repeated mergers"][t] = dict(share=float(M[rep][:, i].sum() / (M[:, i].sum() + wide[i].sum())), allowed=v["share_high"])
    # the measured side of the test with separate code
    B.RAW, k2 = C.RAW, {}
    for n in a.spectrum:
        x, g, _ = V.observed(B.levels(n, True))
        k2[n] = float(KG[direct(x[V.visible(x, g)], KG).argmax()])
    p = a.set_index("spectrum")
    out["separate code"] = dict(same_k=float(np.mean([abs(np.log(k2[n] / p.k[n])) < NEAR for n in k2])), hits=float(np.mean([abs(np.log(k2[n] / p["k, lines mixed"][n])) < NEAR for n in k2])), foreign=float(np.mean([abs(np.log(k2[n] / p["k, lines mixed"][m])) < NEAR for n in k2 for m in k2 if p.electrons[n] != p.electrons[m]])))
    (RES / "after.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
