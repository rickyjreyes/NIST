"""After the evaluation of the frozen predictions: python posthoc.py part [workers]. Writes posthoc/<part>.json. No verdict of PROTOCOL.md changes here.

repair     endpoint A3 again with every tier A curve recomputed by a second, damped solver
numerics   every observed curve, survey and new lists, again with that solver
order      tier B again with the rows of every list shuffled: does their order, which is that of the wavelengths, leak in?
measured   the same comparisons with lines of observed wavelength only: many lists of highly charged ions are themselves calculated
energy     error of the calculated array energies (errors.py) with measured lines only
hydrogenic the scaling theorem on all ions with one electron: same curve, phase turned by k ln(Z^2)
laws       the 21 laws on the new lists with the Holm correction that section 5 of the protocol asks for (also laws.csv)
groups     where the predictions work: by charge, valence shell and number of arrays; shuffles among similar ions only
"""
import json
import sys
from concurrent.futures import ProcessPoolExecutor

import prospective as P
from prospective import F, FS, KG, PRE, SL, TRANSFER, New, ion, matrix, np, observed, pd, read_raw, score, short, test, tier_b, trimmed

sys.path.insert(0, str(FS.parent / "atomic_signatures"))
from core import fit  # noqa: E402

OUT = SL / "posthoc"
CHARGE = [-1, 0, 1, 2, 3, 5, 8, 99], ["0", "1", "2", "3", "4-5", "6-8", "9+"]
load = lambda t: (json.loads((PRE / f"tier_{t}.json").read_text())["predictions"], np.load(PRE / f"curves_{t}.npz"))


def tested(t):
    """Lists of a tier that count: never held before and long enough."""
    Q = pd.read_csv(SL / "prospective.csv").set_index("spectrum")
    A, C = load(t)
    n = [x for x in A if A[x]["strict"] and np.isfinite(Q.k[x])]
    return Q.loc[n], A, C


def damped(S):
    """Curve of a list with the solver of atomic_signatures/core.py, whose steps are limited in size."""
    D = np.empty(len(S.K))
    for i in range(0, len(S.K), 250):
        k = S.K[i:i + 250]
        _, _, m0, m1, _ = fit(np.broadcast_to(S.y, (len(k), S.n)), S.base, S.ell, k)
        D[i:i + 250] = 2 * (S.y * np.log(m1 / m0) - (m1 - m0)).sum(1)
    return D


def on_grid(S, D):
    c = np.full(len(KG), np.nan)
    c[len(KG) - len(S.K):] = D
    return c


def predicted(n):
    S = F.Spectrum("theory", trimmed(np.unique(np.load(TRANSFER / f"{n}.npz")["x"])))
    return n, on_grid(S, damped(S))


def repair(workers):
    Q, A, C = tested("a")
    raw = {n: C[n].astype(float) for n in A}
    with ProcessPoolExecutor(workers) as ex:
        new = dict(ex.map(predicted, A))
    off = {n: dict(tested=n in Q.index, frequencies_off_by_1_percent=int(np.sum(np.abs(raw[n] - new[n]) > .01 * np.nanmax(new[n]))), lowest=float(np.nanmin(raw[n])), k_frozen=A[n]["k"], k_damped=float(KG[np.nanargmax(new[n])]), k_observed=float(Q.k[n]) if n in Q.index else None) for n in A if np.nanmax(np.abs(raw[n] - new[n])) > .01 * np.nanmax(new[n])}
    D, g = New(pd.DataFrame(dict(length=Q.range.to_numpy())), Q.k, short()[1]), np.random.default_rng(20261226)
    with ProcessPoolExecutor(workers) as ex:
        O = dict(ex.map(observed, Q.index))
    out = dict(curves_that_differ=off, negative_values_in_tier_b=[n for n in load("b")[0] if np.nanmin(load("b")[1][n]) < 0])
    for tag, use in (("frozen", raw), ("damped solver", new)):
        S = np.array([score(use[n]) for n in Q.index])
        b = np.array([A[n]["b"] for n in Q.index])
        Z = np.log((D.P0 * np.exp(b[:, None] * S[:, ::4])).sum(1))
        at = lambda k: (D.set(k), b * S[np.arange(len(S)), D.j] - Z)[1]
        o, z = at(Q.k), np.array([at(D.draw(g)).sum() for _ in range(5000)])
        m = test(matrix([O[n]["curve"] for n in Q.index], [use[n] for n in Q.index]), g)
        out[tag] = dict(gain=float(o.sum()), per_list=float(o.mean()), lists_with_weight=int((b > 0).sum()), lowest=float(o.min()), p=float((np.sum(z >= o.sum()) + 1) / 5001), gain_of_the_other_lists=float(sum(v for n, v in zip(Q.index, o) if n not in off)), match=m)
    return out


def second(job):
    """Both solvers on one list."""
    kind, n = job
    from fs_data import lines
    if kind == "survey":
        x = lines(n)[0]["wavenumber_cm"].to_numpy()
    else:
        import fs_data
        fs_data.raw = lambda name: read_raw(name)
        x = fs_data.lines(n)[0]["wavenumber_cm"].to_numpy()
    if len(x) < 50 or np.log(x[-1] / x[0]) < .3:
        return None
    S = F.Spectrum(n, x)
    D, c = damped(S), S.curve_main
    return dict(kind=kind, spectrum=n, k=S.k, k_second=float(S.K[D.argmax()]), peak=S.obs, peak_second=float(D.max()), negative=int((c < 0).sum()), off=int((np.abs(c - D) > .01 * D.max()).sum()), worst=float(np.abs(c - D).max() / D.max()))


def numerics(workers):
    R = pd.read_csv(FS / "ranking.csv")
    J = [("survey", n) for n in R.spectrum[R.lines >= 200]] + [("new", n) for n in json.loads(P.MANIFEST.read_text())]
    with ProcessPoolExecutor(workers) as ex:
        T = pd.DataFrame([r for r in ex.map(second, J) if r])
    d = np.abs(np.log(T.k_second / T.k))
    out = {k: dict(lists=len(t), same_best_k=int((d[t.index] < 1e-9).sum()), largest_shift=float(d[t.index].max()), largest_difference_of_peak=float((t.peak / t.peak_second - 1).abs().max()), lists_with_negative_values=int((t.negative > 0).sum()), lists_with_values_off_by_1_percent=int((t.off > 0).sum())) for k, t in T.groupby("kind")}
    out["other_best_k"] = T[d > 1e-9].to_dict("records")
    out["values_off"] = T[T.off > 0].to_dict("records")
    return out


def mixed(n):
    keep = P.names_only
    P.names_only = lambda m: None if (L := keep(m)) is None else L.sample(frac=1, random_state=1).reset_index(drop=True)
    try:
        return tier_b(n)
    finally:
        P.names_only = keep


def order(workers):
    """Rows only break ties between equally frequent arrays. If their order helped, predictions from shuffled rows would fit worse."""
    A, C = load("b")
    Q = tested("b")[0]
    with ProcessPoolExecutor(workers) as ex:
        T = {n: d for n, d in ex.map(mixed, A) if isinstance(d, dict)}
        O = dict(ex.map(observed, Q.index))
    M = {n: float(matrix([T[n]["curve"]], [C[n]])[0, 0]) for n in T}
    k = np.array([abs(np.log(T[n]["k"] / A[n]["k"])) for n in T])
    n = [x for x in Q.index if x in T]
    both = [test(matrix([O[x]["curve"] for x in n], [c(x) for x in n]), np.random.default_rng(20261229)) for c in (lambda x: C[x], lambda x: T[x]["curve"])]
    near = lambda f: float(np.mean([abs(np.log(Q.k[x] / f(x))) < .03 for x in n]))
    return dict(lists=len(A), predicted_again=len(T), same_curve=sum(v > .999999 for v in M.values()), median_match=float(np.median(list(M.values()))), lowest_match=min(M.values()), same_k_within_1_percent=float((k < .01).mean()),
                frozen=both[0] | dict(within_3pct=near(lambda x: A[x]["k"])), shuffled_rows=both[1] | dict(within_3pct=near(lambda x: T[x]["k"])))


def seen_only(job):
    """Curve of the lines that have an observed wavelength."""
    kind, n = job
    import fs_data
    keep = fs_data.raw
    if kind == "new":
        fs_data.raw = lambda name: read_raw(name)
    try:
        L = fs_data.lines(n)[0]
    finally:
        fs_data.raw = keep
    c = next((c for c in L if c.startswith("obs_wl")), None)
    m = np.isfinite(fs_data.num(L[c])) if c else np.zeros(len(L), bool)
    x = L["wavenumber_cm"].to_numpy()[m]
    d = dict(lines=len(L), measured=int(m.sum()), electrons=ion(n)[1], charge=ion(n)[0] - ion(n)[1])
    if len(x) >= 50 and np.log(x[-1] / x[0]) >= .3:
        S = F.Spectrum(n, x)
        d |= dict(k=S.k, curve=P.full(S))
    return n, d


def measured(workers):
    g, out = np.random.default_rng(20261228), {}
    A = pd.read_csv(SL / "agreement.csv").set_index("spectrum")
    sets = {"survey": (list(A.index), {n: np.load(SL / "match" / f"{n}.npz")["labels"] for n in A.index}, A.k_theory.to_dict())}
    for t in "ab":
        Q, J, C = tested(t)
        sets[f"tier_{t}"] = (list(Q.index), {n: np.where(C[n] < 0, 0, C[n]) for n in Q.index}, {n: J[n]["k"] for n in Q.index})
    rows, per = [], {}
    for tag, (names, C, kt) in sets.items():
        with ProcessPoolExecutor(workers) as ex:
            O = dict(ex.map(seen_only, [("survey" if tag == "survey" else "new", n) for n in names]))
        rows += [dict(set=tag, spectrum=n) | {k: v for k, v in O[n].items() if k != "curve"} for n in names]
        share = np.array([O[n]["measured"] / O[n]["lines"] for n in names])
        q = dict(lists=len(names), share_of_lines_measured=float(sum(O[n]["measured"] for n in names) / sum(O[n]["lines"] for n in names)), lists_without_measured_lines=int((share == 0).sum()), lists_mostly_measured=int((share > .9).sum()))
        for what, ok in (("measured lines only", lambda n: "k" in O[n]), ("measured lines only, three or more electrons", lambda n: "k" in O[n] and O[n]["electrons"] > 2)):
            nn = [n for n in names if ok(n)]
            M = matrix([O[n]["curve"] for n in nn], [C[n] for n in nn])
            k, kp = np.array([O[n]["k"] for n in nn]), np.array([kt[n] for n in nn])
            r, own = np.abs(np.log(k / kp)), np.diag(M)
            if what == "measured lines only":
                per |= {(tag, n): (float(a), float(b)) for n, a, b in zip(nn, own, k)}
            sh = np.array([np.abs(np.log(k / g.permutation(kp))) for _ in range(20000)])
            c = pd.cut(pd.Series([O[n]["charge"] for n in nn]), CHARGE[0], labels=CHARGE[1]).astype(str).to_numpy()
            q[what] = dict(match=test(M, g), **{f"within_{int(100 * w)}pct": dict(share=float((r < w).mean()), shuffled=float((sh < w).mean()), p=float((np.sum((sh < w).mean(1) >= (r < w).mean()) + 1) / 20001)) for w in (.03, .1)}, by_charge={x: dict(lists=int((c == x).sum()), match=float(own[c == x].mean())) for x in CHARGE[1] if (c == x).any()})
        out[tag] = q
    for q in rows:
        q["match_measured"], q["k_measured"] = per.get((q["set"], q["spectrum"]), (None, None))
        q.pop("k", None)
    pd.DataFrame(rows).to_csv(OUT / "measured.csv", index=False, float_format="%.5g")
    return out


def energy(_):
    from fs_data import lines, num
    from model import TH, bare, complete, text
    T, rows = pd.read_csv(FS / "ranking.csv").set_index("spectrum"), []
    for f in sorted(TH.glob("*.npz")):
        n, z = f.stem, np.load(f)
        if n not in T.index or T.lines[n] < 200 or float(z["share"]) * float(z["covered"]) < .5:
            continue
        L, N = lines(n)[0], ion(n)[1]
        c = next((c for c in L if c.startswith("obs_wl")), None)
        L = L[np.isfinite(num(L[c]))] if c else L[:0]
        if len(L) == 0:
            continue
        full_ = {q: text(complete(q, N)) if q and complete(q, N) else None for q in {*L["conf_i"].map(bare), *L["conf_k"].map(bare)}}
        l = pd.Series(np.log(L["wavenumber_cm"].to_numpy())).groupby([f"{full_[a]}>{full_[b]}" for a, b in zip(L["conf_i"].map(bare), L["conf_k"].map(bare))]).agg(["mean", "size"])
        for j in z["table"][:, 0].astype(int):
            a = str(z["arrays"][j])
            if a in l.index and l["size"][a] >= 3:
                i = np.flatnonzero(z["array"] == j)
                i = i[np.argsort(-z["gA"][i])][: int(l["size"][a])]
                if not len(i):
                    continue
                rows.append((n, ion(n)[0] - N, np.log(z["x"][i]).mean() - l["mean"][a]))
    E = pd.DataFrame(rows, columns=["spectrum", "charge", "error"])
    g = E.groupby(pd.cut(E.charge, CHARGE[0], labels=CHARGE[1]), observed=True)
    return [dict(charge=str(k), arrays=len(v), spectra=int(v.spectrum.nunique()), median_error=float(v.error.median()), error_68=float(np.percentile(v.error.abs(), 68.3)), k_limit=float(1 / np.percentile(v.error.abs(), 68.3))) for k, v in g]


def scanned(n):
    """The scan of a new list, with its histogram and background."""
    import fs_data
    keep, fs_data.raw = fs_data.raw, lambda name: read_raw(name)
    try:
        return F.Spectrum(n, fs_data.lines(n)[0]["wavenumber_cm"].to_numpy())
    finally:
        fs_data.raw = keep


def hydrogenic(workers):
    """All 35 new lists of ions with one electron, in groups that list the same transitions."""
    Q, G = pd.read_csv(SL / "prospective.csv").set_index("spectrum"), pd.read_csv(P.UNSEEN_GROUND).set_index("spectrum")
    T = Q.loc[[n for n in Q.index if n in G.index and G.electrons[n] == 1 and np.isfinite(Q.k[n])]]
    T = T.assign(Z=G.Z[T.index]).sort_values("Z")
    with ProcessPoolExecutor(workers) as ex:
        C = {n: np.nan_to_num(q["curve"]) for n, q in ex.map(observed, T.index)}
    wrap = lambda a: float((a + np.pi) % (2 * np.pi) - np.pi)
    light, heavy = T.index[T.lines.between(136, 140)], T.index[T.range > 9]
    M = lambda a, b: matrix([C[n] for n in a], [C[n] for n in b])
    out = dict(ions=len(T), light_against_heavy=float(M(light, heavy).mean()), neither=[n for n in T.index if n not in light and n not in heavy])
    for tag, names in (("light", light), ("heavy", heavy)):
        m = M(names, names)[~np.eye(len(names), dtype=bool)]
        out[tag] = dict(ions=list(names), lines=[int(T.lines[names].min()), int(T.lines[names].max())], energies_grow_by=float((T.Z[names].max() / T.Z[names].min()) ** 2), match_mean=float(m.mean()), match_lowest=float(m.min()))
    top = lambda n, k: float(C[n][np.abs(KG - k) < .6].max())
    out["light"]["two_maxima"] = {n: dict(k=float(T.k[n]), height_at_77_6=top(n, 77.58), height_at_71_6=top(n, 71.60)) for n in light}
    for k in (77.582, 71.601):  # phase of every light ion at one and the same k, against the turn by k ln(Z^2)
        turn = {n: np.angle(np.sum((S.y - S.base) * np.exp(1j * k * S.ell))) - 2 * k * np.log(T.Z[n]) for n, S in ((n, scanned(n)) for n in light)}
        middle = np.angle(np.mean(np.exp(1j * np.array(list(turn.values())))))
        out["light"][f"phase_at_{k}_minus_theorem"] = {n: round(wrap(v - middle), 4) for n, v in turn.items()}
    out["all"] = [dict(spectrum=n, lines=int(t.lines), range=float(t.range), k=float(t.k)) for n, t in T.iterrows()]
    return out


def laws(_):
    Q = pd.DataFrame([dict(law=n, **v) for n, v in json.loads((SL / "prospective.json").read_text())["laws"].items()]).sort_values(["p", "gain"], ascending=[True, False], kind="stable")
    Q[["gain", "best_in_hindsight"]] = Q[["gain", "best_in_hindsight"]].round(9) + 0.0
    Q["p_holm"] = np.minimum(np.maximum.accumulate(Q.p.to_numpy() * (len(Q) - np.arange(len(Q)))), 1)
    Q["supported"] = (Q.gain > 0) & (Q.p_holm < .01)
    Q = Q[["law", "kind", "applies", "frozen_b", "gain", "p", "p_holm", "supported", "best_in_hindsight", "p_hindsight"]]
    Q.to_csv(OUT / "laws.csv", index=False, float_format="%.4g")
    print(Q.to_string())
    return json.loads(Q.to_json(orient="records"))


def groups(workers):
    out, g = {}, np.random.default_rng(20261227)
    G = pd.read_csv(P.UNSEEN_GROUND).set_index("spectrum")
    for t in "ab":
        Q, A, C = tested(t)
        with ProcessPoolExecutor(workers) as ex:
            O = dict(ex.map(observed, Q.index))
        fix = lambda c: np.where(c < 0, 0, c)
        M = matrix([O[n]["curve"] for n in Q.index], [fix(C[n]) for n in Q.index])
        own, m = np.diag(M).copy(), len(M)
        k, kp = Q.k.to_numpy(), np.array([A[n]["k"] for n in Q.index])
        z = [ion(n)[0] - ion(n)[1] for n in Q.index]
        c = pd.cut(pd.Series(z), *CHARGE[:1], labels=CHARGE[1]).astype(str).to_numpy()
        rng = pd.qcut(Q.range, 4, labels=False).to_numpy()
        w = np.array([1 / ((C[f"{n}~table"][:, 1] / C[f"{n}~table"][:, 1].sum()) ** 2).sum() for n in Q.index]) if t == "b" else None
        r = np.abs(np.log(k / kp))
        near = lambda i: dict(lists=int(i.sum()), match=float(own[i].mean()), others=float((M[i].sum(1) - own[i]).sum() / i.sum() / (m - 1)), within_3pct=float((r[i] < .03).mean()), within_10pct=float((r[i] < .1).mean()), in_90=float(np.mean([any(a <= v <= b for a, b in A[n]["k90"]) for n, v in zip(Q.index[i], k[i])])))
        q = dict(all=near(np.ones(m, bool)), by_charge={x: near(c == x) for x in CHARGE[1] if (c == x).any()})
        shell = np.array([str(G.outer.get(n, "?")).lstrip("0123456789")[:1] for n in Q.index])
        q["by_valence_shell"] = {x: near(shell == x) for x in np.unique(shell)}
        if w is not None:
            lab = np.select([w < 1.5, w < 2.5, w < 5], ["1", "2", "3-4"], "5+")
            q["by_effective_arrays"] = {x: near(lab == x) for x in ("1", "2", "3-4", "5+") if (lab == x).any()}
        for tag, cell in (("charge class", c), ("charge class and quarter of the range", np.array([f"{a}|{b}" for a, b in zip(c, rng)])), ("element", np.array([n.split("_")[0] for n in Q.index]))):
            cells = [np.flatnonzero(cell == x) for x in np.unique(cell)]
            zz = np.empty(20000)
            for i in range(len(zz)):
                p = np.arange(m)
                for j in cells:
                    p[j] = g.permutation(j)
                zz[i] = M[np.arange(m), p].mean()
            moved = sum(len(j) for j in cells if len(j) > 1)
            q[f"shuffled within {tag}"] = dict(own=float(own.mean()), shuffled=float(zz.mean()), sd=float(zz.std()), p=float((np.sum(zz >= own.mean() - 1e-12) + 1) / 20001), lists_with_partners=int(moved))
        e = pd.DataFrame(dict(spectrum=Q.index, match=own, k=k, k_predicted=kp)).sort_values("match")
        q["best"], q["worst"] = e.tail(12)[::-1].to_dict("records"), e.head(12).to_dict("records")
        q["quantiles"] = {str(v): float(np.quantile(own, v)) for v in (.1, .25, .5, .75, .9)}
        out[f"tier_{t}"] = q
    return out


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    x = globals()[sys.argv[1]](int(sys.argv[2]) if len(sys.argv) > 2 else 2)
    (OUT / f"{sys.argv[1]}.json").write_text(json.dumps(x, indent=1) + "\n")
    print(json.dumps(x, indent=1)[:9000])
