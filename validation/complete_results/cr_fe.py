"""Fe II in NIST and in Kurucz: what the two lists share, and how strong a wave the clumped-line tests leave possible.
python cr_fe.py <gfall.dat>   -> results/fe_dependence.json, results/fe_bounds.json, fe_power.csv
k is fixed at 31.3265306122449 throughout. No frequency is searched."""
import csv
import json
import sys
from concurrent.futures import ProcessPoolExecutor

import cr_kurucz as Q
from cr_kurucz import CR, HI, K0, LO, MAIN, Spectrum, gen, np, pd

GRID = (0, .025, .05, .075, .1, .125, .15, .2, .25, .3, .4, .5, .6)
DRAWS = 4000


def table(path):
    """wavenumber, log gf, lower and upper energy of the lines used in cr_kurucz.kurucz"""
    r = []
    with open(path, errors="replace") as f:
        for z in f:
            if z[18:24].strip() == "26.01" and len(z) > 64:
                a, b = float(z[24:36]), float(z[52:64])
                if a >= 0 and b >= 0 and LO <= abs(b - a) <= HI:
                    r.append((abs(b - a), float(z[11:18]), min(a, b), max(a, b)))
    return pd.DataFrame(r, columns=["x", "gf", "lo", "up"]).drop_duplicates("x").sort_values("x", ignore_index=True)


def near(x, y, tol=.1):
    y = np.sort(y)
    i = np.clip(np.searchsorted(y, x), 1, len(y) - 1)
    return np.minimum(np.abs(x - y[i]), np.abs(x - y[i - 1])) <= tol


def wave(x):
    """deviance and amplitude at the fixed k, background as in the survey"""
    S = Spectrum("x", x)
    j = int(np.argmin(np.abs(S.K - K0)))
    from fs_engine import fit
    c, s, *_ = fit(S.y, S.base, S.ell, K0)
    return dict(lines=int(S.N), amplitude=float(np.hypot(c, s)[0]), phase=float(np.arctan2(-s, c)[0]), deviance=float(S.curves[MAIN][j]))


def dependence(path):
    T, n = table(path), Q.nist()
    d = pd.read_csv(CR.parents[1] / "data" / "Fe_lines.csv", dtype=str, keep_default_na=False)
    d.columns = [c.strip() for c in d.columns]
    q = lambda s: pd.to_numeric(s.replace({"=": "", '"': ""}, regex=True).str.extract(r"([\d.]+)")[0], errors="coerce")
    two = d["sp_num"].replace({"=": "", '"': ""}, regex=True).str.strip() == "2"
    cols = [c for c in d.columns if c.startswith(("Ei", "Ek"))]
    L = np.unique(np.concatenate([q(d.loc[two, c]).dropna().to_numpy() for c in cols])) if cols else np.array([])
    K = np.unique(np.r_[T.lo, T.up])
    shared = near(T.x.to_numpy(), n)
    o = dict(kurucz_lines=len(T), nist_lines=len(n), nist_lines_in_kurucz_range=int(((n >= LO) & (n <= HI)).sum()), kurucz_lines_in_nist=int(shared.sum()), nist_lines_in_kurucz=int(near(n, T.x.to_numpy()).sum()),
             kurucz_levels=len(K), nist_levels=len(L), kurucz_levels_in_nist=int(near(K, L).sum()) if len(L) else None,
             kurucz_lines_between_levels_that_nist_lists=int((near(T.lo.to_numpy(), L) & near(T.up.to_numpy(), L)).sum()) if len(L) else None)
    S = T.sort_values("gf", ascending=False)
    o["wave at the fixed k"] = {"NIST": wave(n), "Kurucz, all": wave(T.x.to_numpy()), "Kurucz, lines in NIST": wave(T.x[shared].to_numpy()), "Kurucz, lines not in NIST": wave(T.x[~shared].to_numpy())}
    for m in (2500, 5000, 10000, 15000, 20000):
        o["wave at the fixed k"][f"Kurucz, {m} largest gf"] = wave(np.sort(S.x.to_numpy()[:m]))
    (CR / "results" / "fe_dependence.json").write_text(json.dumps(o, indent=1) + "\n")
    print(json.dumps(o, indent=1))


def bound(job):
    """power and distribution of the statistic for injected waves in clumped lists of one catalogue"""
    name, x = job
    S = Spectrum(name, x)
    j = int(np.argmin(np.abs(S.K - K0)))
    S.tune()
    obs, r = float(S.curves[MAIN][j]), gen(name, 91, 0)
    rows, limit = [], None
    for a in GRID:
        f = r.random((DRAWS, 1)) * 2 * np.pi
        p = np.exp(a * (np.cos(K0 * S.ell[None] + f) - 1))  # the wave multiplies the density by exp(a cos), as in the fit
        # thinning loses lines; the envelope is raised first so that the mean number of lines stays
        S0, e = S.envelope, S.envelope / p.mean()
        S.envelope = np.ascontiguousarray(e)
        Y = np.round(S.draw("cox", gen(name, 92, 1), DRAWS)[0]).astype(int)
        S.envelope = S0
        D = S.curve(MAIN, r.binomial(Y, p).astype(float))[:, j]
        limit = np.quantile(D, .95) if a == 0 else limit
        rows.append(dict(list=name, amplitude=a, power=float((D >= limit).mean()), at_or_below_observed=float((D <= obs).mean()), at_or_above_observed=float((D >= obs).mean())))
    A, lo, hi = (np.array([q[c] for q in rows]) for c in ("amplitude", "at_or_above_observed", "at_or_below_observed"))
    cross = lambda v, t: float(np.interp(-t, -v, A)) if v[0] > t >= v[-1] else None  # v falls with the amplitude
    pw = np.array([q["power"] for q in rows])
    return rows, name, dict(lines=S.N, observed=obs, limit_5_percent=float(limit), upper_95=cross(np.minimum.accumulate(hi), .05), upper_99=cross(np.minimum.accumulate(hi), .01), amplitude_seen_in_80_percent=float(np.interp(.8, np.maximum.accumulate(pw), A)), amplitude_seen_in_95_percent=float(np.interp(.95, np.maximum.accumulate(pw), A)), lower_95=float(np.interp(.05, np.maximum.accumulate(lo), A)) if lo[0] < .05 else 0.)


if __name__ == "__main__":
    dependence(sys.argv[1])
    T, n = table(sys.argv[1]), Q.nist()
    jobs = [("NIST", n), ("Kurucz, all", T.x.to_numpy()), ("Kurucz, not in NIST", T.x[~near(T.x.to_numpy(), n)].to_numpy())]
    with ProcessPoolExecutor(3) as ex:
        R = list(ex.map(bound, jobs))
    with open(CR / "fe_power.csv", "w", newline="") as f:
        w = csv.DictWriter(f, list(R[0][0][0]), lineterminator="\n")
        w.writeheader()
        [w.writerows(r) for r, _, _ in R]
    (CR / "results" / "fe_bounds.json").write_text(json.dumps(dict(draws_per_amplitude=DRAWS, lists={n: b for _, n, b in R}), indent=1) + "\n")
    print(json.dumps([(n, b) for _, n, b in R], indent=1))
    for r, *_ in R:
        print([(q["amplitude"], round(q["power"], 3), round(q["at_or_below_observed"], 3), round(q["at_or_above_observed"], 4)) for q in r])
