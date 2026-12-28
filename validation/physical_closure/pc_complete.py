"""Does the catalogue make the frequency? (PROTOCOL.md, A10): python pc_complete.py [workers]. Writes complete.csv and results/complete.json.

all allowed    every line that the levels of the list allow, listed or not
measured       only lines with an observed wavelength
stronger       the half with the higher relative intensity; against random halves of the same size
half, other    k of two random halves of the list, the reference for all of them"""
import json
import sys
from concurrent.futures import ProcessPoolExecutor

import pc_levels as V
from fs_data import num
from pc_closure import scans
from pc_lists import PC, lines, np, pd
from pc_measure import Scan

LEAST = 20


def k_of(x):
    x = np.unique(x)
    if len(x) < LEAST or np.log(x[-1] / x[0]) < .3:
        return np.nan, None
    S = Scan(x)
    return S.k, S.curve()


def like(a, b):
    ok = np.isfinite(a) & np.isfinite(b)
    return float(np.corrcoef(a[ok], b[ok])[0, 1])


def one(job):
    name, group = job
    g = np.random.default_rng([5, int.from_bytes(name.encode(), "big") % 2 ** 61])
    L = lines(name, group)[0]
    x = L.wavenumber_cm.to_numpy(float)
    S = Scan(x)
    c0 = S.curve()
    q = dict(spectrum=name, k=S.k, lines=len(x))

    def put(tag, x):
        k, c = k_of(x)
        q[f"k {tag}"], q[f"like {tag}"], q[f"lines {tag}"] = k, np.nan if c is None else like(c0, c), len(x)

    try:
        M = V.from_lines(name, group)
        if len(M) >= V.LEAST:
            y, h, _ = V.observed(M)
            y = V.trimmed(y[V.visible(y, h)]) if len(y) else y
            put("all allowed", y)
    except KeyError:  # ions beyond uranium without a known ground state
        pass
    c = next((c for c in L if c.startswith("obs_wl")), None)
    o = np.isfinite(num(L[c])) if c else np.zeros(len(x), bool)
    if o.any() and not o.all():
        put("measured", x[o])
    i = num(L["intens"])
    ok = np.isfinite(i) & (i > 0)
    if ok.sum() >= 2 * LEAST and ok.mean() >= .8:
        s = np.argsort(-i[ok] + g.random(ok.sum()) * 1e-9, kind="stable")[: ok.sum() // 2]
        put("stronger", x[ok][s])
    if len(x) >= 2 * LEAST:
        p = g.permutation(len(x))
        put("half", x[p[: len(x) // 2]])
        put("other", x[p[len(x) // 2:]])
    return q


def main(workers=2):
    T = scans()[0]
    J = sorted(zip(T.spectrum, T.set, T.N), key=lambda j: -j[2])
    with ProcessPoolExecutor(workers) as ex:
        R = pd.DataFrame(list(ex.map(one, [j[:2] for j in J], chunksize=2)))
    R = T[["spectrum", "element", "charge", "electrons"]].merge(R, on="spectrum")
    R.to_csv(PC / "complete.csv", index=False, float_format="%.5g")
    S = pd.read_csv(PC / "spectra.csv").set_index("spectrum").steady.reindex(R.spectrum).to_numpy() == True if (PC / "spectra.csv").exists() else np.ones(len(R), bool)  # noqa: E712
    out = {}
    for t in ("all allowed", "measured", "stronger", "half", "other"):
        ok = np.isfinite(R[f"k {t}"])
        h = np.abs(np.log(R[f"k {t}"] / R.k)) < .03
        out[t] = dict(lists=int(ok.sum()), same_k=float(h[ok].mean()), same_k_steady=float(h[ok & S].mean()), steady=int((ok & S).sum()), curve=float(R[f"like {t}"][ok].mean()), median_lines=float(R[f"lines {t}"][ok].median()), median_lines_of_the_list=float(R.lines[ok].median()))
        big = ok & S & (R.lines >= 200)
        out[t]["same_k_steady_200_lines"] = float(h[big].mean())
    (PC / "results" / "complete.json").write_text(json.dumps(out, indent=1) + "\n")
    for k, v in out.items():
        print(k, v)


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 2)
