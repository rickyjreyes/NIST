"""Which way of tuning the Cox background gives honest p-values? python fs_calibrate.py. Writes calibration.json.

Simulated catalogues only. Each is drawn from a known (s, L), tuned as if it were real, and given a p-value from the tuned model.
"""
from concurrent.futures import ProcessPoolExecutor

from fs_engine import *  # noqa: F403

REPS = 300
DESIGNS = ("Fe_II", "Ar_II", "Ag_II")  # line density of these spectra: about 9,400, 2,100 and 300 lines


def describe_rows(S, Y3):
    """Per catalogue: highest peak, its k, dispersion at three resolutions (best harmonic removed / S.k removed), band medians."""
    D = S.curve(MAIN, Y3[MAIN])
    kb = S.K[D.argmax(1)]
    d = lambda k: np.stack([(lambda u: ((y - u) ** 2 / u).sum(1) / (y.shape[1] - 4))(np.maximum(fit(y, smooth(y), e, k, iters=12)[3], 1e-9)) for y, e in zip(Y3, S.ells)], 1)
    far = np.abs(S.K[None] - kb[:, None]) >= 2 * np.pi / S.R
    M = np.zeros((len(D), len(BANDS)))
    for i, (a, b) in enumerate(BANDS):
        w = np.flatnonzero((S.K >= a) & (S.K < b))
        for r in np.flatnonzero(far[:, w].any(1)) if len(w) else ():
            M[r, i] = np.median(D[r, w][far[r, w]])
    return D.max(1), kb, d(kb), d(S.k), M


def job(a):
    name, i, j = a
    L = lines_of(name)  # noqa: F405
    S = Spectrum(name, L.wavenumber_cm.to_numpy(float))
    g = gen(name, 50, i, j)
    return describe_rows(S, S.all_bins(g.poisson(S.rates(g, REPS, S_GRID[i], L_GRID[j], S.cells))))


def main():
    lib()  # noqa: F405
    out = {}
    with ProcessPoolExecutor(4) as ex:
        for name in DESIGNS:
            ij = [(i, j) for i in range(len(S_GRID)) for j in range(len(L_GRID))]
            top, kb, own, fixed, band = (np.array(q) for q in zip(*ex.map(job, [(name, *q) for q in ij], chunksize=4)))
            lg = lambda q: np.log(np.maximum(q, 1e-3))
            # target statistic of a catalogue, mean statistic of a setting, scale
            ways = {
                "three dispersions, absolute (earlier studies)": (own, fixed.mean(1), 1.0),
                "three dispersions, log": (lg(own), lg(fixed.mean(1)), 1.0),
                "own peak removed on both sides, log": (lg(own), lg(own).mean(1), 1.0),
                "own peak removed, plus power in four bands": (np.concatenate([lg(own), lg(band)], 2), np.concatenate([lg(own), lg(band)], 2).mean(1), np.concatenate([lg(own), lg(band)], 2).std(1)),
            }
            truth = [q for q, (i, j) in enumerate(ij) if .2 <= S_GRID[i] <= .8 and .005 <= L_GRID[j] <= .15]
            ranked = -np.sort(-top, 1)
            for w, (t, m, sd) in ways.items():
                p = []
                hit = lambda b, v: (np.searchsorted(-ranked[b], -v, "right") + 1) / (REPS + 1)
                for q in truth:
                    z = (t[q][:, None] - m[None]) / (sd if np.isscalar(sd) else np.maximum(sd[None], .02))
                    best = ((z ** 2).sum(2) + (0 if np.isscalar(sd) else 2 * np.log(np.maximum(sd, .02)).sum(1)[None])).argmin(1)
                    p.append([hit(b, v) for b, v in zip(best, top[q])])
                p = np.array(p)
                out.setdefault(w, {})[name] = dict(at_05=float((p <= .05).mean()), at_01=float((p <= .01).mean()), worst_setting_05=float((p <= .05).mean(1).max()), median=float(np.median(p)), catalogues=int(p.size))
            # averaged over every setting, weighted by how well it reproduces the target (flat prior on the grid)
            for w, t in {"own peak removed, averaged over settings": lg(own), "own peak removed, plus power in four bands, averaged over settings": np.concatenate([lg(own), lg(band)], 2)}.items():
                m, d = t.mean(1), t.shape[2]
                C = np.array([np.cov(q.T) + 4e-4 * np.eye(d) for q in t])
                iC, ld = np.linalg.inv(C), np.linalg.slogdet(C)[1]
                p = []
                for q in truth:
                    z = t[q][:, None] - m[None]
                    lw = -.5 * (np.einsum("aji,jik,ajk->aj", z, iC, z, optimize=True) + ld[None])
                    W = np.exp(lw - lw.max(1, keepdims=True))
                    W /= W.sum(1, keepdims=True)
                    P = np.stack([(np.searchsorted(-ranked[j], -top[q], "right") + 1) / (REPS + 1) for j in range(len(ij))], 1)
                    p.append((W * P).sum(1))
                p = np.array(p)
                out.setdefault(w, {})[name] = dict(at_05=float((p <= .05).mean()), at_01=float((p <= .01).mean()), worst_setting_05=float((p <= .05).mean(1).max()), median=float(np.median(p)), catalogues=int(p.size))
    (FS / "calibration.json").write_text(json.dumps(out, indent=1) + "\n")
    for w, v in out.items():
        print(w, {n: {a: round(b, 3) for a, b in q.items()} for n, q in v.items()})


if __name__ == "__main__":
    main()
