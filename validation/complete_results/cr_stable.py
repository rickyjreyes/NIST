"""Is a peak that keeps its place in all binnings unusual? python cr_stable.py -> results/stable.json. A control made after protocol V2 was run on the list, not part of it.

Lists without a wave: 500 clumped (fitted to NIST's Fe II) and 500 with independent lines. Each is binned at the ten bin numbers of V2 with the same smoothing rule sigma = 6 B / 160.
The target is the list's own highest peak at 160 bins, as it was for Fe II. Second question: bins shifted by a quarter, half and three quarters of a bin."""
import json
from concurrent.futures import ProcessPoolExecutor

import cr_kurucz as Q
from cr_kurucz import CR, KG, Spectrum, gen, np
from fs_engine import etv

BINS, LISTS, PARTS = (60, 80, 100, 120, 140, 160, 180, 200, 220, 240), 500, 4


def k_of(l, bins, shift=0.):
    w = (l[-1] - l[0]) / bins
    n = bins + (shift > 0)
    lo = l[0] - w * shift
    y = np.histogram(l, n, (lo, lo + n * w))[0].astype(float)
    e = lo + w * (np.arange(n) + .5)
    return float(KG[int(etv.Scanner(e, KG).scan(y[None], etv.baseline_of(y, 6 * bins / 160), double=True)[1][0])])


def kept(l):
    k0 = k_of(l, 160)
    a = np.mean([abs(k_of(l, b) / k0 - 1) <= .02 for b in BINS])
    b = np.mean([abs(k_of(l, 160, s) / k0 - 1) <= .02 for s in (.25, .5, .75)])
    return k0, float(a), float(b)


def part(job):
    kind, i, s, L = job
    S = Spectrum("Fe_II", Q.nist())
    g = gen("Fe_II", 95, i, kind == "clumped")
    lam = S.rates(g, LISTS // PARTS, s, L, S.cells) if kind == "clumped" else np.tile(S.envelope, (LISTS // PARTS, 1))
    out = []
    for r in lam:
        n = g.poisson(r)
        out.append(kept(np.sort(S.lo + S.cell * (np.repeat(np.arange(S.cells), n) + g.random(n.sum())))))
    return kind, out


if __name__ == "__main__":
    S = Spectrum("Fe_II", Q.nist())
    S.tune()
    o = {"Fe II": dict(zip(("k", "share of bin numbers", "share of shifts"), kept(np.log(Q.nist())))), "clump strength and range": S.cox[:2]}
    with ProcessPoolExecutor(3) as ex:
        R = list(ex.map(part, [(k, i, *S.cox[:2]) for k in ("clumped", "independent") for i in range(PARTS)]))
    for kind in ("clumped", "independent"):
        x = np.array([v for k, p in R if k == kind for v in p])
        o[kind] = dict(lists=len(x), keep_at_least_80_percent=float((x[:, 1] >= .8).mean()), keep_all=float((x[:, 1] == 1).mean()), mean_share=float(x[:, 1].mean()), keep_all_shifts=float((x[:, 2] == 1).mean()))
    (CR / "results" / "stable.json").write_text(json.dumps(o, indent=1) + "\n")
    print(json.dumps(o, indent=1))
