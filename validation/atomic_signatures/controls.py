"""Post-hoc controls, added after the frozen tests were read (see REPORT.md): python controls.py. Writes controls.json.

1. The fixed-frequency test at k* repeated at every k, to see whether k* is special.
2. The frozen-recurrence score of stable spectra without the 17 seen before.
3. Whether the excess comes from lists that share one source, and whether phases align at Fe II's k.
"""
import json
from concurrent.futures import ProcessPoolExecutor
from os import environ

environ.setdefault("OMP_NUM_THREADS", "1")
environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
from scipy.stats import chi2

from core import *  # noqa: F403

KSTAR = 4 * np.pi / np.log(1.5)
N = 4000
STEP = 5


def pcurve(name):
    """Cox p-value of the fixed-k statistic at every k."""
    r0 = json.loads((HERE / "results" / f"{name}.json").read_text())
    S = setup(load(name))
    r, sc = S.res[1], etv.Scanner(S.res[1].ell)
    _, s, L = r0["cox_settings"][0]
    obs = scan(sc, r.y, r.baseline, curves=True)[3][0]
    n, keep = np.zeros(len(KG)), []
    for b in range(N // 500):
        Y = cox160(S, etv.rng_for(995 + int.from_bytes(name.encode(), "big"), b), 500, s, L)
        D = scan(sc, Y, etv.baseline_of(Y), curves=True)[3]
        n += (D >= obs).sum(0)
        keep.append(D[:, ::STEP].astype(np.float32))
    # -2 ln p of every simulation at every STEP-th k, ranked among the simulations themselves
    D = np.concatenate(keep)
    r = N - D.argsort(0).argsort(0)
    return name, (n + 1) / (N + 1), (-2 * np.log(r / (N + 1))).astype(np.float32)


def main():
    H = json.loads((HERE / "harmonics.json").read_text())
    names = [p.stem for p in sorted((HERE / "results").glob("*.json"))]
    with ProcessPoolExecutor() as ex:
        P, F, F_new = {}, 0, 0
        for n, p, f in ex.map(pcurve, names):
            P[n], F = p, F + f
            if n not in FIRST17:
                F_new = F_new + f
    new = [n for n in names if n not in FIRST17]
    ok = (KG >= 5) & (KG <= 79)
    i = int(np.abs(KG - KSTAR).argmin())
    out = dict(sims=N, note="post hoc")
    for lab, ns, sim in (("new", new, F_new), ("all", names, F)):
        f = -2 * np.log([P[n] for n in ns]).sum(0)
        low = (np.array([P[n] for n in ns]) < .05).sum(0)
        peaks = [j for j in range(1, len(KG) - 1) if ok[j] and f[j] == f[max(0, j - 25):j + 26].max()]
        g5, w = ok[::STEP], (np.abs(KG - KSTAR) <= .5)[::STEP]
        glob = lambda m: float(((sim[:, m].max(1) >= f[::STEP][m].max()).sum() + 1) / (N + 1))
        out[lab] = dict(n=len(ns), p_highest_peak_any_k=glob(g5), p_highest_peak_within_half_of_kstar=glob(w), fisher_p_at_kstar=float(chi2.sf(f[i], 2 * len(ns))), below_05_at_kstar=int(low[i]), mean_below_05_over_k=float(low[ok].mean()),
                        median_fisher_p_over_k=float(chi2.sf(np.median(f[ok]), 2 * len(ns))), share_of_k_at_least_as_extreme=float((f[ok] >= f[i]).mean()),
                        strongest=[dict(k=float(KG[j]), fisher_p=float(chi2.sf(f[j], 2 * len(ns))), below_05=int(low[j])) for j in sorted(peaks, key=lambda j: -f[j])[:8]],
                        curve=dict(k=KG[ok][::5].tolist(), fisher_p=chi2.sf(f[ok][::5], 2 * len(ns)).tolist()))
    out["lowest_at_kstar_new"] = sorted([(float(P[n][i]), n) for n in new])[:10]
    from harmonics import draw_null, logscore
    st = [n for n in H["stable"] if n not in FIRST17]
    j = [H["stable"].index(n) for n in st]
    sig = np.array(H["harmonic"]["sigma"])[j]
    k = np.array([H["cle8"]["rows"][n]["k"] for n in st])
    D = draw_null(st, etv.rng_for(996, 0), 10000)
    f = lambda v, h: logscore(v, sig, KSTAR * np.array(h)).sum(-1)
    out["stable_new_at_kstar"] = {lab: dict(score=float(f(k, h)), p=float(((f(D, h) >= f(k, h)).sum() + 1) / 10001)) for lab, h in (("k*", [1.]), ("k* and 2k*", [1., 2.]))}
    out["stable_new_at_kstar"]["n"] = len(st)
    # is any 5-wide bin of the stable frequencies overfull?
    st = H["stable"]
    b = np.linspace(5, 80, 16)
    D = draw_null(st, etv.rng_for(998, 0), 10000)
    hn = np.stack([np.histogram(v, b)[0] for v in D])
    ho = np.histogram([H["cle8"]["rows"][n]["k"] for n in st], b)[0]
    tail = lambda h: np.array([(hn[:, i] >= h[i]).mean() for i in range(15)]).min()
    out["histogram"] = dict(count_30_35=int(ho[5]), p_bin=float((hn[:, 5] >= ho[5]).mean()), p_any_bin=float((np.array([tail(h) for h in hn[:2000]]) <= tail(ho)).mean()))
    # shared source: L3475 is the main reference of many heavy-element lists; do those carry the excess, and do phases align?
    main_ref = {n: (lambda v: v.index[0] if len(v) else "")(load(n)["line_ref"].fillna("").astype(str).str.split(",").str[0].value_counts()) for n in new}
    old_survey = [n for n in new if main_ref[n] == "L3475"]
    j31 = int(np.abs(KG - etv.K_REF).argmin())
    out["source"] = {}
    for lab, ns in (("L3475", old_survey), ("other references", [n for n in new if n not in old_survey])):
        ph = []
        for n in ns:
            r = setup(load(n)).res[1]
            c, s, *_ = fit(r.y, r.baseline, r.ell, etv.K_REF)
            ph.append(phase_at(phi_of(c, s)[0], etv.K_REF, X_MID))
        z = np.exp(1j * np.array(ph))
        R = abs(z.mean())
        g = etv.rng_for(997, len(ns))
        sim = np.abs(np.exp(1j * g.uniform(0, 2 * np.pi, (100000, len(ns)))).mean(1))
        out["source"][lab] = dict(n=len(ns), spectra=ns, resultant=float(R), rayleigh_p=float(((sim >= R).sum() + 1) / 100001), mean_phase=float(np.angle(z.mean())),
                                  **{f"fisher_p_{a}": float(chi2.sf(-2 * np.log([P[n][q] for n in ns]).sum(), 2 * len(ns))) for a, q in (("k_star", i), ("k_31.33", j31))},
                                  phases={n: float(v) for n, v in zip(ns, ph)})
    (HERE / "controls.json").write_text(json.dumps(out, indent=1) + "\n")
    return out


if __name__ == "__main__":
    o = main()
    for a in ("new", "all"):
        print(a, {k: v for k, v in o[a].items() if k != "curve"})
    print(o["lowest_at_kstar_new"], o["stable_new_at_kstar"], o["histogram"])
    print(o["source"])
