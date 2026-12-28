"""Harmonic selection audit (PROTOCOL_HARMONICS.md C to F). Writes harmonics.json."""
import csv
import json
import os
import re

os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
from scipy.stats import chi2

from core import *  # noqa: F403
from relations import atom, holm
from run import ionization

KSTAR = 4 * np.pi / np.log(1.5)
LO, HI, FLOOR = 5.0, 80.0, 0.01
K0 = np.geomspace(5, 80, 1387)  # 0.2% steps
FAMILIES = {
    "full map": sorted({n / j for n in range(1, 124) for j in range(1, 7) if n >= j}),
    "harmonics": list(range(1, 124)),
    "subharmonics": [1 / j for j in range(1, 7)],
    "odd": list(range(1, 124, 2)),
    "even": list(range(2, 124, 2)),
    "half-integer": [n + 0.5 for n in range(124)],
}


def levels(h, k0):
    v = k0 * np.asarray(h, float)
    return v[(v > LO) & (v < HI)]


def logscore(k, sig, lev):
    """ln density of each k relative to uniform on (5, 80). k [..., n], sig [n]."""
    if len(lev) == 0:
        return np.full(np.shape(k), np.log(FLOOR))
    z = (np.asarray(k)[..., None] - lev) / sig[:, None]
    d = (np.exp(-z * z / 2) / (sig[:, None] * np.sqrt(2 * np.pi))).mean(-1)
    return np.log(FLOOR + (1 - FLOOR) * d * (HI - LO))


class Table:
    """Score of every (family, k0) at any k, precomputed on a fine k axis for each spectrum's sigma."""

    def __init__(self, sig):
        self.sig = np.asarray(sig, float)
        self.ax = np.arange(LO, HI + .001, 0.05)
        self.t = {}
        for f, h in FAMILIES.items():
            self.t[f] = np.stack([logscore(np.repeat(self.ax[:, None], len(self.sig), 1), self.sig, levels(h, a)) for a in K0]).astype(np.float32)

    def cells(self, k):
        return np.clip(np.rint((np.asarray(k) - LO) / 0.05).astype(int), 0, len(self.ax) - 1)

    def per_spectrum(self, f, k):
        """[k0, spectra] for one set of frequencies."""
        return self.t[f][:, self.cells(k), np.arange(len(self.sig))]

    def best(self, k):
        out = {}
        for f in FAMILIES:
            s = self.per_spectrum(f, k).sum(1)
            out[f] = (float(s.max()), float(K0[s.argmax()]))
        return out

    def loo(self, k):
        """Held-out score: family and k0 chosen from the other spectra."""
        c = np.concatenate([self.per_spectrum(f, k) for f in FAMILIES])
        tot = c.sum(1)
        return np.array([c[(tot - c[:, i]).argmax(), i] for i in range(len(self.sig))])


def regress_loo(X, k):
    """Held-out score of a line in one property, the property chosen from the training spectra."""
    n = len(k)
    out = np.empty(n)
    for i in range(n):
        m = np.arange(n) != i
        best = (np.inf,)
        for x in X.values():
            if np.ptp(x[m]) == 0:
                continue
            c = np.polyfit(x[m], k[m], 1)
            rss = ((k[m] - np.polyval(c, x[m])) ** 2).sum()
            if rss < best[0]:
                best = (rss, np.polyval(c, x[i]))
        sd = max(np.sqrt(best[0] / max(n - 3, 1)), 1.0)
        out[i] = logscore(np.array([k[i]]), np.array([sd]), np.array([best[1]]))[0]
    return out


def draw_null(names, g, T):
    """Frequencies above 5 from each spectrum's own Cox simulations."""
    out = []
    for n in names:
        v = np.load(HERE / "results" / f"{n}.npz")["k_null"].astype(float)
        out.append(g.choice(v[v > LO], T))
    return np.array(out).T


def harmonic_test(names, k, sig, T=10000, stream=0, power=True):
    g = etv.rng_for(980 + stream, 0)
    tab = Table(sig)
    obs = tab.best(k)
    N = draw_null(names, g, T)
    s = np.stack([sum(tab.t[f][:, tab.cells(N[:, i]), i] for i in range(len(names))).max(0) for f in FAMILIES], 1)
    top = max(obs, key=lambda f: obs[f][0])
    out = dict(spectra=names, best_family=top, families={f: dict(score=v[0], k0=v[1], levels=int(len(levels(FAMILIES[f], v[1]))),
               p=float(((s[:, i] >= v[0]).sum() + 1) / (T + 1)), null_median=float(np.median(s[:, i]))) for i, (f, v) in enumerate(obs.items())},
               p_global=float(((s.max(1) >= obs[top][0]).sum() + 1) / (T + 1)))
    out["at_kstar"] = {f: float(logscore(k, sig, levels(h, KSTAR)).sum()) for f, h in FAMILIES.items()}
    at = {f: logscore(N, sig, levels(h, KSTAR)).sum(1) for f, h in FAMILIES.items()}
    out["at_kstar_p"] = {f: float(((at[f] >= v).sum() + 1) / (T + 1)) for f, v in out["at_kstar"].items()}
    m = out["families"][top]["levels"]
    lev = np.sort(g.uniform(LO, HI, (1000, m)), 1)
    r = np.array([logscore(k, sig, v).sum() for v in lev])
    out["generic"] = dict(levels=m, share_beaten_fixed=float((obs[top][0] > r).mean()))
    # the same freedom as the map: a random pattern of h in ratio form, its scale k0 also optimized
    h0 = np.array(FAMILIES[top], float)
    span = (h0.min(), min(h0.max(), HI / LO))
    nh = int(((h0 >= span[0]) & (h0 <= span[1])).sum())
    best = []
    for _ in range(1000):
        h = g.uniform(*span, nh) if span[1] > span[0] else h0
        best.append(max(logscore(k, sig, levels(h, a)).sum() for a in K0[::4]))
    out["generic"]["share_beaten_scaled"] = float((obs[top][0] > np.array(best)).mean())
    if power:
        crit = np.quantile(s.max(1), .99)
        out["power"] = {}
        for f, h in FAMILIES.items():
            hit, R = 0, 300
            for _ in range(R):
                lv = []
                while len(lv) < 2:
                    lv = levels(h, g.uniform(5, 40))
                kk = np.clip(g.choice(lv, len(names)) + g.normal(0, sig), LO, HI)
                hit += max(v[0] for v in tab.best(kk).values()) >= crit
            out["power"][f] = hit / R
    return out, tab, N


def term(level):
    m = re.match(r"(\d+)\[?([A-Z])", level)
    return (int(m[1]), "SPDFGHIKLMN".index(m[2])) if m and m[2] in "SPDFGHIKLMN" else (np.nan, np.nan)


def rerun(name, res, sims=100000):
    """Free-frequency p with more simulations, for spectra near the registered threshold."""
    S = setup(load(name))
    _, s, L = res["cox_settings"][0]
    sc, hit = etv.Scanner(S.res[1].ell), 0
    for b in range(sims // 1000):
        Y = cox160(S, etv.rng_for(990 + int.from_bytes(name.encode(), "big"), b), 1000, s, L)
        hit += int((scan(sc, Y, etv.baseline_of(Y))[0] >= res["observed"]["maxD"]).sum())
    return (hit + 1) / (sims + 1)


def main():
    info = ionization()
    R = {p.stem: json.loads(p.read_text()) for p in sorted((HERE / "results").glob("*.json"))}
    U = {p.stem: json.loads(p.read_text()) for p in sorted((HERE / "audit").glob("*.json"))}
    assert set(R) == set(U) and len(R) == 79
    order = sorted(R, key=lambda n: (info[n]["Z"], info[n]["charge"]))
    out = dict(k_star=KSTAR, stable=[n for n in order if U[n]["stable"]])
    prof = {n: U[n]["bins"][1]["sigma_k"] for n in R}
    cox = {n: (R[n]["ci68"]["k"][1] - R[n]["ci68"]["k"][0]) / 2 for n in R}

    # C. registered prediction
    new = [n for n in order if n not in FIRST17]
    thr = 0.05 / (2 * len(new))
    pf = {n: R[n]["cox"]["p"]["maxD"] for n in R}
    out["reruns"] = {}
    for n in new:
        if pf[n] <= .002:
            out["reruns"][n] = pf[n] = rerun(n, R[n])
    rows = {}
    for n in order:
        z = (R[n]["k"] - KSTAR) / prof[n]
        rows[n] = dict(new=n in new, stable=U[n]["stable"], k=R[n]["k"], sigma_k=prof[n], z=float(z), agrees=bool(abs(z) <= 2), p_free=pf[n],
                       p_fixed=R[n]["cox"]["p"]["D_wct"], significant=bool(pf[n] < thr), eligible=bool(n in new and U[n]["stable"] and pf[n] < thr))
    el = [n for n in new if rows[n]["eligible"]]
    out["cle8"] = dict(threshold=thr, new_spectra=len(new), eligible=el, supports=[n for n in el if rows[n]["agrees"]],
                       refutes=[n for n in el if not rows[n]["agrees"]], rows=rows)
    fisher = lambda p: float(chi2.sf(-2 * np.log(p).sum(), 2 * len(p)))
    for lab, q in (("free", "maxD"), ("fixed", "D_wct"), ("holdout", "T4")):
        for grp, ns in (("all", order), ("new", new)):
            p = np.array([R[n]["cox"]["p"][q] for n in ns])
            out["cle8"][f"{lab}_{grp}"] = dict(min_p=float(p.min()), at=ns[int(p.argmin())], bonferroni=float(min(1, p.min() * len(p))), fisher=fisher(p), below_05=int((p < .05).sum()), n=len(p))

    # D and E
    st = out["stable"]
    k = np.array([R[n]["k"] for n in st])
    sig = np.array([max(prof[n], cox[n]) for n in st])
    out["harmonic"], tab, N = harmonic_test(st, k, sig)
    out["harmonic"]["sigma"] = sig.tolist()
    ps = np.array([prof[n] for n in st])
    out["harmonic_profile_sigma"] = harmonic_test(st, k, ps, 4000, 1, False)[0]
    A = [n for n in order if R[n]["tier"] == "A" and R[n]["k"] > LO]
    out["harmonic_tierA"] = harmonic_test(A, np.array([R[n]["k"] for n in A]), np.array([max(prof[n], cox[n]) for n in A]), 4000, 2, False)[0]

    def props(names):
        c = []
        for n in names:
            a = atom(n, info)
            a["multiplicity"], a["ground_L"] = term(info[n]["level"])
            c.append(a)
        X = {q: np.array([v[q] for v in c], float) for q in c[0]}
        return {q: v for q, v in X.items() if np.isfinite(v).all()}
    X = props(st)
    g = etv.rng_for(985, 0)
    h2 = lambda v: logscore(v, sig, np.array([KSTAR])).sum(-1)
    T = 1000
    out["models"] = {}
    for lab, f, null in (("H2 frozen recurrence", h2, h2(N)), ("H3 harmonic family", lambda v: tab.loo(v).sum(), None), ("H4 one property", lambda v: regress_loo(X, v).sum(), None)):
        null = np.array([f(v) for v in N[:T]]) if null is None else null
        o = float(f(k))
        out["models"][lab] = dict(score=o, null_median=float(np.median(null)), p=float(((null >= o).sum() + 1) / (len(null) + 1)))
    out["properties_used"] = list(X)

    # selection rules: best k by delta J
    from run import groups
    out["delta_J"] = {}
    for n in st:
        L = load(n)
        S = setup(L)
        r = S.res[1]
        d = {}
        for a, m in groups(L).items():
            if a.startswith("delta"):
                y = bin160(S.ell[m], S)
                d[a] = float(KG[scan(etv.Scanner(r.ell), y, etv.baseline_of(y))[1][0]])
        out["delta_J"][n] = d

    # correction ledger for the published expanded survey
    led = []
    for n in FIRST17:
        o = json.loads((HERE.parent / "expanded_spectra" / "results" / f"{n}.json").read_text())
        led.append(dict(spectrum=n, float32_nonfinite_cox_160=U[n]["bins"][1]["float32_nonfinite"], published_cox_p=o["cox"]["p_any"][1], corrected_cox_p=R[n]["cox"]["p"]["maxD"],
                        published_poisson_p=o["poisson"]["p_any"][1], corrected_poisson_p=R[n]["poisson"]["p"]["maxD"], published_k=o["best_k"][1], corrected_k=R[n]["k"]))
    out["ledger"] = led

    # F. classification
    H, M = out["harmonic"], out["models"]
    prim = json.loads((HERE / "summary.json").read_text())["supported"]
    if H["p_global"] < .01 and H["generic"]["share_beaten_scaled"] >= .95 and M["H3 harmonic family"]["score"] > 0:
        c = "HARMONIC_FAMILIES_SUPPORTED"
    elif out["cle8"]["supports"] and not out["cle8"]["refutes"]:
        c = "GEOMETRIC_RECURRENCE_SUPPORTED"
    elif prim:
        c = "SYSTEM_SPECIFIC_SPECTRAL_STRUCTURE"
    elif min(H["power"]["full map"], H["power"]["harmonics"]) >= .8:
        c = "NO_REPRODUCIBLE_ORGANIZATION"
    else:
        c = "INSUFFICIENT_EVIDENCE"
    out["classification"] = c
    out["physical_rule_note"] = "H4 passes p < 0.01 but has no derivation" if M["H4 one property"]["p"] < .01 else "H4 does not pass"
    (HERE / "harmonics.json").write_text(json.dumps(out, indent=1) + "\n")

    with open(HERE / "inventory.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow("spectrum element Z charge electrons ground_configuration ground_level tier previously_scanned lines k_120 k_160 k_200 stable sigma_k_profile k_lo68 k_hi68 lambda R phase_rad_at_20000 phase_deg_at_20000 phase_displacement amplitude p_free_cox p_free_holm p_holdout_cox p_holdout_holm_tierA p_phase_cox p_fixed_kstar_cox p_free_poisson p_free_complete p_holdout_poisson p_holdout_complete power_holdout".split())
        hf = dict(zip(order, holm([pf[n] for n in order])))
        SM = json.loads((HERE / "summary.json").read_text())["primary"]
        for n in order:
            r, i, b = R[n], info[n], [q["k"] for q in U[n]["bins"]]
            c = r["cox"]["p"]
            w.writerow([n.replace("_", " "), n.split("_")[0], i["Z"], i["charge"], i["Z"] - i["charge"], i["conf"].replace("Ar]", "[Ar]").replace("Xe]", "[Xe]").replace("Kr]", "[Kr]").replace("Rn]", "[Rn]").replace("Ne]", "[Ne]"), i["level"], r["tier"], n in FIRST17, r["lines"],
                        *[f"{v:.3f}" for v in b], U[n]["stable"], f"{prof[n]:.3f}", *[f"{v:.3f}" for v in r["ci68"]["k"]], f"{np.exp(2 * np.pi / r['k']):.6g}", f"{np.exp(4 * np.pi / r['k']):.6g}",
                        f"{r['phase']['mid']['phi']:.4f}", f"{np.degrees(r['phase']['mid']['phi']):.1f}", f"{r['phase']['mid']['displacement']:.5g}", f"{r['A']:.4f}", f"{pf[n]:.3g}", f"{hf[n]:.3g}", f"{c['T4']:.3g}",
                        f"{SM[n]['holm']:.3g}" if n in SM else "", f"{c['C4']:.3g}", f"{c['D_wct']:.3g}", f"{r['poisson']['p']['maxD']:.3g}", f"{r['complete']['p']['maxD']:.3g}", f"{r['poisson']['p']['T4']:.3g}", f"{r['complete']['p']['T4']:.3g}", f"{r['power_T4']['0.26']['p<0.05']:.2f}"])
    return out


if __name__ == "__main__":
    o = main()
    print(o["classification"], "| stable:", o["stable"], "| H_CLE8 eligible:", o["cle8"]["eligible"])
