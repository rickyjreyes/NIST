"""Cross-spectrum tests (PROTOCOL.md sections 3, 5, 6 and 8). Reads results/, writes summary.json."""
import json
import re

import numpy as np
from scipy.stats import chi2, rankdata

from core import *  # noqa: F403
from run import ionization

R = HERE / "results"
N_PERM = 20000
RATIOS = sorted({p / q for p in range(1, 5) for q in range(1, 5) if np.gcd(p, q) == 1})
TORUS_N = sorted({a * a + 2 * b * b for a in range(5) for b in range(4)} - {0})
TORUS_N = [n for n in TORUS_N if n <= 12]


def torus_family():
    """k = 2 pi / ln sqrt(N'/N) for consecutive N <= 12, inside the scanned range."""
    k = {2 * np.pi / (0.5 * np.log(b / a)): f"{b}/{a}" for a, b in zip(TORUS_N, TORUS_N[1:])}
    out = {}
    for v, lab in k.items():
        if v <= KG[-1] and not any(abs(v - o) < 1e-9 for o in out):
            out[v] = lab
    return dict(sorted(out.items()))


def holm(p):
    p = np.asarray(p, float)
    o = np.argsort(p)
    adj = np.empty(len(p))
    adj[o] = np.minimum(1, np.maximum.accumulate(p[o] * (len(p) - np.arange(len(p)))))
    return adj


def atom(name, info):
    w = info[name]
    sh = [(int(n), l, int(c or 1)) for n, l, c in re.findall(r"(\d)([spdfg])(\d*)", w["conf"])]
    j = re.search(r"<([\d/]+)>", w["level"]) or re.search(r"[A-Z]\*?(\d+(?:/\d+)?)$", w["level"])
    j = [float(x) for x in j[1].split("/")] if j else [np.nan]
    return dict(Z=w["Z"], charge=w["charge"], electrons=w["Z"] - w["charge"], ionization_energy=w["ie"],
                df_electrons=sum(c for _, l, c in sh if l in "df"), valence_n=max(n for n, _, _ in sh),
                ground_J=j[0] / (j[1] if len(j) > 1 else 1))


def pairs_matching(K):
    """Number of pairs with k_i/k_j within 1% of a small-integer ratio; K [..., spectra]."""
    i, j = np.triu_indices(K.shape[-1], 1)
    q = K[..., i] / K[..., j]
    return sum((np.abs(q / r - 1) < .01) for r in RATIOS).sum(-1)


def main():
    info = ionization()
    res = {p.stem: json.loads(p.read_text()) for p in sorted(R.glob("*.json"))}
    A = sorted((n for n in res if res[n]["tier"] == "A"), key=lambda n: (info[n]["Z"], info[n]["charge"]))
    out = dict(tier_A=A, tier_B=[n for n in res if res[n]["tier"] == "B"])
    p = np.array([res[n]["cox"]["p"]["T4"] for n in A])
    out["primary"] = {n: dict(p=float(a), holm=float(b)) for n, a, b in zip(A, p, holm(p))}
    out["supported"] = [n for n in A if out["primary"][n]["holm"] < .05]
    # global: are the primary p-values as a set smaller than uniform? (Fisher; spectra are separate data)
    out["fisher_T4"] = float(chi2.sf(-2 * np.log(p).sum(), 2 * len(p)))
    out["n_T4_below_0.05"] = int((p < .05).sum())

    g = etv.rng_for(900, 0)
    k = np.array([res[n]["k"] for n in A])
    amp = np.array([res[n]["A"] for n in A])
    phi_ie = np.array([res[n]["phase"]["ionization"]["phi"] for n in A])
    lines = {n: load(n) for n in A}
    cov = [atom(n, info) for n in A]
    X = {c: np.array([v[c] for v in cov], float) for c in cov[0]}
    X["median_wavenumber"] = np.array([np.median(lines[n].wavenumber_cm) for n in A])
    X["spread_ln_x"] = np.array([lines[n].ell.std() for n in A])
    X["lines"] = np.array([len(lines[n]) for n in A], float)

    # 5. correlations
    perm = np.array([g.permutation(len(A)) for _ in range(N_PERM)])
    tests = {}
    z = lambda v: (v - v.mean(-1, keepdims=True)) / v.std(-1, keepdims=True)
    for c, x in X.items():
        ok = np.isfinite(x)
        assert ok.all(), c
        rx = z(rankdata(x))
        for lab, y in (("k", k), ("A", amp)):
            ry = z(rankdata(y))
            r, rp = (rx * ry).mean(), (rx * ry[perm]).mean(1)
            tests[f"{lab} ~ {c}"] = dict(stat=float(r), p=float(((np.abs(rp) >= abs(r) - 1e-12).sum() + 1) / (N_PERM + 1)))
        C, Sn = z(np.cos(phi_ie)), z(np.sin(phi_ie))
        rcs = (C * Sn).mean()
        f = lambda a, b: (a * a + b * b - 2 * a * b * rcs) / (1 - rcs ** 2)
        r = f((rx * C).mean(), (rx * Sn).mean())
        rp = f((rx * C[perm]).mean(1), (rx * Sn[perm]).mean(1))
        tests[f"phase ~ {c}"] = dict(stat=float(np.sqrt(r)), p=float(((rp >= r - 1e-12).sum() + 1) / (N_PERM + 1)))
    for t, h in zip(tests.values(), holm([t["p"] for t in tests.values()])):
        t["holm"] = float(h)
    out["correlations"] = tests

    i, j = np.triu_indices(len(A), 1)
    el = [n.split("_")[0] for n in A]
    rel = {"same_element": [(a, b) for a, b in zip(i, j) if el[a] == el[b]],
           "isoelectronic": [(a, b) for a, b in zip(i, j) if X["electrons"][a] == X["electrons"][b]]}
    out["pairs"] = {}
    for lab, pr in rel.items():
        a, b = np.array(pr).T
        d = np.abs(k[a] - k[b]).mean()
        dp = np.abs(k[perm][:, a] - k[perm][:, b]).mean(1)
        rows = []
        for u, v in pr:
            U, V = res[A[u]], res[A[v]]
            sd = np.hypot(*[np.diff(q["ci68"]["k"])[0] / 2 for q in (U, V)])
            rows.append(dict(a=A[u], b=A[v], dk=float(k[v] - k[u]), dk_sigma=float(abs(k[v] - k[u]) / sd),
                             dphi_mid=float(wrap(V["phase"]["mid"]["phi"] - U["phase"]["mid"]["phi"])),
                             dphi_ionization=float(wrap(V["phase"]["ionization"]["phi"] - U["phase"]["ionization"]["phi"]))))
        out["pairs"][lab] = dict(mean_abs_dk=float(d), p=float(((dp <= d + 1e-12).sum() + 1) / (N_PERM + 1)), rows=rows)

    # 6. harmonic pairs and torus, against k found in Cox simulations of the same spectra
    K = np.array([np.load(R / f"{n}.npz")["k_null"][:10000] for n in A]).T.astype(float)
    n = int(pairs_matching(k))
    nn = pairs_matching(K)
    out["harmonic_pairs"] = dict(matching=n, pairs=len(i), expected=float(nn.mean()), p=float(((nn >= n).sum() + 1) / (len(nn) + 1)),
                                 list=[dict(a=A[a], b=A[b], ratio=float(k[a] / k[b]), nearest=float(min(RATIOS, key=lambda r: abs(k[a] / k[b] / r - 1))))
                                       for a, b in zip(i, j) if min(abs(k[a] / k[b] / r - 1) for r in RATIOS) < .01])
    fam = torus_family()
    F = np.array(list(fam))
    dist = lambda v: np.abs(v[..., None] - F).min(-1)
    out["torus"] = dict(family={f"sqrt({b})": float(a) for a, b in fam.items()},
                        nearest={n: dict(k=float(v), nearest=float(F[np.abs(F - v).argmin()]), distance=float(d)) for n, v, d in zip(A, k, dist(k))})
    for lab, m in (("all", np.ones(len(A), bool)), ("without_Fe_II", np.array([n != "Fe_II" for n in A]))):
        d, dn = dist(k[m]).mean(), dist(K[:, m]).mean(1)
        out["torus"][lab] = dict(mean_distance=float(d), expected=float(dn.mean()), p=float(((dn <= d).sum() + 1) / (len(dn) + 1)))
    pw = np.array([res[n]["cox"]["p"]["D_wct"] for n in A])
    pg = np.array([res[n]["cox"]["p"]["D_gw"] for n in A])
    out["sqrt_3_2"] = dict(k=float(K_WCT), p={n: dict(p=float(a), holm=float(b)) for n, a, b in zip(A, pw, holm(pw))})
    f = res["Fe_II"]
    out["sqrt_3_2"]["Fe_II"] = dict(k=f["k"], ci68=f["ci68"]["k"], ci95=f["ci68"]["k95"], inside68=bool(f["ci68"]["k"][0] <= K_WCT <= f["ci68"]["k"][1]),
                                    dD_loss=f["observed"]["maxD"] - f["observed"]["D_wct"])

    # 8. gravitational-wave values
    phi_gw = -1.0982350914698238
    d = wrap(phi_ie - phi_gw)
    v = np.cos(d).mean()
    vn = np.cos(g.uniform(0, 2 * np.pi, (N_PERM, len(A)))).mean(1)
    out["gravitational"] = dict(phi_this_convention=phi_gw, crest_solar_masses=float(np.exp(-phi_gw / K_GW)), V=float(v),
                                p=float(((vn >= v).sum() + 1) / (N_PERM + 1)),
                                k97={n: dict(p=float(a), holm=float(b)) for n, a, b in zip(A, pg, holm(pg))})

    # 4.6 agreement of phases inside each group family
    out["phase_groups"] = {}
    for n in res:
        fam_ = {}
        for lab in ("reference", "lower", "delta J"):
            v = [(w[0], w[2]) for a, w in res[n]["variants"].items() if a.startswith(lab)]
            if len(v) > 1:
                a, s = np.array(v).T
                w = 1 / s ** 2
                m = np.angle((w * np.exp(1j * a)).sum())
                q = float((w * wrap(a - m) ** 2).sum())
                fam_[lab] = dict(groups=len(v), coherence=float(abs((w * np.exp(1j * a)).sum()) / w.sum()), chi2=q, p_same=float(chi2.sf(q, len(v) - 1)))
        out["phase_groups"][n] = fam_
    (HERE / "summary.json").write_text(json.dumps(out, indent=1) + "\n")
    return out


if __name__ == "__main__":
    o = main()
    print("supported:", o["supported"], "| T4 < 0.05:", o["n_T4_below_0.05"], "of", len(o["tier_A"]), "| Fisher", o["fisher_T4"])
