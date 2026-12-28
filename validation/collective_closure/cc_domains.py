"""Atoms, black holes, CMS and LHCb on the same scale u = k ln x (PROTOCOL.md, A6 and A7).

python cc_domains.py collect <wct-cms clone> <lhc clone>   -> data/cms.csv, data/lhcb.csv
python cc_domains.py                                       -> domains.csv, results/domains.json"""
import json
import sys

import cc_gw as G
import cc_population as P
from cc_gw import DATA
from cc_law import CC, NEAR, OLD, PC, RES, np, pd

M = np.arange(1, 5)
K_CMS, K_LHCB = 7.025825825825827, 7.61054  # frozen in those studies; LHCb in ln q^2
CONSTANTS = {"2 (and 1/2)": 2., "3": 3., "sqrt 2": 2 ** .5, "sqrt 3": 3 ** .5, "sqrt(3/2)": 1.5 ** .5, "sqrt 6": 6 ** .5, "6": 6., "pi": np.pi, "eta": G.ETA, "2 eta": 2 * G.ETA}
BASES = {"9.7000 (GWTC)": 9.7, "9.7632 (merger, 2 eta)": 2 * np.pi / np.log(2 * G.ETA), "9.0647 (factor 2)": 2 * np.pi / np.log(2), "7.0134 (sqrt 6)": 2 * np.pi / np.log(6 ** .5), "15.4962 (3/2)": 2 * np.pi / np.log(1.5)}


def collect(cms, lhc):
    T = []
    for n in ("H1", "H2", "G1", "G2"):
        q = pd.read_csv(f"{cms}/audit/2026-09-06/baseline/{n}/spectrum.csv")
        T.append(q[q.analysis_mask > 0].assign(set=n, x=lambda d: np.log(d.mass_center))[["set", "x", "count", "background"]])
    pd.concat(T).to_csv(DATA / "cms.csv", index=False, float_format="%.7g")
    q = pd.read_csv(f"{lhc}/lhcb_wct_analysis_kit/outputs_charm_trimmed_control/charm_trimmed_sideband_bins.csv")
    q[["ell", "N_signal", "N_side"]].to_csv(DATA / "lhcb.csv", index=False, float_format="%.7g")


def vector(c):
    """Harmonics 2 to 4 relative to the fundamental, independent of the origin of ln x"""
    return (c / np.abs(c[0]) * np.exp(-1j * np.angle(c[0]) * M))[1:]


def notes_binned(x, y, b, k):
    return np.array([((y - b) * np.exp(1j * m * k * x)).sum() for m in M]) / y.sum()


def smooth(x, y, h):
    w = np.exp(-(x[:, None] - x[None]) ** 2 / (2 * h * h))
    return (w * y).sum(1) / w.sum(1)


def likeness(v, Q):
    """Real part of the normalized scalar product with every row"""
    return (Q @ v.conj()).real / np.sqrt((np.abs(Q) ** 2).sum(1) * (np.abs(v) ** 2).sum())


def halves(f):
    a, b = f
    return dict(lower=2 * float(np.abs(a)), upper=2 * float(np.abs(b)), phase_step=float(np.angle(b / a)))


def main():
    from pc_ratios import holm
    S = pd.read_csv(PC / "spectra.csv")
    A = np.stack([S[f"r{m}"] * np.exp(1j * S[f"psi{m}"]) for m in M[1:]], 1)
    null = {kind: [np.load(OLD / f"null_{kind}_{i}.npz") for i in range(20)] for kind in ("cox", "clusters")}
    NK = {a: [z["k"] for z in b] for a, b in null.items()}
    NH = {a: [z["harmonics"] for z in b] for a, b in null.items()}
    E = pd.read_csv(DATA / "events.csv")
    l = np.log(E.M_chirp.to_numpy())
    D = {}
    gw = lambda v: np.array([np.exp(1j * m * G.K * v).mean() * (1 - np.exp(-(m * G.K * P.H) ** 2 / 2)) for m in M])
    D["GWTC"] = (G.K, gw(l), len(l), np.ptp(l[l > P.CUT]))
    C = pd.read_csv(DATA / "cms.csv")
    cms = {n: notes_binned(d.x.to_numpy(), d["count"].to_numpy(float), d.background.to_numpy(), K_CMS) for n, d in C.groupby("set")}
    pooled = C.groupby("x", as_index=False)[["count", "background"]].sum()
    D["CMS"] = (K_CMS, notes_binned(pooled.x.to_numpy(), pooled["count"].to_numpy(float), pooled.background.to_numpy(), K_CMS), int(pooled["count"].sum()), np.ptp(pooled.x))
    L = pd.read_csv(DATA / "lhcb.csv")
    x, y = L.ell.to_numpy(), L.N_signal.to_numpy(float)
    D["LHCb"] = (K_LHCB, notes_binned(x, y, smooth(x, y, P.H * G.K / K_LHCB), K_LHCB), int(y.sum()), np.ptp(x))
    D["Fe II"] = (float(S.k[S.spectrum == "Fe_II"].iloc[0]), None, int(S.lines[S.spectrum == "Fe_II"].iloc[0]), float(S.length[S.spectrum == "Fe_II"].iloc[0]))
    rows, tests = [], {}
    steady = S.steady.to_numpy(bool)
    for n, (k, c, N, R) in D.items():
        v = vector(c) if c is not None else A[(S.spectrum == n.replace(" ", "_")).to_numpy()][0]
        o = dict(domain=n, k=k, events=N, cycles=k * R / (2 * np.pi), amplitude=2 * float(np.abs(c[0])) if c is not None else float(S.amplitude[S.spectrum == "Fe_II"].iloc[0])) | {f"r{m}": float(np.abs(v[m - 2])) for m in M[1:]} | {f"psi{m}": float(np.angle(v[m - 2])) for m in M[1:]}
        # size of a harmonic expected from the number of events alone
        o["noise_of_r"] = float(np.sqrt(np.pi) / 2 / np.sqrt(N) / (o["amplitude"] / 2))
        rows.append(o)
        if n == "Fe II":
            continue
        own = float(likeness(v, A).mean())
        t = dict(all_lists=own, steady_lists=float(likeness(v, A[steady]).mean()))
        for a, b in NH.items():
            z = np.array([likeness(v, h).mean() for h in b])
            t[a] = dict(mean=float(z.mean()), sd=float(z.std(ddof=1)), p=float(P_tail((own - z.mean()) / z.std(ddof=1), 20)))
        tests[n] = t
    pd.DataFrame(rows).to_csv(CC / "domains.csv", index=False, float_format="%.5g")
    out = dict(domains=rows, likeness=tests, cms_sets={n: dict(amplitude=2 * float(np.abs(c[0])), **{f"r{m}": float(np.abs(vector(c)[m - 2])) for m in M[1:]}, **{f"psi{m}": float(np.angle(vector(c)[m - 2])) for m in M[1:]}) for n, c in cms.items()})
    # halves of the range: is the wave there twice, with the same phase?
    mid = np.median(l[l > P.CUT])
    out["halves"] = {"GWTC": halves([gw(l[(l > P.CUT) & (l < mid)])[0], gw(l[l >= mid])[0]])}
    for n, (x0, y0, b0, k0) in {"CMS": (pooled.x.to_numpy(), pooled["count"].to_numpy(float), pooled.background.to_numpy(), K_CMS), "LHCb": (x, y, smooth(x, y, P.H * G.K / K_LHCB), K_LHCB)}.items():
        m = x0 < np.median(np.repeat(x0, y0.astype(int)))
        out["halves"][n] = halves([notes_binned(x0[i], y0[i], b0[i], k0)[0] for i in (m, ~m)])
    # the mean structure of the atomic lists as harmonics of the black hole wave, and the same with null lists
    late = l[(E.set != "training").to_numpy()]

    def gain(h):
        t = lambda q: G.K * q - np.arctan2(G.B_SIN, G.A_COS)
        f = lambda q: np.exp(G.AMP * (np.cos(t(q)) + sum((h[m - 2] * np.exp(-1j * m * t(q))).real for m in M[1:])))
        g = P.kde(P.LG)
        z = np.trapezoid(g * f(P.LG), P.LG)
        return float(2 * np.log(f(late) / z).sum())

    w = lambda q: q.mean(0)
    out["transfer"] = dict(frozen_wave=gain(np.zeros(3)), with_atomic_harmonics=gain(w(A)), with_steady_atomic_harmonics=gain(w(A[steady])), with_null_harmonics={a: [float(np.mean([gain(w(h)) for h in b])), float(np.std([gain(w(h)) for h in b]))] for a, b in NH.items()}, atomic_mean=[[float(abs(q)), float(np.angle(q))] for q in w(A)])
    # constants
    k = S.k.to_numpy()
    R1 = lambda q, c: float(((np.abs(np.log(q / 9.7 / c)) < NEAR) | (np.abs(np.log(q / 9.7 * c)) < NEAR)).mean())
    R2 = lambda q, c: float(np.cos(2 * np.pi * q / c).mean())
    T = {}
    for f, X in ((R1, CONSTANTS), (R2, BASES)):
        for n, c in X.items():
            v, t = f(k, c), {}
            for a, b in NK.items():
                z = np.array([f(q, c) for q in b])
                t[a] = dict(mean=float(z.mean()), sd=float(z.std(ddof=1)), p=float(P_tail((v - z.mean()) / z.std(ddof=1), 20)))
            T[("ratio " if f is R1 else "multiples of ") + n] = dict(value=v, **t, p=max(t[a]["p"] for a in t), predicted_k=[9.7 * c, 9.7 / c] if f is R1 else c, steady=f(k[steady], c))
    for v, p in zip(T.values(), holm(np.array([v["p"] for v in T.values()]))):
        v["p_corrected"] = float(p)
    out["constants"] = T
    out["k_quantiles"] = {n: [float(v) for v in np.quantile(q, (.1, .25, .5, .75, .9)) / 9.7] for n, q in (("all", k), ("steady", k[steady]), ("cox", np.concatenate(NK["cox"])), ("clusters", np.concatenate(NK["clusters"])))}
    (RES / "domains.json").write_text(json.dumps(out, indent=1) + "\n")
    show(out)


def P_tail(z, n):
    """One value against n simulated ones"""
    from scipy.stats import t
    return t.sf(z / np.sqrt(1 + 1 / n), n - 1)


def show(o):
    print(pd.DataFrame(o["domains"]).round(3).to_string())
    for a in ("likeness", "halves", "cms_sets"):
        for n, v in o[a].items():
            print(a, n, {i: (round(j, 3) if not isinstance(j, dict) else {q: round(r, 4) for q, r in j.items()}) for i, j in v.items()})
    print(o["transfer"], o["k_quantiles"])
    for n, v in o["constants"].items():
        print(f"{n:36s} {v['value']:.4f} cox {v['cox']['mean']:.4f}±{v['cox']['sd']:.4f} clusters {v['clusters']['mean']:.4f}±{v['clusters']['sd']:.4f} p {v['p']:.4f} corrected {v['p_corrected']:.3f}")


if __name__ == "__main__":
    collect(*sys.argv[2:]) if len(sys.argv) > 1 else main()
