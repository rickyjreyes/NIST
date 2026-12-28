"""Analyse spectra: python run.py [name ...] [--sims N] [--out DIR]. Writes one JSON and one NPZ each."""
import argparse
import json
import os
import re
import subprocess
import sys

for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(v, "1")
import numpy as np

from core import *  # noqa: F403

BATCH = 500


def stream(name):
    """First of 40 random streams reserved for this spectrum."""
    return 20000 + 40 * int.from_bytes(name.encode(), "big")


def groups(L):
    """Line groups of at least 200 lines: references, lower configurations, change in J."""
    g = {}
    ref = L["line_ref"].fillna("").astype(str).str.split(",").str[0] if "line_ref" in L else None
    if ref is not None:
        for v, n in ref[ref != ""].value_counts().head(2).items():
            g[f"reference {v}"] = (ref == v).to_numpy()
    conf = L["conf_i"].fillna("").astype(str)
    for v, n in conf[conf != ""].value_counts().head(4).items():
        g[f"lower {v}"] = (conf == v).to_numpy()
    J = lambda c: L[c].astype(str).map(lambda s: (lambda m: float(m[1]) / float(m[2] or 1) if m else np.nan)(re.fullmatch(r"(\d+)(?:/(\d+))?", s)))
    d = (J("J_k") - J("J_i")).to_numpy()
    for v in (-1, 0, 1):
        g[f"delta J {v:+d}"] = d == v
    return {k: m for k, m in g.items() if m.sum() >= 200}


def phase_err(Y, B, ell, k):
    """Phase, amplitude and overdispersed phase error of one histogram at frozen k."""
    c, s, _, m, V = fit(Y, B, ell, k)
    disp = max(1.0, float(((Y - m[0]) ** 2 / np.maximum(m[0], 1e-9)).sum() / (len(ell) - 4)))
    A = float(np.hypot(c, s)[0])
    g = np.array([s[0], -c[0]]) / A ** 2
    return float(phi_of(c, s)[0]), A, float(np.sqrt(disp * g @ V[0] @ g))


def main(name, sims, out):
    L = load(name)
    tier = "A" if len(L) >= 1000 else "B"
    n_sim = sims if tier == "A" else sims // 5
    S = setup(L)
    r = S.res[1]
    bat = Battery(S)
    st = stream(name)
    obs, kf, kfold = bat.run(r.y[None])
    obs, k0 = obs[:, 0], float(kf[0])
    c, s, *_ = fit(r.y, r.baseline, r.ell, k0)
    p0, A0 = float(phi_of(c, s)[0]), float(np.hypot(c, s)[0])
    curves = np.array([scan(etv.Scanner(q.ell), q.y, q.baseline, curves=True)[3][0] for q in S.res])
    res = dict(name=name, tier=tier, lines=len(L), range=[float(L.wavenumber_cm.min()), float(L.wavenumber_cm.max())],
               k=k0, k_by_bins=[float(KG[a]) for a in curves.argmax(1)], phi_ln=p0, A=A0, fold_k=kfold[:, 0].tolist(),
               observed=dict(zip(Battery.NAMES, obs.tolist())), sims=n_sim)

    old = HERE.parent / "expanded_spectra" / "results" / f"{name}.json"
    top5 = json.loads(old.read_text())["cox_fit"]["top5"] if old.exists() else tune_cox(S, k0)
    _, s_, L_ = top5[0]
    res["cox_settings"] = top5

    # null models
    J = etv.JointPoisson(S.res)
    models = {"cox": lambda g, T: cox160(S, g, T, s_, L_), "complete": lambda g, T: cox160(S, g, T, .2, .1),
              "poisson": lambda g, T: J.draw(g, T)[1]}
    keep = {}
    for m, (label, draw) in enumerate(models.items()):
        X, K = [], []
        for b in range(n_sim // BATCH + (n_sim % BATCH > 0)):
            a, kk, _ = bat.run(draw(etv.rng_for(st + m, b), min(BATCH, n_sim - b * BATCH)))
            X.append(a), K.append(kk)
        X, K = np.concatenate(X, 1), np.concatenate(K)
        res[label] = dict(p=dict(zip(Battery.NAMES, (((X >= obs[:, None]).sum(1) + 1) / (n_sim + 1)).tolist())))
        if label == "cox":
            keep = dict(k_null=K, T4_null=X[0])
            q = X.argsort(1).argsort(1)
            res[label].update(corr_maxD_C4=float(np.corrcoef(q[4], q[1])[0, 1]), corr_maxD_T4=float(np.corrcoef(q[4], q[0])[0, 1]),
                              corr_C4_T4=float(np.corrcoef(q[1], q[0])[0, 1]))

    # background sensitivity
    res["T4_p_by_cox_setting"] = []
    for q, (_, s1, L1) in enumerate(top5):
        n = 2000
        x = np.concatenate([bat.run(cox160(S, etv.rng_for(st + 4 + q, b), BATCH, s1, L1))[0][0] for b in range(n // BATCH)])
        res["T4_p_by_cox_setting"].append([s1, L1, float(((x >= obs[0]).sum() + 1) / (n + 1))])

    # power
    res["power_T4"] = {}
    for q, A in enumerate((0.26, 0.5)):
        g = etv.rng_for(st + 10 + q, 0)
        Y = cox160(S, g, BATCH, s_, L_, (A, g.uniform(15, 60, (BATCH, 1)), g.uniform(0, 2 * np.pi, (BATCH, 1))))
        x = bat.run(Y)[0][0]
        res["power_T4"][str(A)] = {f"p<{a:g}": float((x > np.quantile(keep["T4_null"], 1 - a)).mean()) for a in (0.05, 0.002)}

    # uncertainties: fitted harmonic injected, k refitted within 3
    g, T = etv.rng_for(st + 12, 0), 1000
    Y = cox160(S, g, T, s_, L_, (A0, k0, p0))
    B = etv.baseline_of(Y)
    near = np.abs(KG - k0) <= 3
    ks = KG[near][scan(bat.full, Y, B, curves=True)[3][:, near].argmax(1)]
    c, s, *_ = fit(Y, B, r.ell, ks)
    ph = phi_of(c, s)
    ci = lambda v: np.quantile(v, [.16, .84]).tolist()
    res["ci68"] = dict(k=ci(ks), k95=np.quantile(ks, [.025, .975]).tolist(), A=ci(np.hypot(c, s)))
    ie = ionization().get(name)
    res["ionization_cm"] = ie["ie"] * EV if ie else None
    res["phase"] = {}
    for lab, x0 in (("mid", X_MID), ("rydberg", X_RYD), ("ionization", res["ionization_cm"])):
        if x0:
            d = wrap(phase_at(ph, ks, x0) - phase_at(p0, k0, x0))
            res["phase"][lab] = dict(x0=x0, phi=float(phase_at(p0, k0, x0)), ci68=ci(d), resultant=float(abs(np.exp(1j * d).mean())),
                                     displacement=float(np.exp(-phase_at(p0, k0, x0) / k0)))

    # random halves of the lines, and halves by multiplet
    def halves(Ya, Yb):
        Ba, Bb = etv.baseline_of(Ya), etv.baseline_of(Yb)
        k = KG[scan(bat.full, Ya, Ba)[1]]
        c, s, *_ = fit(Ya, Ba, r.ell, k)
        c2, s2, m0, _, _ = fit(Yb, Bb, r.ell, k)
        return frozen_score(Yb, m0, c, s, k, r.ell), np.cos(phi_of(c, s) - phi_of(c2, s2)), k
    g = etv.rng_for(st + 13, 0)
    rnd = [(lambda a: (a, r.y - a))(g.binomial(r.y.astype(int), .5).astype(float)) for _ in range(5)]
    t, cc, kk = halves(np.array([a for a, _ in rnd]), np.array([b for _, b in rnd]))
    n = 2000 if tier == "A" else 500
    null = np.zeros((2, n))
    for b in range(n // BATCH):
        g = etv.rng_for(st + 14, b)
        Y = cox160(S, g, BATCH, s_, L_)
        for _ in range(5):
            a = g.binomial(Y.astype(int), .5).astype(float)
            u = halves(a, Y - a)
            null[:, b * BATCH:(b + 1) * BATCH] += np.array(u[:2]) / 5
    res["random_halves"] = dict(T=float(t.mean()), C=float(cc.mean()), k=kk.tolist(), p_T_cox=float(((null[0] >= t.mean()).sum() + 1) / (n + 1)),
                                p_C_cox=float(((null[1] >= cc.mean()).sum() + 1) / (n + 1)))
    if (L["conf_i"].fillna("") != "").mean() > .5:
        Ya = []
        for _ in range(20):
            side = g.random(S.n_mult) < .5
            Ya.append(bin160(S.ell[side[S.mult_id]], S))
        Ya = np.array(Ya)
        t, cc, kk = halves(Ya, r.y - Ya)
        res["multiplet_halves"] = dict(T_median=float(np.median(t)), T_positive=float((t > 0).mean()), C=float(cc.mean()),
                                       k_within_1=float((np.abs(kk - k0) < 1).mean()))

    # phase at the frozen k under other choices
    var = {}
    for q in S.res:
        var[f"bins {q.bins}"] = phase_err(q.y, q.baseline, q.ell, k0)
    for sg in (4, 6, 9, 12):
        var[f"sigma {sg}"] = phase_err(r.y, etv.baseline_of(r.y, sg), r.ell, k0)
    z = (r.ell - r.ell.mean()) / (np.ptp(r.ell) / 2)
    for d in (5, 7):
        D = np.polynomial.legendre.legvander(z, d)
        b = np.zeros(d + 1)
        b[0] = np.log(r.y.mean())
        for _ in range(60):
            mu = np.exp(np.clip(D @ b, -20, 20))
            step = np.linalg.solve(D.T @ (mu[:, None] * D) + 1e-8 * np.eye(d + 1), D.T @ (r.y - mu))
            b += step * min(1, 2 / max(np.abs(step).max(), 1e-12))
        var[f"polynomial {d}"] = phase_err(r.y, np.exp(D @ b), r.ell, k0)
    for lab, m in groups(L).items():
        y = bin160(S.ell[m], S)
        var[lab] = (*phase_err(y, etv.baseline_of(y), r.ell, k0), int(m.sum()))
    res["variants"] = {a: [float(wrap(v[0] - p0)), *v[1:]] for a, v in var.items()}
    res["singular_scans"] = dict(SINGULAR)
    np.savez_compressed(out / f"{name}.npz", curves=curves.astype(np.float32), **{a: v.astype(np.float32) for a, v in keep.items()})
    (out / f"{name}.json").write_text(json.dumps(res, indent=1) + "\n")
    print(name, "done", flush=True)


def ionization():
    import csv
    d = {}
    cl = lambda s: s.strip('="[]() ')
    for w in csv.reader(open(HERE / "data" / "ionization_energies.csv")):
        if len(w) > 9 and cl(w[0]).isdigit():
            try:
                d[cl(w[1]).replace(" ", "_")] = dict(Z=int(cl(w[0])), charge=int(cl(w[2]).strip("+")), seq=cl(w[4]), conf=cl(w[5]), level=w[6].strip('="'), ie=float(cl(w[9])))
            except ValueError:
                pass
    return d


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("names", nargs="*")
    ap.add_argument("--sims", type=int, default=10000)
    ap.add_argument("--out", default="results_check")
    ap.add_argument("--workers", type=int, default=os.cpu_count())
    a = ap.parse_args()
    out = HERE / a.out
    out.mkdir(exist_ok=True)
    (HERE / "build").mkdir(exist_ok=True)
    etv.build_kernel()
    if len(a.names) == 1:
        main(a.names[0], a.sims, out)
    else:
        from concurrent.futures import ThreadPoolExecutor
        sp = spectra()
        names = a.names or sorted(sp, key=sp.get, reverse=True)
        with ThreadPoolExecutor(a.workers) as ex:
            bad = [n for n, c in zip(names, ex.map(lambda n: subprocess.run([sys.executable, __file__, n, "--sims", str(a.sims), "--out", a.out]).returncode, names)) if c]
        sys.exit(f"failed: {bad}" if bad else 0)
