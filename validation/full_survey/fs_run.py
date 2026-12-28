"""The survey: python fs_run.py [ion ...] [--workers N]. One file per spectrum in results/ and curves/; finished spectra are skipped.

Order: largest catalogue first. Rules: PROTOCOL.md.
"""
import argparse
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

from fs_data import RESERVED, arrays, lines, terms
from fs_engine import *  # noqa: F403
from core import frozen_score

STAGES = (2000, 20000, 200000)
SIZES = (200, 500, 1000, 2000, 4000, 6000, 8000)
PAIRS = 100
RESULTS, CURVES = FS / "results", FS / "curves"
r3 = lambda v: float(f"{v:.6g}")


# ------------------------------------------------------------- null models
def adequacy(S, model, n=500):
    """Ten summaries of the data against n simulated spectra."""
    def summary(Y, base):
        D = S.half.scan(Y, base, double=True, curves=True)[3]
        D[~np.isfinite(D)] = -np.inf
        _, _, m0, m1, _ = fit(Y, base, S.ell, S.k, iters=20)
        m0, m1 = np.maximum(m0, 1e-9), np.maximum(m1, 1e-9)
        e = (Y - m1) / np.sqrt(m1)
        e = e - e.mean(1, keepdims=True)
        K = S.K[::2]
        far = np.abs(K - S.k) >= 2 * np.pi / S.R
        out = [((Y - m0) ** 2 / m0).sum(1), ((Y - m1) ** 2 / m1).sum(1)] + [(e[:, q:] * e[:, :-q]).sum(1) / (e ** 2).sum(1) for q in (1, 2, 3)]
        for a, b in BANDS:
            w = far & (K >= a) & (K < b)
            out.append(np.median(D[:, w], 1) if w.any() else np.zeros(len(Y)))
        return np.array(out + [D[:, far].max(1) if far.any() else np.zeros(len(Y))])  # a very short window has no second frequency to look at
    o, z = summary(S.y[None], S.base)[:, 0], summary(*S.draw(model, gen(S.name, 3, MODELS.index(model)), n))
    lo, hi = np.quantile(z, [.025, .975], axis=1)
    return int(((o >= lo - 1e-9) & (o <= hi + 1e-9)).sum())


def simulate(S, model, target, state, keep=None):
    """Add trials up to target. Rejected trials count as exceedances in p_conservative only."""
    size, i0 = 2000, state["trials"] // 2000
    for i in range(i0, target // size):
        g = gen(S.name, 10 + MODELS.index(model), i)
        if model == "resmooth":  # search over three binnings as well as over k
            Y3 = S.all_bins(g.poisson(S.envelope, (size, S.cells)))
            top = np.max([q.scan(y, smooth(y), double=True)[0] for q, y in zip(S.coarse3, Y3)], 0)
            bad = ~np.isfinite(top)
            hit, own, star = np.where(bad, False, top >= S.obs3), np.zeros(size), np.zeros(size)
        else:
            Y, base = S.draw(model, g, size)
            top, own, star, hit, bad = S.evaluate(Y, base)
            if i == 0:
                D = S.curve(MAIN, Y[:200], base if base.ndim == 1 else base[:200]).max(1)
                state["audited"], state["mismatches"] = 200, int(((D >= S.obs) != hit[:200]).sum())
                if keep is not None:
                    C = S.coarse.scan(Y, base, double=True, curves=True)[3]
                    keep["pk"] = ((C >= S.curve_main[S.grid]).sum(0) + 1) / (size + 1)
                    keep["top"] = top.copy()
        state["scan"] += int((hit & ~bad).sum())
        state["own"] += int(((own >= S.obs) & ~bad).sum())
        state["star"] += int(((star >= S.obs_star) & ~bad).sum())
        state["invalid"] += int(bad.sum())
        state["trials"] += size


# ---------------------------------------------------------------- holdout
class Blocks:
    """Four contiguous blocks of equal line count: learn k, phase and amplitude on three, score the fourth."""

    def __init__(self, S):
        u = np.minimum(((np.cumsum(S.y) - S.y / 2) / S.y.sum() * 4).astype(int), 3)
        self.S, self.K = S, S.K[::2]
        self.sets = [(np.flatnonzero(u != i), np.flatnonzero(u == i)) for i in range(4)]
        self.scan = [etv.Scanner(S.ell[a], self.K) for a, _ in self.sets]

    def score(self, Y, base):
        tot, ks = 0, []
        for (a, b), sc in zip(self.sets, self.scan):
            D = sc.scan(Y[:, a], base[:, a], double=True, curves=True)[3]
            D[~np.isfinite(D)] = -np.inf
            k = self.K[D.argmax(1)]
            c, s, *_ = fit(Y[:, a], base[:, a], self.S.ell[a], k, iters=15)
            m0 = fit(Y[:, b], base[:, b], self.S.ell[b], k, iters=15)[2]
            tot = tot + frozen_score(Y[:, b], m0, c, s, k, self.S.ell[b])
            ks.append(k)
        return tot, np.array(ks)


# -------------------------------------------------------------- coherence
def pairs_of(y, n, g, m):
    y = y.astype(np.int64)
    A = g.multivariate_hypergeometric(y, n, size=m, method="marginals")
    return A.astype(float), np.array([g.multivariate_hypergeometric(y - a, n, method="marginals") for a in A], float)


def coherence(S, y, k0, n, g, m, detail=True):
    """Disjoint random halves of size n. A spectrum compared with itself: robustness, not replication."""
    tol = np.log(10) / S.R
    top = []
    Y = pairs_of(y, n, g, m)
    for q in Y:
        D = S.half.scan(q, smooth(q), double=True, curves=True)[3]
        D[~np.isfinite(D)] = -np.inf
        top.append(S.K[::2][D.argmax(1)])
    agree = np.abs(top[0] - top[1]) <= tol
    if not detail:
        return float(agree.mean())
    f = [fit(q, smooth(q), S.ell, k0, iters=15) for q in Y]
    A = [np.hypot(v[0], v[1]) for v in f]
    dphi = np.angle(np.exp(1j * (phi_of(f[0][0], f[0][1]) - phi_of(f[1][0], f[1][1]))))
    k = np.concatenate(top)
    share = np.unique(np.round(k / tol), return_counts=True)[1] / len(k)
    return dict(n=n, pairs=m, recovery=float((np.abs(k - k0) <= tol).mean()), agreement=float(agree.mean()), phase_agreement_45deg=float((np.abs(dphi) <= np.pi / 4).mean()), phase_difference_deg=float(np.degrees(np.median(np.abs(dphi)))),
                amplitude=float(np.mean(A)), amplitude_cv=float(np.std(np.concatenate(A)) / np.mean(A)), median_k=float(np.median(k)), effective_modes=float(np.exp(-(share * np.log(share)).sum())))


def peaks(S):
    """Five highest peaks at least one resolution element apart; width at half height; ratio to the first."""
    c, K, out = S.curve_main.copy(), S.K, []
    for _ in range(5):
        i = int(c.argmax())
        if not np.isfinite(c[i]) or c[i] <= 0:
            break
        h = S.curve_main[i] / 2
        a = i - int(np.argmax(np.r_[S.curve_main[: i + 1][::-1] < h, True]))
        b = i + int(np.argmax(np.r_[S.curve_main[i:] < h, True]))
        out.append(dict(k=float(K[i]), height=r3(S.curve_main[i]), width=float(K[min(b, len(K) - 1)] - K[max(a, 0)]), ratio=float(K[i] / S.k)))
        c[np.abs(K - K[i]) < 2 * np.pi / S.R] = -np.inf
    return out


def regions(S):
    """Is the note the same when a stretch of the spectrum is removed, and in its lower and upper half?"""
    tol = np.log(10) / S.R
    u = (np.cumsum(S.y) - S.y / 2) / S.y.sum()
    out = dict(removed_block_k=[], halves=[])
    for i in range(8):
        w = np.minimum((u * 8).astype(int), 7) != i
        D = etv.Scanner(S.ell[w], S.K).scan(S.y[w], S.base[w], double=True, curves=True)[3][0]
        out["removed_block_k"].append(float(S.K[np.where(np.isfinite(D), D, -np.inf).argmax()]))
    out["survives_removal"] = float(np.mean(np.abs(np.array(out["removed_block_k"]) - S.k) <= tol))
    for w in (u < .5, u >= .5):
        c, s, *_, C = fit(S.y[w], S.base[w], S.ell[w], S.k)
        D = etv.Scanner(S.ell[w], S.K).scan(S.y[w], S.base[w], double=True, curves=True)[3][0]
        out["halves"].append(dict(k=float(S.K[np.where(np.isfinite(D), D, -np.inf).argmax()]), amplitude=float(np.hypot(c, s)[0]), phase=float(phi_of(c, s)[0])))
    a, b = out["halves"]
    out["phase_difference_halves_deg"] = float(np.degrees(np.abs(np.angle(np.exp(1j * (a["phase"] - b["phase"]))))))
    return out


def injection(S, crit, n=100):
    """Waves of known strength in simulated clumped spectra: how often is one found?"""
    out = {}
    c = S.lo + S.cell * (np.arange(S.cells) + .5)
    for j, A in enumerate((.15, .25, .4)):
        g = gen(S.name, 6, j)
        k, p = g.uniform(max(10, S.k_min), 75, n), g.uniform(-np.pi, np.pi, n)
        h = np.exp(A * np.cos(k[:, None] * c + p[:, None]))
        lam = S.rates(g, n, *S.cox, S.cells) * h / ((S.envelope * h).sum(1, keepdims=True) / S.envelope.sum())
        Y = g.poisson(lam).reshape(n, S.n, -1).sum(2).astype(float)
        D = S.curve(MAIN, Y)
        out[str(A)] = dict(power_05=float((D.max(1) >= crit[0]).mean()), power_01=float((D.max(1) >= crit[1]).mean()), frequency_found=float((np.abs(S.K[D.argmax(1)] - k) <= np.log(10) / S.R).mean()))
    return out


def beyond(name, own):
    """Frozen note of the old window (predictions/own_notes.json) against the lines beyond 50,000 per cm."""
    L, n = lines(name, "beyond")
    if name in RESERVED or n["usable"] < 200 or name not in own:
        return None
    S = Spectrum(name, L["wavenumber_cm"])
    S.tune()
    q = own[name]
    c, s = (np.array([v]) for v in (q["A"] * np.cos(q["phi"]), -q["A"] * np.sin(q["phi"])))
    k = np.array([q["k"]])
    f = lambda Y, base: frozen_score(Y, fit(Y, base, S.ell, q["k"], iters=20)[2], np.repeat(c, len(Y)), np.repeat(s, len(Y)), np.repeat(k, len(Y)), S.ell)
    o, r, n = float(f(S.y[None], S.base[None])[0]), 0, 10000
    for i in range(n // 2000):
        r += int((f(*S.draw("cox", gen(name, 7, i), 2000)) >= o).sum())
    A, phi = note(S.x, np.linspace(S.lo, S.lo + S.R, S.n + 1), q["k"])
    return dict(lines=S.N, range=[float(S.x[0]), float(S.x[-1])], cox=S.cox, k_frozen=q["k"], score=o, trials=n, exceed=r, p=(r + 1) / (n + 1), k_found=S.k, amplitude_at_k=A, phase_shift_deg=float(np.degrees(np.abs(np.angle(np.exp(1j * (phi - q["phi"])))))))


def old_window(name):
    """The historical scan: canonical bins, all 2,500 frequencies."""
    L, n = lines(name, "old")
    if n["usable"] < 200:
        return dict(lines=n["usable"])
    from core import setup
    r = setup(L.assign(ell=np.log(L["wavenumber_cm"]))).res
    D = [etv.Scanner(q.ell).scan(q.y, q.baseline, double=True, curves=True)[3][0] for q in r]
    D = [np.where(np.isfinite(d), d, -np.inf) for d in D]
    k = [float(KG[d.argmax()]) for d in D]
    return dict(lines=n["usable"], k_by_bins=k, peak=[r3(d.max()) for d in D], stable=stable(k), at_edge=bool(k[1] <= 1 or k[1] >= 79.5))


def stable(k, tol=None):
    return bool(max(abs(k[0] - k[1]), abs(k[2] - k[1])) <= (tol or .02 * k[1]))


def analyse(name, own):
    t0 = time.time()
    L, n = lines(name)
    lo, up = terms(L)
    S = Spectrum(name, L["wavenumber_cm"], lo, up, L["source"].to_numpy())
    S._levels()
    S.tune()
    st = max(1, min(8, int(8 * np.log(10) / S.R)))
    j = np.unique(np.r_[S.grid, np.arange(0, len(S.K), max(1, st // 2))])
    S.coarse3 = [etv.Scanner(e, S.K[j]) for e in S.ells]
    S.obs3 = max(float(c[j].max()) for c in S.curves)
    keep, nulls = {}, {}
    for m in MODELS:
        if m == "levels" and S.labelled < .8:
            continue
        ok = adequacy(S, m) if m != "resmooth" else None
        q = dict(adequacy=ok, adequate=ok is not None and ok >= 9, trials=0, scan=0, own=0, star=0, invalid=0)
        for stage in STAGES:
            if stage == STAGES[-1] and not q["adequate"]:
                break  # a model that does not describe the data is not worth more trials
            simulate(S, m, stage, q, keep if m == "cox" else None)
            if q["scan"] >= 10:
                break
        nulls[m] = q
    B4 = Blocks(S)
    o, ks = B4.score(S.y[None], S.base[None])
    h = np.concatenate([B4.score(*S.draw("cox", gen(name, 4, i), 500))[0] for i in range(4)])
    g = gen(name, 5)
    coh = [coherence(S, S.y, S.k, m, g, PAIRS) for m in SIZES if 2 * m <= S.N]
    nref = next((m for m in (500, 200) if 2 * m <= S.N), S.N // 2)
    ref = coherence(S, S.y, S.k, nref, gen(name, 8), 200, detail=False)
    sim = []
    for i in range(60):
        y = S.draw("cox", gen(name, 9, i), 1)[0][0]
        if y.sum() >= 2 * nref:
            sim.append(coherence(S, y, 0, nref, gen(name, 9, i, 1), 30, detail=False))
    c = fit(S.y, S.base, S.ell, S.k)
    w = max(1.0, float(((S.y - c[3][0]) ** 2 / np.maximum(c[3][0], 1e-9)).sum() / (S.n - 4)))
    near = S.K[S.curve_main >= S.obs - w]
    near = near[np.abs(near - S.k) <= 2 * np.pi / S.R]
    labelled = float(((L["conf_i"].astype(str).str.strip() != "") & (L["conf_k"].astype(str).str.strip() != "")).mean())
    out = dict(spectrum=name, lines=S.N, catalogue=n, window=[float(S.x[0]), float(S.x[-1])], decades=S.R / np.log(10), bins=S.n, k_min=S.k_min, k=S.k, k_by_bins=S.kb, stable=stable(S.kb), at_edge=bool(S.k <= S.K[2] or S.k >= S.K[-3]), cycles=S.k * S.R / (2 * np.pi),
               k_68=[float(near.min()), float(near.max())], recurrence_ratio=float(np.exp(2 * np.pi / S.k)), peak=S.obs, peak_per_line=S.obs / S.N, amplitude=S.A, phase=S.phi, dispersion=w, at_k_star=S.obs_star, peaks=peaks(S), cox=S.cox, p_cox_averaged=S.p_averaged, labelled_terms=S.labelled,
               labelled_configurations=labelled, amplitude_interference=interference(S.x, arrays(L), S.R) if labelled >= .8 else None, amplitude_random_lines=interference(S.x, np.arange(S.N), S.R), nulls=nulls,
               holdout=dict(score=float(o[0]), k=[float(v) for v in ks[:, 0]], trials=len(h), exceed=int((h >= o[0]).sum()), p=float((np.sum(h >= o[0]) + 1) / (len(h) + 1))), coherence=coh, coherence_reference=dict(n=nref, agreement=ref, clumped_mean=float(np.mean(sim)) if sim else None, clumped_catalogues=len(sim),
               p=float((np.sum(np.array(sim) >= ref) + 1) / (len(sim) + 1))), regions=regions(S), injection=injection(S, np.quantile(keep["top"], [.95, .99])), beyond=beyond(name, own), old_window=old_window(name), seconds=None)
    out["seconds"] = round(time.time() - t0, 1)
    np.savez_compressed(CURVES / f"{name}.npz", k=S.K.astype("f4"), **{f"d{b}": c.astype("f4") for b, c in zip((120, 160, 200), S.curves)}, k_coarse=S.K[S.grid].astype("f4"), p_cox=keep["pk"].astype("f4"))
    (RESULTS / f"{name}.json").write_text(json.dumps(out, indent=1, allow_nan=True) + "\n")
    return name, out["seconds"], S.N, S.k, nulls["cox"]["scan"] / nulls["cox"]["trials"], sum(q["trials"] for q in nulls.values())


def main():
    a = argparse.ArgumentParser()
    a.add_argument("names", nargs="*")
    a.add_argument("--workers", type=int, default=4)
    a = a.parse_args()
    lib()  # noqa: F405
    M = json.loads((FS / "data" / "manifest.json").read_text())
    own = json.loads((FS / "predictions" / "own_notes.json").read_text())
    for d in (RESULTS, CURVES):
        d.mkdir(exist_ok=True)
    order = a.names or sorted(M, key=lambda n: -M[n]["catalogued"])
    todo = [n for n in order if not (RESULTS / f"{n}.json").exists()]
    with ProcessPoolExecutor(a.workers) as ex:
        fs = {ex.submit(analyse, n, own): n for n in todo}
        for i, f in enumerate(as_completed(fs)):
            if f.exception():
                print("FAILED", fs[f], repr(f.exception()), flush=True)
                continue
            n, s, N, k, p, T = f.result()
            print(f"{len(order) - len(todo) + i + 1}/{len(order)} {n} lines {N} k {k:.2f} p(cox) {p:.4f} trials {T} {s:.0f} s", flush=True)


if __name__ == "__main__":
    main()
