"""Tests 1, 3 and 4 of PROTOCOL.md on k and on whole curves: python compare.py [part ...] [workers]. Writes results/compare_<part>.json.

k        rules R1, R2, R3, R4 and their multiples against the observed curves
match    correlation of the observed curve with the predicted one, for every version; gain in nats for the best k
within   the same correlation when the energies are exchanged between the arrays of the same ion: what line counts and widths give alone
whole    the density itself, so that phase counts: highest correlation over one shift per ion; amplitude; harmonics
beyond   geometry added to Hartree-Fock in the prediction of the best k; beyond_lines: the same on top of all calculated lines instead of the arrays
"""
import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import json
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

import arrays
from arrays import CONTROL, GEOMETRY, PRIMARY, SENS, VALUE, read
from energies import ATOMIC, OUT, PLAIN, VERSIONS, exchange, flips, holm
from gaps import load
from geometry import CT, SL
from observed import OUT as SEEN

sys.path[:0] = [str(SL)]
import fs_engine as F  # noqa: E402
from agreement import matrix, test  # noqa: E402
from atom import CM  # noqa: E402
from candidates import BB, BETA, C as COARSE, Curves, Data, KC, Points, held_out  # noqa: E402

KG = F.KG
STEP = np.log(10) / 160
Q = F.etv.SIGMA * STEP  # width of the survey's background
EVERY = VERSIONS + list(SENS) + PLAIN + ATOMIC
SEED = 20261225


class Lists:
    """Lists with their observed curves and the energies of their arrays in every version."""

    def __init__(self, T, obs):
        self.names = [n for n in T.spectrum.unique() if n in obs]
        self.obs = {n: obs[n] for n in self.names}
        self.tab = {n: d.reset_index(drop=True) for n, d in T.groupby("spectrum", sort=False) if n in obs}
        f = lambda c: np.array([self.tab[n][c].iloc[0] for n in self.names])
        self.Z, self.charge, self.electrons, self.set = f("Z"), f("charge"), f("electrons"), f("set")
        g = lambda c: np.array([float(self.obs[n][c]) for n in self.names])
        self.k, self.A, self.phi, self.R, self.N = g("k"), g("A"), g("phi"), g("R"), g("N")
        self.D = np.array([self.obs[n]["curve"] for n in self.names])
        self.frame = pd.DataFrame(dict(spectrum=self.names, length=self.R, Z=self.Z, electrons=self.electrons))

    @classmethod
    def read(cls, which):
        """The lists analysed before: "survey" or "later"."""
        T, obs = read(), {}
        T = T[T.set == which]
        for n in T.spectrum.unique():
            z = np.load(SEEN / f"{n}.npz")
            obs[n] = {k: z[k] for k in z.files}
        return cls(T, obs)

    def __len__(self):
        return len(self.names)

    def moments(self, n, version):
        """mean ln E, width, number of lines of the arrays with a prediction. "measured": means and widths of the list itself."""
        d = self.tab[n]
        if version == "measured":
            m, s, w = d.ln_measured.to_numpy(float), d.width_measured.to_numpy(float), d.lines.to_numpy(float)
        else:
            with np.errstate(all="ignore"):
                m = np.log(np.abs(d[version].to_numpy(float)))
            s, w = d["HF width"].to_numpy(float), d.lines.to_numpy(float)
        ok = np.isfinite(m) & np.isfinite(s)
        return m[ok], s[ok], w[ok]

    def amplitude(self, n, version, k=KG):
        """Complex amplitude of the log density per line, background taken off (closed form of the interference law)."""
        m, s, w = self.moments(n, version)
        if not len(m):
            return np.zeros(len(k), complex)
        a = (w[:, None] * np.exp(1j * k[None] * m[:, None] - (k[None] * s[:, None]) ** 2 / 2)).sum(0) / w.sum()
        return a * (1 - np.exp(-(k * Q) ** 2 / 2))

    def curve(self, version, sigma=None):
        """Predicted D(k), highest value 1. sigma: error of ln E per ion; the curve is then the mean over that error."""
        S = np.zeros((len(self), len(KG)))
        for i, n in enumerate(self.names):
            c = np.abs(self.amplitude(n, version)) ** 2
            if sigma is not None:
                m, s, w = self.moments(n, version)
                e = np.exp(-(KG * sigma[i]) ** 2)
                own = ((w[:, None] / w.sum()) ** 2 * np.exp(-(KG[None] * s[:, None]) ** 2)).sum(0) if len(m) else 0
                c = c * e + own * (1 - e) * (1 - np.exp(-(KG * Q) ** 2 / 2)) ** 2
            S[i] = c / c.max() if c.max() > 0 else 0
        return S


# ------------------------------------------------------------------- test 1: k
def lost_won(L, n, f):
    """Values of the orbital that loses the electron and of the one that gains it, in the array with most lines."""
    d = L.tab[n].sort_values("lines", ascending=False, kind="stable")
    G = load(n)
    for a in d.array:
        lo, up = a.split(">")
        if lo in G and up in G:
            A, B = G[lo], G[up]
            wa, wb = ({(r[0], r[1]): r[2] for r in q} for q in (A, B))
            x = [v for r, v in zip(A, f(A)) if r[2] > wb.get((r[0], r[1]), 0)]
            y = [v for r, v in zip(B, f(B)) if r[2] > wa.get((r[0], r[1]), 0)]
            if len(x) == 1 and len(y) == 1:
                return x[0], y[0]
        break
    return np.nan, np.nan


def rule_k(L):
    """k of every list by every rule: DataFrame with one column per rule and version. No observed position enters."""
    I = pd.read_csv(CT / "ions.csv").set_index("ion")
    out = {"R1 two modes": I.k_two_modes.reindex(L.names).to_numpy(), "R2 two orbitals, nothing from the list": I.k_two_orbitals.reindex(L.names).to_numpy()}
    f = lambda a, b: 2 * np.pi / np.abs(np.log(np.abs(a) / np.abs(b)))
    for v, h in {**VALUE, **CONTROL}.items():
        q = np.array([lost_won(L, n, h) for n in L.names])
        with np.errstate(all="ignore"):
            out[f"R2 {v}"] = f(q[:, 0], q[:, 1])
    for v in [*VERSIONS, *PLAIN, *ATOMIC, "measured"]:
        k3, k4 = [], []
        for i, n in enumerate(L.names):
            m, s, w = L.moments(n, v)
            o = np.argsort(-w, kind="stable")
            k3.append(2 * np.pi / abs(m[o[0]] - m[o[1]]) if len(m) > 1 and m[o[0]] != m[o[1]] else np.nan)
            c = np.where(KG >= max(KG[0], 6 * np.pi / L.R[i]) - 1e-9, np.abs(L.amplitude(n, v)) ** 2, -1)
            k4.append(KG[c.argmax()] if c.max() > 0 else np.nan)
        out[f"R3 {v}"], out[f"R4 {v}"] = np.array(k3), np.array(k4)
    return pd.DataFrame(out, index=L.names)


def percentile_curves(L):
    """Share of the scanned k at which the observed curve is lower: 0.5 on average for a random k."""
    P = np.full(L.D.shape, np.nan)
    for i, d in enumerate(L.D):
        ok = np.isfinite(d)
        r = np.empty(ok.sum())
        r[np.argsort(d[ok], kind="stable")] = (np.arange(ok.sum()) + .5) / ok.sum()
        P[i, ok] = r
    return P


def at(P, k):
    """P [lists, KG] at k [lists] or [draws, lists]; nan outside the scan."""
    j = np.round((k - KG[0]) / (KG[1] - KG[0]))
    ok = np.isfinite(j) & (j >= 0) & (j < len(KG))
    return np.where(ok, P[np.arange(P.shape[0]), np.where(ok, j, 0).astype(int)], np.nan)


def comb_at(P, k1):
    """Mean of P over all multiples n k1 inside the scan."""
    out = np.full(len(P), np.nan)
    for i, k in enumerate(k1):
        if np.isfinite(k) and .5 < k <= KG[-1]:
            v = at(np.broadcast_to(P[i], (int(KG[-1] / k), len(KG))), k * np.arange(1, int(KG[-1] / k) + 1))
            out[i] = np.nanmean(v) if np.isfinite(v).any() else np.nan
    return out


def test_k(L, draws=4000):
    g, K, P = np.random.default_rng(SEED), rule_k(L), percentile_curves(L)
    fold = L.Z
    D = Data(L.frame, L.k, fold)
    out = {}
    for name in K:
        kp = K[name].to_numpy(float)
        ok = np.isfinite(kp)
        i = np.flatnonzero(ok)
        r = np.abs(np.log(kp[i] / L.k[i]))
        sh = [g.permutation(i) for _ in range(draws)]
        z = np.array([np.abs(np.log(kp[s] / L.k[i])) for s in sh])
        q = dict(lists=int(ok.sum()), median_k=float(np.median(kp[i])), in_scan=float(np.mean((kp[i] <= KG[-1]) & (kp[i] >= 6 * np.pi / L.R[i]))), median_error=float(np.median(r)))
        for t in (.03, .1):
            q[f"within_{int(100 * t)}pct"] = dict(share=float((r < t).mean()), exchanged=float((z < t).mean()), p=float((np.sum((z < t).mean(1) >= (r < t).mean() - 1e-12) + 1) / (draws + 1)))
        own = np.nanmean(at(P[i], kp[i]))
        other = np.array([np.nanmean(at(P[i], kp[s])) for s in sh[:1000]])
        q["percentile_at_k"] = dict(own=float(own), exchanged=float(other.mean()), p=float((np.sum(other >= own) + 1) / (len(other) + 1)))
        if name.startswith(("R1", "R2", "R3")) and (PRIMARY in name or name.startswith("R1") or "nothing" in name or "HF total" in name or "size" in name):
            c = comb_at(P[i], kp[i])
            u = np.array([np.nanmean(comb_at(P[i], kp[s])) for s in sh[:100]])
            q["percentile_at_multiples"] = dict(own=float(np.nanmean(c)), exchanged=float(u.mean()), p=float((np.sum(u >= np.nanmean(c)) + 1) / 101))
        q["gain"] = float(held_out(Points(lambda _: kp).gains(D), fold).sum())
        out[name] = q
    K["observed"] = L.k
    return out, K


# ------------------------------------------------------------------- test 3: whole curves
def test_match(L, sigma=None):
    g, out = np.random.default_rng(SEED), {}
    fold, D = L.Z, Data(L.frame, L.k, L.Z)
    E = Data(L.frame, L.k, L.electrons)
    twin = [i for i, n in enumerate(L.names) if "twin" in L.obs[n]]
    for v in EVERY + ["measured"]:
        S = L.curve(v)
        M = matrix(L.D, S)
        q = test(M, g, 4000)
        law = Curves(S)
        q["gain"], q["gain_sequences"] = float(held_out(law.gains(D), fold).sum()), float(held_out(Curves(S).gains(E), L.electrons).sum())
        if len(twin) > 50:
            q["twins"] = float(np.diag(matrix([L.obs[L.names[i]]["twin"] for i in twin], S[twin])).mean())
        q["each"] = np.diag(M)
        out[v] = q
    return out


def part_match(tag):
    L = Lists.read(tag)
    q = test_match(L)
    W = pd.DataFrame({v: q[v].pop("each") for v in q}, index=L.names)
    for v, p in zip(VERSIONS, holm([q[v]["p"] for v in VERSIONS])):
        q[v]["p_holm"] = float(p)
    for v in q:  # better or worse than the size of the same orbit, and than Hartree-Fock: signs of whole sequences flipped
        for w in ("size of the orbit", "HF total energy"):
            q[v][f"minus {w}"] = flips((W[v] - W[w]).to_numpy(), L.electrons, SEED)
    text = [f"== {tag} {len(L)}"]
    for v, x in sorted(q.items(), key=lambda t: -t[1]["mean"]):
        text.append(f"  {v:28s} match {x['mean']:.3f} others {x['shuffled']:.3f} p {x['p']:.4f} own best {x['own_is_best']:.3f} gain {x['gain']:.1f} / {x['gain_sequences']:.1f} twins {x.get('twins', np.nan):.3f} vs size {x['minus size of the orbit']['mean']:+.3f} (p {x['minus size of the orbit']['p_better']:.4f}) vs HF {x['minus HF total energy']['mean']:+.3f}")
    return dict(lists=len(L), versions=q), W, text


def partners(L, version, draws, seed=SEED):
    """energies.exchange for the arrays that have a prediction"""
    a = []
    for n in L.names:
        d = L.tab[n]
        with np.errstate(all="ignore"):
            ok = np.isfinite(d.ln_measured if version == "measured" else np.log(np.abs(d[version]))) & np.isfinite(d.width_measured if version == "measured" else d["HF width"])
        a.append(d.array[ok].tolist())
    return exchange(a, L.electrons, draws, seed)


def null_within(L, version, draws, step=5):
    """ln E exchanged between the arrays of the ion; line counts and widths stay. Row 0 is the real assignment. Returns match and ln(k_pred/k_obs)."""
    k, perm = KG[::step], partners(L, version, draws)
    match, hit = np.zeros((draws + 1, len(L))), np.full((draws + 1, len(L)), np.nan)
    for i, n in enumerate(L.names):
        m, s, w = L.moments(n, version)
        d = L.D[i][::step]
        ok = np.isfinite(d)
        if len(m) < 2:
            continue
        a = w[:, None] * np.exp(-(k * s[:, None]) ** 2 / 2)
        e = np.exp(1j * k * m[:, None])
        c = np.array([np.abs((a * e[p]).sum(0)) ** 2 for p in np.vstack([np.arange(len(m)), perm[i]])]) * (1 - np.exp(-(k * Q) ** 2 / 2)) ** 2
        hit[:, i] = np.log(k[np.where(k >= max(KG[0], 6 * np.pi / L.R[i]) - 1e-9, c, -1).argmax(1)] / L.k[i])
        c = c[:, ok] - c[:, ok].mean(1)[:, None]
        t = d[ok] - d[ok].mean()
        match[:, i] = c @ t / np.sqrt((c ** 2).sum(1) * (t @ t))
    return match, hit


def part_within(tag):
    L, R, text = Lists.read(tag), {}, [f"== {tag}"]
    for v in VERSIONS + PLAIN + ["HF total energy", "measured"]:
        M, H = null_within(L, v, 1000)
        R[v] = {}
        for name, q in (("match", M.mean(1)), ("k within 3%", np.nanmean(np.abs(H) < .03, 1)), ("k within 10%", np.nanmean(np.abs(H) < .1, 1))):
            R[v][name] = dict(own=float(q[0]), exchanged=float(q[1:].mean()), sd=float(q[1:].std()), p=float((np.sum(q[1:] >= q[0] - 1e-12) + 1) / len(q)))
        text.append(f"  {v:26s}" + " | ".join(f"{a} {b['own']:.3f} exchanged {b['exchanged']:.3f} +- {b['sd']:.3f} p {b['p']:.3f}" for a, b in R[v].items()))
    for t in R[PRIMARY]:
        for v, p in zip(VERSIONS, holm([R[v][t]["p"] for v in VERSIONS])):
            R[v][t]["p_holm"] = float(p)
    return R, None, text


def part_k(tag):
    q, W = test_k(Lists.read(tag))
    rules = [r for r in q if r[:2] in ("R1", "R2", "R3", "R4") and not any(c in r for c in [*ATOMIC, *PLAIN, "measured", *CONTROL])]
    for t in ("within_3pct", "within_10pct"):
        for r, p in zip(rules, holm([q[r][t]["p"] for r in rules])):
            q[r][t]["p_holm"] = float(p)
    text = [f"== {tag}"]
    for r, x in q.items():
        if PRIMARY in r and "all" not in r or r in ("R1 two modes", "R2 two orbitals, nothing from the list") or "HF" in r or "measured" in r or "size" in r or x["within_10pct"]["p"] < .01:
            text.append(f"  {r:42s} n {x['lists']:3d} k~{x['median_k']:7.1f} in scan {x['in_scan']:.2f} 3%: {x['within_3pct']['share']:.3f}/{x['within_3pct']['exchanged']:.3f} p {x['within_3pct']['p']:.4f}  10%: {x['within_10pct']['share']:.3f}/{x['within_10pct']['exchanged']:.3f} p {x['within_10pct']['p']:.4f} pct {x['percentile_at_k']['own']:.3f}/{x['percentile_at_k']['exchanged']:.3f} p {x['percentile_at_k']['p']:.3f} gain {x['gain']:.1f}"
                        + (" comb %.3f/%.3f" % (x["percentile_at_multiples"]["own"], x["percentile_at_multiples"]["exchanged"]) if "percentile_at_multiples" in x else ""))
    return q, W, text


# ------------------------------------------------------------------- the density itself: phase counts
def fourier(L, n, version, size):
    """Fourier transform of the predicted log density minus its background, on the bins of the scan: (array shapes, phase factors)."""
    m, s, w = L.moments(n, version)
    f = 2 * np.pi * np.arange(size // 2 + 1) / size / STEP
    a = w[:, None] * np.exp(-(f * s[:, None]) ** 2 / 2) * np.sinc(f * STEP / 2 / np.pi) * (1 - np.exp(-(f * Q) ** 2 / 2))
    return a, np.exp(-1j * f * (m - (w @ m) / w.sum())[:, None])


def unit_norm(P):
    """Rows of real-signal transforms scaled to unit length of the signal."""
    e = np.abs(P) ** 2
    return P / np.sqrt(np.maximum(2 * e[..., 1:-1].sum(-1) + e[..., 0] + e[..., -1], 1e-300))[..., None]


def test_whole(L, versions, size=4096, draws=100):
    """Highest correlation of observed and predicted density over all shifts (one unknown scale per ion), own against exchanged."""
    from scipy.stats import spearmanr
    g, out = np.random.default_rng(SEED), {}
    H = np.zeros((len(L), size))
    for i, n in enumerate(L.names):
        y = L.obs[n]["y"] - L.obs[n]["base"]
        H[i, :len(y)] = y / np.sqrt(np.maximum(L.obs[n]["base"], .25))
    fH = np.conj(unit_norm(np.fft.rfft(H)))
    top = lambda x, y: np.fft.irfft(x * y, size, axis=-1).max(-1) * size  # both of unit length
    for v in versions:
        F2 = [fourier(L, n, v, size) for n in L.names]
        P = unit_norm(np.array([(a * e).sum(0) for a, e in F2]))
        M = np.array([top(fH[i][None], P) for i in range(len(L))])
        q = test(M, g, 4000)
        k = L.k
        a = np.array([np.abs(L.amplitude(n, v, np.array([kk]))[0]) * 2 for n, kk in zip(L.names, k)])
        ok = a > 0
        r = spearmanr(a[ok], L.A[ok])
        q["amplitude"] = dict(rho=float(r.statistic), p=float(r.pvalue), median_ratio=float(np.median(L.A[ok] / a[ok])))
        if v in ("HF total energy", "HF lines", "measured"):  # theories with an absolute scale: phase of the wave at the observed k
            unit = 0.0 if v == "measured" else np.log(CM)  # predictions are in hartree, lists in 1/cm
            f = np.array([np.angle(L.amplitude(n, v, np.array([kk]))[0]) + kk * unit for n, kk in zip(L.names, k)])
            s = np.array([np.angle(((L.obs[n]["y"] - L.obs[n]["base"]) * np.exp(1j * kk * (L.obs[n]["lo"] + STEP * (np.arange(len(L.obs[n]["y"])) + .5)))).sum()) for n, kk in zip(L.names, k)])
            d = np.exp(1j * (f - s))
            q["phase"] = dict(mean_cosine=float(d.real.mean()), p=float((np.sum([np.cos(g.permutation(f) - s).mean() >= d.real.mean() for _ in range(4000)]) + 1) / 4001), resultant=float(np.abs(d.mean())), charge_6_and_more=float(d.real[L.charge >= 6].mean()))
        q["harmonics"] = harmonics(L, v)
        if v in (PRIMARY, "density ground rest", "size of the orbit", "HF total energy", "measured"):
            z, perm = np.zeros((draws, len(L))), partners(L, v, draws)
            for i, (a, e) in enumerate(F2):
                z[:, i] = top(fH[i][None], unit_norm(np.array([(a * e[p]).sum(0) for p in perm[i]])))
            z = z.mean(1)
            q["energies_exchanged"] = dict(mean=float(z.mean()), sd=float(z.std()), p=float((np.sum(z >= q["mean"]) + 1) / (draws + 1)))
        q["each"] = np.diag(M)
        out[v] = q
    return out


def harmonics(L, version):
    """Curve at 2 and 3 times the observed k: rank correlation over lists between the predicted and the observed percentile."""
    from scipy.stats import spearmanr
    S = L.curve(version)
    S = np.where(np.isfinite(L.D), S, np.nan)
    A = percentile_curves(L)
    keep = L.D
    L.D = S
    B = percentile_curves(L)
    L.D = keep
    out = {}
    for n in (2, 3):
        a, b = at(A, n * L.k), at(B, n * L.k)
        ok = np.isfinite(a) & np.isfinite(b)
        r = spearmanr(a[ok], b[ok])
        out[str(n)] = dict(lists=int(ok.sum()), rho=float(r.statistic), p=float(r.pvalue), observed_mean_percentile=float(a[ok].mean()))
    return out


def part_whole(tag):
    L, text = Lists.read(tag), [f"== {tag}"]
    q = test_whole(L, [PRIMARY, PRIMARY + " all", "loop ground rest", "ring ground rest", "density ground rest", "orbit wave electron", "size of the orbit", *ATOMIC, "measured"])
    W = pd.DataFrame({v: q[v].pop("each") for v in q}, index=L.names)
    for v, x in sorted(q.items(), key=lambda t: -t[1]["mean"]):
        text.append(f"  {v:28s} {x['mean']:.3f} others {x['shuffled']:.3f} p {x['p']:.4f} own best {x['own_is_best']:.3f} amplitude rho {x['amplitude']['rho']:.2f} ratio {x['amplitude']['median_ratio']:.2f} phase {[round(y, 3) for y in x.get('phase', {}).values()]} harmonics {[(round(h['rho'], 2), round(h['p'], 3)) for h in x['harmonics'].values()]} exchanged {[round(y, 4) for y in x.get('energies_exchanged', {}).values()]}")
    return q, W, text


# ------------------------------------------------------------------- test 4: geometry on top of Hartree-Fock
B2 = np.r_[0, np.geomspace(.5, 16, 11)]


def two(D, S, T):
    """Log gain for weights (b1, b2) of two curves: [b1 b2, lists]."""
    i = np.arange(D.n)
    W, V = [D.P0 * np.exp(x * S[:, COARSE]) for x in B2], [np.exp(y * T[:, COARSE]) for y in B2]
    Z = np.log(np.array([[np.einsum("nk,nk->n", w, v) for v in V] for w in W]))
    return (B2[:, None, None] * S[i, D.j] + B2[None, :, None] * T[i, D.j] - Z).reshape(-1, D.n)


def part_beyond(tag, base="HF total energy", draws=400):
    """Held-out log gain for k when a version joins the curve of Hartree-Fock. Null: the curves of the version exchanged between ions."""
    L, g, text = Lists.read(tag), np.random.default_rng(SEED), [f"== {tag}, base {base}"]
    D, S = Data(L.frame, L.k, L.Z), L.curve(base)
    only = [i * len(B2) for i in range(len(B2))]  # rows with b2 = 0
    R = dict(base=float(held_out(Curves(S).gains(D), L.Z).sum()))
    for v in [PRIMARY, "density ground rest", "size of the orbit", "energy of the orbit", "orbit wave rest all", "loop ground rest", "ring ground rest", "HF lines"]:
        if v == base:
            continue
        T = L.curve(v)
        G = two(D, S, T)
        r0, r1 = held_out(G[only], L.Z).sum(), held_out(G, L.Z).sum()
        z = np.array([held_out(two(D, S, T[g.permutation(len(T))]), L.Z).sum() - r0 for _ in range(draws)])
        R[v] = dict(alone=float(held_out(Curves(T).gains(D), L.Z).sum()), base_on_this_grid=float(r0), both=float(r1), change=float(r1 - r0), exchanged=float(z.mean()), p=float((np.sum(z >= r1 - r0) + 1) / (len(z) + 1)))
        text.append(f"  {v:28s} {({k: round(x, 4) for k, x in R[v].items()})}")
    return R, None, text


def part_beyond_lines(tag):
    return part_beyond(tag, "HF lines")


PARTS = dict(match=part_match, within=part_within, k=part_k, whole=part_whole, beyond=part_beyond, beyond_lines=part_beyond_lines)
TAGS = ("survey", "later")


def job(q):
    return PARTS[q[0]](q[1])


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    parts = [p for p in sys.argv[1:] if p in PARTS] or list(PARTS)
    with ProcessPoolExecutor(int(sys.argv[-1]) if sys.argv[-1].isdigit() else 2) as ex:
        got = ex.map(job, [(p, t) for p in parts for t in TAGS])
        for p in parts:
            r = [next(got) for _ in TAGS]
            (OUT / f"compare_{p}.json").write_text(json.dumps({t: x[0] for t, x in zip(TAGS, r)}, indent=1) + "\n")
            if r[0][1] is not None:
                pd.concat({t: x[1] for t, x in zip(TAGS, r)}).rename_axis(["set", "spectrum"]).to_csv(OUT / f"{p}_each.csv.gz", float_format="%.5g", compression=dict(method="gzip", mtime=0))
            print(p, *(y for x in r for y in x[2]), sep="\n", flush=True)
