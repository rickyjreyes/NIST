"""Where does the platinum progression come from? python platinum.py [part ...]. Writes platinum/<part>.json.

moves      shift the upper array of each real list and follow the peak
swap       gap of one ion, array shapes of another
coverage   other windows, other backgrounds, other smallest numbers of cycles
forces     theory with spin-orbit or electrostatic splitting switched off
chance     how often five lists without a wave fall in order as cleanly
shape      the closed form piece by piece: distance, phase and width of the two arrays, and which order wins
"""
import json
import os
import sys

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import numpy as np

from model import FS, SL  # sets the paths
import fs_engine as F
from fs_data import lines as nist

PT = ["Pt_IV", "Pt_V", "Pt_VI", "Pt_VII", "Pt_VIII"]
OTHER = ["Ir_IV", "Re_IV", "Re_V", "W_IV", "Ga_VI", "Ni_V"]
OUT = SL / "platinum"


def split(name):
    """ln x of the two main arrays of the real list: lower (s-p) and upper (d-p)."""
    from model import bare
    L = nist(name)[0]
    l = np.log(L["wavenumber_cm"].to_numpy())
    a = (L["conf_i"].map(bare) + ">" + L["conf_k"].map(bare)).to_numpy()
    v, n = np.unique(a, return_counts=True)
    two = v[np.argsort(-n)[:2]]
    p = [l[a == t] for t in two]
    return sorted(p, key=np.mean)


def peaks(S, n=4, floor=.1):
    c, K = S.curve_main, S.K
    i = np.flatnonzero((c >= np.r_[-1, c[:-1]]) & (c >= np.r_[c[1:], -1]) & (c > floor * c.max()))
    i = i[np.argsort(-c[i])][:n]
    return [(float(K[j]), float(c[j] / c.max())) for j in i]


def scan(l, name="x"):
    return F.Spectrum(name, np.exp(l))


def near(S, k):
    """The peak of the curve closest to k."""
    p = np.array([q[0] for q in peaks(S, 12, .15)])
    return float(p[np.argmin(np.abs(np.log(p / k)))])


def moves(step=.01, reach=.2):
    """Follow the peak from its own position in small steps; no use of the expected answer."""
    out = {}
    for n in PT + OTHER:
        lo, up = split(n)
        gap, S0 = up.mean() - lo.mean(), scan(np.r_[lo, up])
        rows = [(0.0, S0.k, S0.k)]
        for sign in (1, -1):
            k = S0.k
            for i in range(1, int(reach / step + .5) + 1):
                S = scan(np.r_[lo, up + sign * i * step])
                p = np.array([q[0] for q in peaks(S, 20, .02)])
                q = float(p[np.argmin(np.abs(p - k))])
                if abs(q / k - 1) > .06:  # the peak has merged with another one
                    break
                k = q
                rows.append((sign * i * step, S.k, k))
        r = np.array(sorted(rows))
        x, y = np.log(gap + r[:, 0]), np.log(r[:, 2])
        out[n] = dict(gap=float(gap), k=S0.k, turns=float(S0.k * gap / 2 / np.pi), followed=[float(r[0, 0]), float(r[-1, 0])], rows=r.tolist(), slope=float(np.polyfit(x, y, 1)[0]) if len(r) > 4 else None, alone=[scan(lo).k, scan(up).k])
        print(n, {k: (np.round(v, 2).tolist() if v is not None else None) for k, v in out[n].items() if k != "rows"}, flush=True)
    return out


def swap():
    """k for every pair (shapes of i, gap of j). Which of the two sets k?"""
    P = {n: split(n) for n in PT}
    gap = {n: P[n][1].mean() - P[n][0].mean() for n in PT}
    M = np.zeros((5, 5))
    for i, a in enumerate(PT):
        for j, b in enumerate(PT):
            lo, up = P[a]
            S = scan(np.r_[lo, up + gap[b] - gap[a]])
            M[i, j] = near(S, 2.27 * 2 * np.pi / gap[b])
    y = np.log(M)
    tot = ((y - y.mean()) ** 2).sum()
    out = dict(ions=PT, gap=list(gap.values()), k=M.tolist(), share_gap=float(5 * ((y.mean(0) - y.mean()) ** 2).sum() / tot), share_shape=float(5 * ((y.mean(1) - y.mean()) ** 2).sum() / tot), slope=float(np.polyfit(np.log(list(gap.values())), y.mean(0), 1)[0]))
    print(np.round(M, 1), {k: v for k, v in out.items() if k.startswith("s")})
    return out


def coverage():
    out = {}
    for n in PT:
        l = np.sort(np.log(nist(n)[0]["wavenumber_cm"].to_numpy()))
        ref, r = scan(l), {}
        for c in (.02, .05, .1):
            q = int(c * len(l))
            r[f"cut {c:.0%} at each end"] = near(scan(l[q:len(l) - q]), ref.k)
            r[f"cut {c:.0%}, best"] = scan(l[q:len(l) - q]).k
        for s in (4, 9, 12):
            b = F.smooth(ref.y, s)
            c = ref.scans[F.MAIN].scan(ref.y[None], b, double=True, curves=True)[3][0]
            c[~np.isfinite(c)] = -np.inf
            r[f"background {s} bins, best"] = float(ref.K[c.argmax()])
        for cy in (1, 2):
            S = F.Spectrum(n, np.exp(l), cycles=cy)
            r[f"at least {cy} cycles, best"] = S.k
        out[n] = dict(k=ref.k, length=ref.R, turns_in_window=ref.k * float(l[-1] - l[0]) / 2 / np.pi, **r)
        print(n, {k: round(v, 2) for k, v in out[n].items()}, flush=True)
    return out


def forces():
    from terms import solve_all, spectrum
    out = {}
    for n, N in zip(PT, (7, 6, 5, 4, 3)):
        c = "[Xe]4f14."
        ev, od = [f"{c}5d{N}", f"{c}5d{N - 1}.6s"], [f"{c}5d{N - 1}.6p"]
        at = solve_all(78, ev + od)
        count = nist(n)[0]
        from model import bare
        lab = (count["conf_i"].map(bare) + ">" + count["conf_k"].map(bare)).value_counts()
        m = {0: int(lab[[k for k in lab.index if ".6s>" in k][0]]), 1: int(lab[[k for k in lab.index if ".6s>" not in k][0]])}
        S0 = scan(np.log(count["wavenumber_cm"].to_numpy()))
        row = dict(k=S0.k, observed=peaks(S0), E_sp=(at[od[0]].E - at[ev[1]].E) * 219474.63, E_dp=(at[od[0]].E - at[ev[0]].E) * 219474.63, zeta_6p=at[od[0]].zeta(at[od[0]].index(6, 1)) * 219474.63, zeta_5d=at[ev[0]].zeta(at[ev[0]].index(5, 2)) * 219474.63)
        for tag, kw in (("full", {}), ("no spin-orbit", dict(zeta_scale=0.0)), ("no electrostatic splitting", dict(scale=1e-6))):
            A, B, L = spectrum(78, ev, od, atoms=at, **kw)
            pick = []
            for which in (0, 1):  # as many lines as listed, strongest first
                i = np.flatnonzero(L["ca"] == (1 if which == 0 else 0))
                pick.append(i[np.argsort(-L["gA"][i])[: m[which]]])
            row[tag] = peaks(scan(np.log(L["x"][np.concatenate(pick)])))
        out[n] = row
        print(n, {k: ([(round(a, 1), round(b, 2)) for a, b in v] if isinstance(v, list) else round(v, 2)) for k, v in row.items()}, flush=True)
    return out


def chance(trials=1500):
    """Clumped lists without a wave, one per ion: five in falling order; and following any fixed rule k = c/gap as closely as the real ones."""
    ks = []
    for n in PT:
        S = F.Spectrum(n, nist(n)[0]["wavenumber_cm"].to_numpy())
        S.cox = tuple(json.loads((FS / "results" / f"{n}.json").read_text())["cox"])
        Y, b = S.draw("cox", F.gen(n, 77), trials)
        ks.append(S.K[S.curve(F.MAIN, Y, b).argmax(1)])
    k = np.array(ks).T
    g = np.array([split(n)[1].mean() - split(n)[0].mean() for n in PT])
    obs = np.array([scan(np.log(nist(n)[0]["wavenumber_cm"].to_numpy())).k for n in PT])
    f = lambda q: np.std(np.log(q * g), axis=-1)
    fall = (np.diff(k, axis=1) < 0).all(1)
    out = dict(trials=trials, falling=int(fall.sum()), p_falling=float((fall.sum() + 1) / (trials + 1)), scatter=float(f(obs)), as_close=int((f(k) <= f(obs)).sum()), p_as_close=float(((f(k) <= f(obs)).sum() + 1) / (trials + 1)))
    print(out)
    return out


def shape():
    """Two arrays: |F|^2 has maxima where k D + t2 - t1 = 2 pi m; the envelope and the rule of three cycles choose m."""
    q, out = F.etv.SIGMA * np.log(10) / 160, {}
    for n in PT + OTHER:
        z = np.load(SL / "theory" / f"{n}.npz")
        from model import select
        i = select(z)
        big = z["table"][np.argsort(-z["table"][:, 1])[:2], 0].astype(int)
        hf = sorted((np.log(z["x"][i][z["array"][i] == a]) for a in big), key=np.mean)
        S = scan(np.concatenate(split(n)))
        out[n] = dict(k_two_arrays=S.k, k_three_cycles=6 * np.pi / S.R)
        for tag, p in (("measured", split(n)), ("hartree_fock", hf)):
            m, s = [v.mean() for v in p], [v.std() for v in p]
            c3 = [((v - v.mean()) ** 3).mean() for v in p]
            D, w = m[1] - m[0], s[0] ** 2 + s[1] ** 2
            K = S.K
            f = [np.exp(1j * K[:, None] * (v - v.mean())).mean(1) for v in p]
            turn = (K * D + np.unwrap(np.angle(f[1])) - np.unwrap(np.angle(f[0]))) / 2 / np.pi  # number of turns between the arrays
            env = np.abs(f[0]) * np.abs(f[1]) * (1 - np.exp(-(K * q) ** 2 / 2)) ** 2
            at = [int(np.argmin(np.abs(turn - j))) for j in range(1, 9) if turn[0] - .02 <= j <= turn[-1]]
            j = max(at, key=lambda a: env[a])
            k = K[np.argmin(np.abs(K - S.k))]
            i = int(np.argmin(np.abs(K - S.k)))
            order = int(round(turn[i]))
            out[n][tag] = dict(distance=float(D), widths=[float(v) for v in s], third_cumulants=[float(v) for v in c3], order=order, off_maximum=float(turn[i] - order), shift=float(k * D / 2 / np.pi - order),
                               shift_from_cumulants=float(k ** 3 * (c3[1] - c3[0]) / 12 / np.pi), envelope_best=float(np.sqrt(2 * np.log(1 + 2 * q * q / w)) / q), k_rule=float(K[j]), order_rule=int(round(turn[j])))
        print(n, round(S.k, 1), {t: {a: (np.round(b, 3).tolist()) for a, b in out[n][t].items() if a not in ("third_cumulants",)} for t in ("measured", "hartree_fock")}, flush=True)
    return out


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    for p in sys.argv[1:] or ["moves", "swap", "coverage", "forces", "chance", "shape"]:
        (OUT / f"{p}.json").write_text(json.dumps(globals()[p](), indent=1) + "\n")
