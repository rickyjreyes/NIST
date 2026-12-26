"""One peak followed from ion i to ion j. Added after A1 had failed (PROTOCOL.md, notes): python sr_peak.py [workers] -> peaks.csv, results/peaks.json

A1 used one stretch for the whole curve, with all pairs of groups. Each peak has its own pairs. With S(k) = sum_a S_a, P = |S|^2 and a peak P'(k) = 0,
moving the centres by d_a shifts the peak by  dk = - sum_a (d2P / dk d mu_a) d_a / P''.  With pairs in phase (k D_ab = 2 pi n_ab) this is
dk / k = - sum W_ab D_ab dD_ab / sum W_ab D_ab^2,  W_ab = |S_a||S_b|: the scale-winding relation with the weights of this peak.
Here the shift is followed in small steps. Control: the same shift in the opposite direction, which knows its size but not its sign."""
import json
import sys
from concurrent.futures import ProcessPoolExecutor

import sr_atoms as A
from sr_atoms import KG, PC, RES, SR, V, np, pd


def climb(D, i):
    while 0 < i < len(D) - 1 and max(D[i - 1], D[i + 1]) > D[i]:
        i += 1 if D[i + 1] > D[i - 1] else -1
    return i


def follow(l, d, k):
    """Place of the peak k when the lines l move by d"""
    n = int(np.clip(np.ceil(2 * k * np.abs(d - d.mean()).max()), 4, 40))
    i = int(np.abs(KG - k).argmin())
    for t in range(1, n + 1):
        S = V.scan(np.exp(l + d * t / n))
        D = np.nan_to_num(S.curve().astype(float), nan=-9.)
        i = climb(D, i)
    return float(KG[i])


def linear(l, q, d, k):
    """First-order shift of the peak, from the formula above"""
    s, h = np.array([[(np.exp(1j * (k + e) * l[q == a])).sum() for a in range(q.max() + 1)] for e in (-.02, 0, .02)]), .02
    P = lambda z: np.abs(z.sum()) ** 2
    G = lambda z, kk: 2 * np.real(np.conj(z.sum()) * 1j * kk * z)  # dP / d mu_a
    second = (P(s[2]) - 2 * P(s[1]) + P(s[0])) / h ** 2
    mixed = (G(s[2], k + h) - G(s[0], k - h)) / (2 * h)
    return float(-(mixed * d).sum() / second)


def one(job):
    i, j, a, b, ha, hb, ki = job
    a, b = A.common(a, b)
    (la, ga), (lb, gb) = A.lines(a), A.lines(b)
    both = sorted(set(ga) & set(gb) & set(ha) & set(hb))
    A_, B_ = np.isin(ga, both), np.isin(gb, both)
    la, ga, lb, gb = la[A_], ga[A_], lb[B_], gb[B_]
    q = np.searchsorted(both, ga)
    w = np.bincount(q)
    out = dict(source=i, target=j, k=ki)
    D = np.nan_to_num(V.scan(np.exp(lb)).curve().astype(float), nan=np.nan)
    at = lambda k: float(np.interp(k, KG, D, left=np.nan, right=np.nan) / np.nanmax(D))
    for name, d in (("calculated", np.array([hb[g] - ha[g] for g in both])), ("measured", np.array([lb[gb == g].mean() - la[ga == g].mean() for g in both]))):
        d = d - (w * d).sum() / w.sum()
        k = follow(la, d[q], ki)
        out |= {f"k_{name}": k, f"linear_{name}": ki + linear(la, q, d, ki), f"height_{name}": at(k), f"mirror_{name}": at(2 * ki - k)}
    return out | dict(height_same=at(ki), range=float(np.ptp(lb)))


def main(workers=4):
    from pc_ratios import holm
    L, G = A.levels(), pd.read_csv(PC / "groups.csv.gz")
    H = {n: A.centres(n, a, None) for n, a in G.groupby("spectrum")}
    P = pd.read_csv(SR / "pairs.csv")
    with ProcessPoolExecutor(workers) as ex:
        D = pd.DataFrame(ex.map(one, [(a, b, L[a], L[b], H[a], H[b], k) for a, b, k in zip(P.source, P.target, P.k_source)], chunksize=4))
    D.insert(2, "electrons", P.electrons)
    D.to_csv(SR / "peaks.csv", index=False, float_format="%.6g")
    r, o = np.random.default_rng(26), {}
    for name in ("calculated", "measured"):
        cell = 2 * np.pi / D.range
        shift = (D[f"k_{name}"] - D.k) / cell  # in units of the distance between neighbouring peaks
        m = (shift.abs() > .1) & D[f"mirror_{name}"].notna() & D[f"height_{name}"].notna()
        q = D[m]
        o[name] = dict(pairs=int(m.sum()), moved_less_than_a_tenth=int((shift.abs() <= .1).sum()), median_shift=float(shift[m].abs().median()), height_followed=float(q[f"height_{name}"].mean()), height_same_k=float(q.height_same.mean()), height_mirror=float(q[f"mirror_{name}"].mean()),
                       against_mirror=A.flips((q[f"height_{name}"] - q[f"mirror_{name}"]).to_numpy(), q.electrons.to_numpy(), r), against_same_k=A.flips((q[f"height_{name}"] - q.height_same).to_numpy(), q.electrons.to_numpy(), r),
                       formula_error=float(np.median(np.abs(q[f"linear_{name}"] - q[f"k_{name}"])[shift[m].abs() < .5] / cell[m][shift[m].abs() < .5])))
    t = [(n, c) for n in o for c in ("against_mirror", "against_same_k")]
    for (n, c), p in zip(t, holm(np.array([o[n][c]["p"] for n, c in t]))):
        o[n][c]["p_corrected"] = float(p)
    (RES / "peaks.json").write_text(json.dumps(o, indent=1) + "\n")
    print(json.dumps(o, indent=1))


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 4)
