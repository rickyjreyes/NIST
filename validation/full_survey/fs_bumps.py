"""Do smooth transition arrays already give the frequency? python fs_bumps.py. Writes bumps.json. Written after the scans; explanatory, not a test of significance.

Every group of lines between the same two configurations becomes one Gaussian bump in ln x with the group's own mean, width and expected
number of lines. All structure inside the groups is gone; only their places and widths stay. A second version (`double`) allows two bumps in
groups of at least 60 lines, as fine-structure splitting of the outer electron would give. The simulated spectra are scanned like the
real one. For comparison, the same share for random clumps (`cox`), which know nothing about the groups.
"""
import json
import re
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from fs_data import lines
from fs_engine import FS, Spectrum, gen, lib, smooth

NAMES = ("Pt_IV", "Pt_V", "Pt_VI", "Pt_VII", "Pt_VIII", "Zr_I", "Hg_II", "Nb_I", "Ca_III", "Kr_III", "Fe_II", "Co_I", "Cu_II", "Ag_II")
N = 500


def groups(L):
    f = lambda s: re.sub(r"\.?\([^)]*\)|<[^>]*>|\*", "", str(s))
    return np.array([f(a) + ">" + f(b) for a, b in zip(L["conf_i"], L["conf_k"])])


def two(v, steps=300):
    """Two-Gaussian fit by expectation maximisation: weights, means, widths."""
    m, s, w = np.quantile(v, [.25, .75]), np.full(2, v.std() / 2), np.full(2, .5)
    for _ in range(steps):
        p = w * np.exp(-.5 * ((v[:, None] - m) / s) ** 2) / s
        p /= p.sum(1, keepdims=True) + 1e-300
        n = p.sum(0) + 1e-9
        w, m = n / n.sum(), (p * v[:, None]).sum(0) / n
        s = np.maximum(np.sqrt((p * (v[:, None] - m) ** 2).sum(0) / n), .02)
    return w / w.sum(), m, s


def job(name):
    L = lines(name)[0]
    d = json.loads((FS / "results" / f"{name}.json").read_text())
    S = Spectrum(name, L["wavenumber_cm"])
    S.cox = tuple(d["cox"])
    l, G, g = np.log(L["wavenumber_cm"].to_numpy()), groups(L), gen(name, 40)
    u, i, n = np.unique(G, return_inverse=True, return_counts=True)
    Y, Z = np.zeros((N, S.n)), np.zeros((N, S.n))
    pair = {j: two(l[i == j]) for j in range(len(u)) if n[j] >= 60}
    for r in range(N):
        out, alt = [], []
        for j in range(len(u)):
            v, m = l[i == j], g.poisson(n[j])
            if j in pair:
                w, a, b = pair[j]
                h = (g.random(m) > w[0]).astype(int)
                alt.append(g.normal(a[h], b[h]))
            out.append(g.normal(v.mean(), v.std(ddof=1), m) if n[j] >= 5 else g.choice(v, m) + g.normal(0, .1, m))
            if j not in pair:
                alt.append(out[-1])
        for M, q in ((Y, np.concatenate(out)), (Z, np.concatenate(alt))):
            M[r] = S.hist(q[(q >= S.lo) & (q <= S.lo + S.R)], S.n)
    near = 2 * np.pi / S.R / 2  # half the width of a peak
    D, D2 = S.curve(1, Y), S.curve(1, Z)
    E = S.curve(1, *S.draw("cox", gen(name, 41), N))
    k, c = S.K[D.argmax(1)], S.K[E.argmax(1)]
    k2 = S.K[D2.argmax(1)]
    big = sorted(((int(n[j]), u[j], float(np.exp(l[i == j].mean())), float(l[i == j].std()), [float(np.exp(q)) for q in np.sort(pair[j][1])] if j in pair else None) for j in range(len(u))), reverse=True)[:3]
    gap = np.diff(np.unique(l)).max()
    return dict(spectrum=name, lines=S.N, k=S.k, cycles=d["cycles"], stable=d["stable"], groups=len(u), largest_groups=[dict(lines=a, group=b, centre_cm=x, width_ln=w, double_centres_cm=t) for a, b, x, w, t in big], widest_gap_ln=float(gap),
                median_k_bumps=float(np.median(k)), same_k_bumps=float((np.abs(k - S.k) <= near).mean()), same_k_clumps=float((np.abs(c - S.k) <= near).mean()), median_height_ratio=float(np.median(D.max(1)) / S.obs), as_high_bumps=float((D.max(1) >= S.obs).mean()), double=dict(median_k=float(np.median(k2)), same_k=float((np.abs(k2 - S.k) <= near).mean()), median_height_ratio=float(np.median(D2.max(1)) / S.obs), as_high=float((D2.max(1) >= S.obs).mean())), height_at_k_ratio=float(np.median(D[:, np.argmin(np.abs(S.K - S.k))]) / S.obs))


if __name__ == "__main__":
    lib()
    with ProcessPoolExecutor(2) as ex:
        R = list(ex.map(job, NAMES))
    (FS / "bumps.json").write_text(json.dumps(R, indent=1) + "\n")
    for r in R:
        print(f"{r['spectrum']:8s} N {r['lines']:5d} k {r['k']:6.2f} cycles {r['cycles']:5.1f} | bumps: same k {r['same_k_bumps']:.0%} (clumps {r['same_k_clumps']:.0%}) median k {r['median_k_bumps']:.1f} height {r['median_height_ratio']:.2f} as high {r['as_high_bumps']:.0%} | double: same k {r['double']['same_k']:.0%} median k {r['double']['median_k']:.1f} height {r['double']['median_height_ratio']:.2f} as high {r['double']['as_high']:.0%} | " + "; ".join(f"{q['lines']} {q['group']} @{[round(t) for t in q['double_centres_cm'] or [q['centre_cm']]]}" for q in r["largest_groups"][:2]))
