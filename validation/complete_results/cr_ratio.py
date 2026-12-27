"""The rule q = E2 / E1, k = 2 pi / ln q on all examined ions, and how easily some pair fits: python cr_ratio.py -> results/ratio.json, ratio_ions.csv

E1, E2: mean energies of the two line groups with the most lines (fixed without the target: Hartree-Fock energies, group sizes from the counting of states; or the measured mean energies).
Null: ions exchanged between isoelectronic sequences, 20,000 times."""
import json
from pathlib import Path

import numpy as np
import pandas as pd

CR = Path(__file__).resolve().parent
PC = CR.parent / "physical_closure"
DRAWS = 20000


def exchange(seq, r):
    """index arrays [draws, ions]: every ion gets a random ion of another random sequence"""
    n, out = len(seq), np.empty((DRAWS, len(seq)), int)
    u, c = np.unique(seq, return_inverse=True)
    pos = [np.flatnonzero(c == i) for i in range(len(u))]
    for t in range(DRAWS):
        p = r.permutation(len(u))
        for i, j in enumerate(p):
            out[t, pos[i]] = np.resize(pos[j], len(pos[i]))
    return out


def main():
    G, I = pd.read_csv(PC / "groups.csv.gz"), pd.read_csv(PC / "ions.csv").set_index("spectrum")
    out, T = {}, {}
    for name, col in (("calculated", "ln HF"), ("measured", "ln_measured")):
        rows = {}
        for s, d in G.groupby("spectrum"):
            d = d[np.isfinite(d[col]) & (d.lines > 0)]
            if s in I.index and len(d) >= 2:
                a = d.nlargest(2, "lines", keep="first")
                l = abs(a[col].iloc[0] - a[col].iloc[1])
                if l > 1e-6:
                    m, w = d[col].to_numpy(), d.lines.to_numpy()
                    i, j = np.triu_indices(len(m), 1)
                    q = np.abs(m[i] - m[j])
                    rows[s] = (2 * np.pi / l, q[q > 1e-6])
        N = list(rows)
        k, seq = I.k[N].to_numpy(), I.electrons[N].to_numpy()
        K = np.array([rows[s][0] for s in N])
        P = exchange(seq, np.random.default_rng(3))
        x, y = np.log(k) - np.log(k).mean(), np.log(K) - np.log(K).mean()
        c, z = float(x @ y / np.sqrt((x @ x) * (y @ y))), (y[P] @ x) / np.sqrt((x @ x) * (y @ y))
        # the same with the length of the list in ln E taken out of both: long lists allow lower k and hold wider ratios
        g = np.log(I.length[N].to_numpy(float))
        g = g - g.mean()
        e = lambda v: v - np.multiply.outer(v @ g / (g @ g), g)
        x1, y1, yp = e(x), e(y), e(y[P] - y[P].mean(1, keepdims=True))
        c1, z1 = float(x1 @ y1 / np.sqrt((x1 @ x1) * (y1 @ y1))), yp @ x1 / np.sqrt((x1 @ x1) * (yp ** 2).sum(1))
        h = lambda A: np.abs(np.log(A / k)) < .03
        zh = h(K[P]).mean(1)
        # any pair, any whole number up to 5
        fit = np.array([[(np.abs(np.log(2 * np.pi * np.arange(1, 6)[:, None] / rows[b][1][None] / k[i])) < .03).any() for b in N] for i in range(len(N))])
        zf = fit[np.arange(len(N)), P].mean(1)
        out[name] = dict(ions=len(N), median_k=float(np.median(k)), median_rule=float(np.median(K)), below_the_lowest_k_searched=float((K < 5).mean()),
                         correlation=dict(value=c, chance=float(z.mean()), p=float(((z >= c).sum() + 1) / (DRAWS + 1))), correlation_without_length=dict(value=c1, chance=float(z1.mean()), p=float(((z1 >= c1).sum() + 1) / (DRAWS + 1))),
                         within_3_percent=dict(value=float(h(K).mean()), chance=float(zh.mean()), p=float(((zh >= h(K).mean() - 1e-12).sum() + 1) / (DRAWS + 1))),
                         some_pair_and_n_up_to_5=dict(value=float(np.diag(fit).mean()), chance=float(zf.mean()), p=float(((zf >= np.diag(fit).mean() - 1e-12).sum() + 1) / (DRAWS + 1))))
        T[f"k_rule_{name}"] = pd.Series(K, N)
    pd.DataFrame(T).join(I[["electrons", "k"]]).rename_axis("spectrum").to_csv(CR / "ratio_ions.csv", float_format="%.6g")
    (CR / "results" / "ratio.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
