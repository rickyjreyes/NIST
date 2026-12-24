"""How well are survey spectra predicted from their neighbours alone? python transfer_test.py. Writes transfer_seen.json, transfer_seen.csv.

For every survey spectrum its own list is ignored (transfer.py): only Z, charge and number of lines are used. This is the rehearsal of the
frozen test on lists that nobody has opened.
"""
import json

from agreement import matrix, test
from candidates import BETA, Curves, Data, F, KG, SL, held_out, np, pd, table
from observed_theory import full, trimmed

DIR = SL / "transfer"


def curve(x):
    """Curve on the grid KG, best k; None if the window is too short."""
    x = trimmed(np.unique(x))
    if len(x) < 20 or np.log(x[-1] / x[0]) < .3:
        return None
    S = F.Spectrum("theory", x)
    return full(S), S.k


def main():
    g = np.random.default_rng(20261224)
    T = table()
    obs = {n: np.load(SL / "match" / f"{n}.npz") if (SL / "match" / f"{n}.npz").exists() else None for n in T.spectrum}
    own = {}
    for n, z in obs.items():
        if z is None:
            from fs_data import lines as nist
            own[n] = full(F.Spectrum(n, nist(n)[0]["wavenumber_cm"].to_numpy()))
        else:
            own[n] = z["obs"]
    out, rows = {}, []
    for tag, end in (("neighbour", ""), ("rule", "~rule")):
        C, K, src = {}, {}, {}
        for n in T.spectrum:
            f = DIR / f"{n}{end}.npz"
            if not f.exists():
                continue
            z = np.load(f)
            if (tag == "rule") != (str(z["source"]) == "rule") or (tag == "rule" and int(z["available"]) < int(z["lines"])):
                continue
            q = curve(z["x"])
            if q:
                C[n], K[n], src[n] = q[0], q[1], str(z["source"])
        nn = list(C)
        if len(nn) < 5:
            continue
        M = matrix([own[n] for n in nn], [C[n] for n in nn])
        out[tag] = test(M, g)
        for i in (0, 1):
            m = [n for n in nn if obs[n] is not None]
            out[f"{tag}, twin{i}"] = test(matrix([obs[n][f"twin{i}"] for n in m], [C[n] for n in m]), g)
        S = np.zeros((len(T), len(KG)))
        for i, n in enumerate(T.spectrum):
            if n in C:
                c = np.nan_to_num(C[n].astype(float))
                S[i] = c / c.max()
        D = Data(T, T.k, T.Z.to_numpy())
        L = Curves(S)
        G = L.gains(D)
        on, ch = S.max(1) > 0, T.charge.to_numpy()
        out[tag] |= dict(gain=float(held_out(G, D.fold).sum()), b=float(BETA[G.sum(1).argmax()]), b_by_charge={k: float(BETA[G[:, on & (ch >= lo) & (ch <= hi)].sum(1).argmax()]) for k, (lo, hi) in (("0-1", (0, 1)), ("2+", (2, 99)))})
        k = T.set_index("spectrum").k
        r = np.abs(np.log(np.array([k[n] / K[n] for n in nn])))
        sh = np.array([np.abs(np.log(k[nn].to_numpy() / g.permutation([K[n] for n in nn]))) for _ in range(5000)])
        out[tag] |= {f"within_{int(100 * t)}pct": [float((r < t).mean()), float((sh < t).mean())] for t in (.03, .1)}
        for i, n in enumerate(nn):
            rows.append(dict(spectrum=n, how=tag, source=src[n], match=M[i, i], others=(M[i].sum() - M[i, i]) / (len(nn) - 1), k=k[n], k_predicted=K[n], charge=int(T.charge[T.spectrum == n].iloc[0]), lines=int(T.lines[T.spectrum == n].iloc[0])))
    Q = pd.DataFrame(rows)
    Q.to_csv(SL / "transfer_seen.csv", index=False, float_format="%.4g")
    (SL / "transfer_seen.json").write_text(json.dumps(out, indent=1) + "\n")
    for k, v in out.items():
        print(k, {a: (round(b, 4) if isinstance(b, float) else b) for a, b in v.items()})
    print(Q.groupby(["how", pd.cut(Q.charge, [-1, 0, 1, 2, 3, 5, 8, 40])], observed=True).match.agg(["mean", "size"]).T.round(2).to_string())


if __name__ == "__main__":
    main()
