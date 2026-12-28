"""The six spectra of the 20-million study in their original window, 5,000 to 50,000 per cm: observed against conventional theory.
python old_window.py. Writes old_window.json, old_window.npz. 400 theoretical versions with the known error of the theory."""
import json

from ordinary import F, SL, TH, ion, np, select, spread
from fs_data import lines as nist

SIX = ["Fe_II", "Co_I", "Cu_II", "Ag_II", "Co_II", "Ti_I"]
LO, HI = 5e3, 5e4


def main(trials=400):
    out, keep = {}, {}
    for name in SIX:
        x = nist(name)[0]["wavenumber_cm"].to_numpy()
        x = x[(x >= LO) & (x <= HI)]
        S = F.Spectrum(name, np.r_[LO * 1.000001, x, HI * .999999])
        d, (Z, N) = dict(np.load(TH / f"{name}.npz")), ion(name)
        g, sd = F.gen(name, 41), spread(Z - N)
        conf = sorted({c for a in d["arrays"] for c in str(a).split(">")})
        pair = np.array([[conf.index(c) for c in str(a).split(">")] for a in d["arrays"]])
        a, sign = d["array"].astype(int), np.where(d["reverse"], -1.0, 1.0)

        def counts(shift, noise):
            y = np.abs(sign * d["x"] + shift[pair[a, 1]] - shift[pair[a, 0]])
            l = np.log(np.maximum(y[select(dict(d, gA=d["gA"] * noise))], 1))
            return np.histogram(l, S.n, (S.lo, S.lo + S.R))[0].astype(float)
        Y = np.array([counts(np.zeros(len(conf)), 1.0)] + [counts(g.normal(0, sd, len(conf)), np.exp(g.standard_normal(len(a)))) for _ in range(trials)])
        C = S.curve(F.MAIN, Y)
        C = np.where(np.isfinite(C), C, 0)
        best, o = S.K[C.argmax(1)], S.curve_main
        r = np.array([np.corrcoef(o[::4], c[::4])[0, 1] for c in C])
        n = Y.sum(1)
        band = lambda t: (float((np.abs(np.log(best[1:] / S.k)) < t).mean()))
        p0 = lambda t: float((np.abs(np.log(S.K / S.k)) < t).mean())
        out[name] = dict(lines=int(len(x)), k=S.k, k_theory=float(best[0]), match=float(r[0]), match_versions=[float(v) for v in np.percentile(r[1:], [16, 50, 84])], within_5pct=band(.05), chance_5pct=p0(.05), height=float(S.obs / len(x)), height_theory=float(C[0].max() / n[0]),
                         p_height=float((np.sum(C[1:].max(1) / n[1:] >= S.obs / len(x)) + 1) / (trials + 1)), best_versions=[float(v) for v in np.percentile(best[1:], [5, 16, 50, 84, 95])], lines_theory=int(n[0]))
        keep |= {f"{name}_K": S.K, f"{name}_obs": o / len(x), f"{name}_theory": C[0] / n[0], f"{name}_mean": (C[1:] / n[1:, None]).mean(0)}
        print(name, {k: (np.round(v, 3).tolist() if isinstance(v, (list, float)) else v) for k, v in out[name].items()}, flush=True)
    # six against six: is the own theory the best match?
    M = np.array([[np.corrcoef(np.interp(np.arange(9, 80, .1), keep[f"{a}_K"], keep[f"{a}_obs"]), np.interp(np.arange(9, 80, .1), keep[f"{b}_K"], keep[f"{b}_theory"]))[0, 1] for b in SIX] for a in SIX])
    from itertools import permutations
    z = np.array([M[np.arange(6), list(p)].mean() for p in permutations(range(6))])
    out["six_by_six"] = dict(matrix=M.tolist(), own=float(np.diag(M).mean()), others=float((M.sum() - np.trace(M)) / 30), p=float((z >= np.diag(M).mean() - 1e-12).mean()))
    print(np.round(M, 2), out["six_by_six"]["own"], out["six_by_six"]["others"], out["six_by_six"]["p"])
    (SL / "old_window.json").write_text(json.dumps(out, indent=1) + "\n")
    np.savez_compressed(SL / "old_window.npz", **{k: v.astype(np.float32) for k, v in keep.items()})


if __name__ == "__main__":
    main()
