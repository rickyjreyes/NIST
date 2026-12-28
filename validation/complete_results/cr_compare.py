"""Every mechanism on the same 86 molecules, same measured curves, same two scores: python cr_compare.py -> compare.csv, results/compare.json. After the evaluation; describes, tests nothing new.

Score 1: agreement of the curves (correlation of the square roots). Score 2: highest peak within 3%.
Also the sensitivity of the frozen endpoints: without ZnS, WebBook only, no uncertain constants."""
import json

import cr_blind as B
import cr_verify as V
from cr_models import CR, KG, RES, np, pd


def main():
    C, z = pd.read_csv(CR / "constants.csv", keep_default_na=False), np.load(CR / "predictions.npz")
    M = pd.read_csv(CR / "molecules.csv", keep_default_na=False)
    N = [f"{a}-{b}" for a, b in zip(C.a, C.b)]
    row = {n: i for i, n in enumerate(z["molecule"])}
    I = np.array([row[n] for n in N])
    T = pd.concat([C[["a", "b"]], pd.DataFrame(z["theory"][I], columns=z["columns"])], axis=1)
    D, P = np.load(CR / "molecules.npz")["curves"].astype(float), z["direct"][I].astype(float)
    S = [V.curve(V.transitions(V.energies(*q))) for q in C[V_COLS].to_numpy(float)]
    k, R = M.k.to_numpy(float), np.array([s[1] for s in S])
    ok = lambda r: V.K >= max(V.K[0], 6 * np.pi / r) - 1e-9
    peak = lambda q, r: V.K[np.nanargmax(np.where(ok(r), q, np.nan))]
    # all groups by change of v, with their widths, as smooth groups (conventional interference without inner structure)
    lev = np.stack([[T[f"E{v}_{n}"].to_numpy(float) for n in range(11)] for v in range(4)]).transpose(2, 0, 1)
    F = 1 - np.exp(-(V.K * 6 * np.log(10) / 160) ** 2 / 2)

    def groups(e, width=True):
        a = 0
        for d in range(4):
            x = np.log([abs(e[v + d, m] - e[v, p]) for v in range(4 - d) for m in range(11) for p in (m - 1, m + 1) if 0 <= p <= 10 and (d or m > p)])
            a = a + len(x) * np.exp(1j * V.K * x.mean() - (V.K * x.std()) ** 2 / 2 * width)
        return (np.abs(a) * F) ** 2
    old = np.load(CR.parent / "scale_relations" / "molecules.npz")
    oc = pd.read_csv(CR.parent / "scale_relations" / "constants.csv", keep_default_na=False)
    oc = oc.set_index(oc.a + "-" + oc.b).loc[list(old["molecule"])]
    rel = np.log(oc.omega / oc.B).to_numpy(float)
    near = [old["curves"][np.abs(rel - np.log(w / b)).argmin()].astype(float) for w, b in zip(T.omega, T.B)]
    G = B.generic()
    model = {
        "calculated rotation and vibration (B3LYP), all lines": [q for q in P],
        "typical curve of the 102 earlier molecules": [G[t == "hydride"] for t in M.kind],
        "earlier molecule with the nearest calculated ω/B": near,
        "calculated groups by change of v, position and width": [groups(e) for e in lev],
        "the same groups as points": [groups(e, False) for e in lev],
        "whole-number ladder 1, 2, 3, …": [V.loop(r, 0.) for r in R],
        "WCT loop, curvature–torsion 2/3 (circle)": [V.loop(r, 2 / 3) for r in R],
        "WCT loop with the k axis stretched by 0.8 to 1.2 (mean)": None,
    }
    out, one = {}, {}
    for n, q in model.items():
        if q is None:
            s = np.array([np.mean([V.like(V.loop(r, 2 / 3, t), d) for t in (.8, .9, 1.1, 1.2)]) for r, d in zip(R, D)])
            out[n] = dict(agreement=float(s.mean()), within_3_percent=None)
        else:
            s = np.array([V.like(np.where(ok(r), a, np.nan), d) for a, d, r in zip(q, D, R)])
            h = np.array([abs(np.log(peak(a, r) / v)) < .03 for a, r, v in zip(q, R, k)])
            out[n] = dict(agreement=float(s.mean()), within_3_percent=float(h.mean()))
        one[n] = s
    for n, c in (("one pair and a whole number", "k_pair"), ("k = 2π/ln q", "k_fundamental")):
        out[n] = dict(agreement=None, within_3_percent=float((np.abs(np.log(M[c].astype(float) / k)) < .03).mean()))
    X = pd.DataFrame(one)
    X.insert(0, "molecule", N)
    X.to_csv(CR / "compare.csv", index=False, float_format="%.5g")
    first = np.array(list(one)[0:1])[0]
    better = {n: int((s > one[first]).sum()) for n, s in one.items() if n != first}
    sens = {}
    for n, q in (("without ZnS", np.array(N) != "Zn-S"), ("WebBook only", (C.source == "WebBook").to_numpy()), ("nothing filled in or uncertain", ((C.filled == "") & ~C.note.str.startswith("uncertain")).to_numpy())):
        E, _ = B.endpoints(T[q].reset_index(drop=True), P[q], D[q], k[q], R[q], 40000)
        sens[n] = dict(molecules=int(q.sum())) | {a: {b: e[b] for b in ("value", "chance", "p") if b in e} for a, e in E.items()}
    o = dict(molecules=len(N), models=out, molecules_where_better_than_the_calculation=better, sensitivity=sens)
    (RES / "compare.json").write_text(json.dumps(o, indent=1, ensure_ascii=False, default=float) + "\n")
    print(json.dumps(o, ensure_ascii=False, default=lambda v: float(v)).replace("}, ", "},\n"))


V_COLS = ["omega", "omega_x", "B", "alpha", "D"]
if __name__ == "__main__":
    main()
