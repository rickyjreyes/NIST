"""How firm is N4, the only positive endpoint that used the curvature term? python cr_neutral.py -> results/neutral.json

Examined data, after the fact. The 52 neutral atoms, predictions and frozen coefficients of ../curvature_torsion (levels.py), unchanged. Asked here:
1. the gain without single atoms, and without the three that carry most of it;
2. whether the geometry still adds something when conventional quantities may also enter squared (coefficients fitted on the other atoms, so no frozen numbers)."""
import json
import sys
from pathlib import Path

CR = Path(__file__).resolve().parent
sys.path.insert(0, str(CR.parent / "curvature_torsion"))
import levels as V  # noqa: E402
from levels import E, NEU, PRIMARY, SIZE, HF, np, pd  # noqa: E402


def main():
    rule = json.loads(V.RULE.read_text())
    T = V.measured(pd.read_csv(V.PRED))
    col = [c for c in E.EVERY if c in T] + NEU.LABELS
    Q = E.ions(T, least=1, top=10 ** 6, columns=col[:-len(NEU.LABELS)])
    for q in Q:
        q.P = np.column_stack([q.P, np.array([NEU.label(a) for a in q.arrays], float)])
    names, seq = np.array([q.name for q in Q]), np.array([q.electrons for q in Q])
    W = {k: [V.design(q, list(b), col) for q in Q] for k, b in rule["coefficients"].items()}
    var = np.array([w @ y ** 2 for _, y, w in W["known"]])
    err = {k: np.array([w @ (y - X @ np.array(list(rule["coefficients"][k].values()))) ** 2 for X, y, w in v]) for k, v in W.items()}
    out = dict(atoms=len(Q), dropped={}, flexible={})
    for t, (a, b) in dict(N3=("known", "known + geometry"), N4=("known + labels", "known + labels + geometry")).items():
        d = err[a] - err[b]
        big = np.argsort(-d)[:3]
        f = lambda keep: dict(gain=float(d[keep].sum() / var[keep].sum()), p=E.flips(d[keep] / var.mean(), seq[keep], 2, 20000)["p_better"])
        every = np.ones(len(Q), bool)
        one = [f(np.arange(len(Q)) != i) for i in range(len(Q))]
        three = every.copy()
        three[np.isin(names, ["Co_I", "Ni_I", "Pt_I"])] = False
        out["dropped"][t] = dict(all=f(every), largest_three=names[big].tolist(), **{"without Co, Ni, Pt": f(three)}, largest_p_without_one=max(x["p"] for x in one), that_one=str(names[int(np.argmax([x["p"] for x in one]))]))
    # coefficients from the other atoms; conventional columns linear, or linear and squared
    base = [c for c in rule["coefficients"]["known + labels"]]
    G = [c for c in rule["coefficients"]["known + labels + geometry"] if c not in base]

    def cv(square, geometry):
        D = [V.design(q, base, col) for q in Q]
        g = [V.design(q, G, col)[0] for q in Q]
        X = []
        for (x, y, w), h in zip(D, g):
            z = x
            if square:
                s = x[:, :-len(NEU.LABELS)] ** 2
                z = np.column_stack([x, s - (w @ s) / w.sum()])
            X.append(np.column_stack([z, h]) if geometry else z)
        e = np.empty(len(Q))
        A = [np.einsum("ij,i,ik->jk", x, w, x) for x, (_, _, w) in zip(X, D)]
        b = [x.T @ (w * y) for x, (_, y, w) in zip(X, D)]
        SA, Sb = sum(A), sum(b)
        for i, (_, y, w) in enumerate(D):
            M = SA - A[i]
            c = np.linalg.solve(M + 1e-3 * np.diag(np.diag(M)), Sb - b[i])
            e[i] = w @ (y - X[i] @ c) ** 2
        return e
    for t, s in (("linear", False), ("linear and squared", True)):
        a, b = cv(s, False), cv(s, True)
        out["flexible"][t] = dict(R2_conventional=float(1 - a.sum() / var.sum()), R2_with_geometry=float(1 - b.sum() / var.sum()), p=E.flips((a - b) / var.mean(), seq, 4, 20000)["p_better"])
    (CR / "results" / "neutral.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
