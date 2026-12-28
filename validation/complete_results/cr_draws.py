"""Five statements whose p stood at the limit of 2,000 simulations, repeated with more: python cr_draws.py -> results/draws.json. Same data, statistic and null as in ../curvature_torsion"""
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

CR = Path(__file__).resolve().parent
CT = CR.parent / "curvature_torsion"
sys.path.insert(0, str(CT))
import unused as U  # noqa: E402
import levels as V  # noqa: E402
from levels import E, HF, PRIMARY, np, pd  # noqa: E402
from compare import Lists, null_within  # noqa: E402

DRAWS, STEP = 40000, 2000


def order(T, seed, **k):
    col = [c for c in E.EVERY if c in T]
    Q, c = E.ions(T, columns=col, **k), col.index(PRIMARY)
    own = np.mean([E.order(q, q.P[:, c]) for q in Q])
    hit = 0
    for s in range(DRAWS // STEP):
        ex = E.exchange([q.arrays for q in Q], [q.electrons for q in Q], STEP, seed + s)
        hit += int((np.mean([E.order(q, q.P[:, c][k]) for q, k in zip(Q, ex)], 0) >= own - 1e-12).sum())
    return dict(value=float(own), exceedances=hit, draws=DRAWS, p=(hit + 1) / (DRAWS + 1))


def curves(T):
    G = [U.look(n) for n in T.spectrum.unique()]
    P = pd.concat([m.assign(spectrum=n).rename_axis("array").reset_index() for n, m, _, _ in G])
    T = T.drop(columns=[c for c in P if c in T and c not in ("spectrum", "array")]).merge(P, on=["spectrum", "array"], how="left")
    return T, Lists(T, {n: q for n, _, _, q in G if q is not None})


def tail(L, version):
    f = lambda q: dict(value=float(q[0]), exceedances=int((q[1:] >= q[0] - 1e-12).sum()), draws=len(q) - 1, p=float((np.sum(q[1:] >= q[0] - 1e-12) + 1) / len(q)))
    M, H = null_within(L, version, 20000)
    return f(M.mean(1)), f(np.nanmean(np.abs(H) < .1, 1))


def main():
    T, L = curves(pd.read_csv(U.PRED))
    with ProcessPoolExecutor(4) as ex:
        a = ex.submit(order, T, 900, least=U.LEAST)
        b = ex.submit(order, V.measured(pd.read_csv(V.PRED)), 950, least=1, top=10 ** 6)
        c, d = ex.submit(tail, L, HF), ex.submit(tail, L, "measured")
        out = dict(E1=a.result(), C2=c.result()[0], C3=c.result()[1], C4=d.result()[0], NC2=b.result())
    (CR / "results" / "draws.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
