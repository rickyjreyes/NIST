"""The blind predictions of 88 ions against controls that keep conventional atomic structure: python cr_controls.py -> results/controls.json, controls_ions.csv

Examined data (both blind tests are over); the frozen predictions are used as they are. Whole isoelectronic sequences get the predictions of another sequence:
free: any other; same shell: only sequences whose open shell is of the same kind and row; neighbour: only sequences that differ by one or two electrons.
500,000 draws each, so that the smallest p is not set by the number of draws."""
import json
import sys

import cr_models as Z
from cr_models import CR, KG, NEAR, RES, np, pd
import cc_blind as C
import pc_blind as B
import pc_levels as V
from agreement import matrix
from pc_closure import by_length
from pc_measure import kmin

DRAWS = 500000
RULES = {"all calculated lines": "lines mixed", "all groups": "groups mixed", "one ratio, one whole number": "pairs mixed"}


def shell(electrons):
    """Kind and row of the open shell from the number of electrons (order of filling in ions)"""
    for top, name in ((4, "2s"), (10, "2p"), (12, "3s"), (18, "3p"), (28, "3d"), (30, "4s"), (36, "4p"), (46, "4d"), (48, "5s"), (54, "5p"), (68, "4f"), (78, "5d"), (200, "6s and beyond")):
        if electrons <= top:
            return name


def observed():
    N = pd.read_csv(CR.parent / "physical_closure" / "levels" / "blind.csv")
    N = N[N["calculated levels too"].astype(str) == "False"].spectrum.tolist()
    out = {}
    B.RAW = CR.parent / "physical_closure" / "levels" / "raw"
    for n in N:
        x, g, _ = V.observed(B.levels(n, True))
        out[n] = V.scan(x[V.visible(x, g)])
    P = {n: 0 for n in pd.read_csv(C.BL / "blind.csv").spectrum}
    B.RAW = C.RAW
    for n in P:
        x, g, _ = V.observed(B.levels(n, True))
        out[n] = V.scan(x[V.visible(x, g)])
    return out


def draws(M, seq, allowed, r):
    """Mean of M[i, j] over ions i, sequence of i replaced by a random allowed sequence (nearest ion of it in order of charge). Sequences without an allowed partner are left out"""
    U = np.unique(seq)
    pos = {u: np.flatnonzero(seq == u) for u in U}
    use, tables = [], []
    for u in U:
        W = [w for w in U if w != u and allowed(u, w)]
        if W:
            use += list(pos[u])
            tables.append(np.array([np.nansum([M[i, pos[w][min(a, len(pos[w]) - 1)]] for a, i in enumerate(pos[u])]) for w in W]))
    if not use:
        return None
    n = len(use)
    z = sum(t[r.integers(len(t), size=DRAWS)] for t in tables) / n
    v = float(np.nansum(np.diag(M)[use]) / n)
    hit = int(np.sum(z >= v - 1e-12))
    return dict(ions=n, sequences=len(tables), value=v, chance=float(z.mean()), sd=float(z.std()), exceedances=hit, draws=DRAWS, p=(hit + 1) / (DRAWS + 1))


def main():
    O = observed()
    N = list(O)
    pred = {}
    for f in (CR.parent / "physical_closure" / "levels" / "predictions.npz", C.PRED):
        z = np.load(f, allow_pickle=True)
        for a in z.files:
            n, w = a.split("~")
            pred.setdefault(n, {})[w] = z[a]
    N = [n for n in N if n in pred and O[n] is not None]
    e = np.array([C.numbers(n)[1] for n in N])
    k, low = np.array([O[n].k for n in N]), np.array([kmin(O[n].R) for n in N])
    D = np.array([O[n].curve() for n in N], float)
    r, out, T = np.random.default_rng(40), dict(ions=len(N), sequences=int(len(np.unique(e)))), pd.DataFrame(dict(spectrum=N, electrons=e, shell=[shell(a) for a in e], k=k))
    how = {"free": lambda a, b: True, "same shell": lambda a, b: shell(a) == shell(b), "neighbour": lambda a, b: abs(int(a) - int(b)) <= 2}
    for name, rule in RULES.items():
        o = {}
        if rule.startswith("pairs"):
            K = np.full((len(N),) * 2, np.nan)
            for j, a in enumerate(N):
                t = pred[a][rule]
                if len(t):
                    i = by_length(t[:, 0], t[:, 5], low)
                    K[:, j] = np.where(i >= 0, t[i, 0], np.nan)
        else:
            Q = np.array([pred[a][rule] for a in N], float)
            K = np.stack([KG[np.maximum(by_length(KG, np.nan_to_num(q), low), 0)] for q in Q], 1)
            M = matrix(D, Q)
            o["curve"] = {h: draws(M, e, f, r) for h, f in how.items()}
            T[f"match, {name}"] = np.diag(M)
        o["k within 3%"] = {h: draws((np.abs(np.log(K / k[:, None])) < NEAR).astype(float), e, f, r) for h, f in how.items()}
        T[f"k, {name}"] = np.diag(K)
        out[name] = o
    # k = 2 pi / ln q of the leading pair, without a whole number (n = 1)
    K1 = np.full((len(N),) * 2, np.nan)
    for j, a in enumerate(N):
        t = pred[a]["pairs mixed"]
        if len(t):
            K1[:, j] = 2 * np.pi / t[t[:, 5].argmax(), 2]
    out["k = 2 pi / ln q"] = {"k within 3%": {h: draws((np.abs(np.log(K1 / k[:, None])) < NEAR).astype(float), e, f, r) for h, f in how.items()}}
    T["k, 2 pi / ln q"] = np.diag(K1)
    T.to_csv(CR / "controls_ions.csv", index=False, float_format="%.5g")
    (RES / "controls.json").write_text(json.dumps(out, indent=1) + "\n")
    for a, b in out.items():
        if isinstance(b, dict):
            for c, d in b.items():
                for h, x in d.items():
                    print(f"{a:30s} {c:12s} {h:11s}", x and {q: round(w, 6) for q, w in x.items()})


if __name__ == "__main__":
    main()
