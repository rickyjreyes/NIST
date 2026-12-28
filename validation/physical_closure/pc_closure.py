"""Do transition groups supply q and n? (PROTOCOL.md, A4, A6, A7): python pc_closure.py. Writes closure.csv and results/closure.json.

Every rule is compared with chance: list i gets the groups of a list of another isoelectronic sequence and the same rule, with the length of list i."""
import json
import sys
from concurrent.futures import ProcessPoolExecutor

from pc_groups import CLASSES, charge_class, group_curve, pair_rule
from pc_lists import PC, SL, lines, np, pd, table
from pc_measure import CACHE, KG, Scan, kmin

ENERGY = {"Hartree-Fock": "ln HF", "Hartree-Fock with neighbour": "HF neighbour", "measured": "ln_measured", "size of the orbit": "size of the orbit", "Slater's rules": "Slater's rules", "hydrogen formula": "hydrogen formula"}
LOG = {"ln HF", "HF neighbour", "ln_measured"}
DRAWS = 2000


def scan_one(job):
    S = Scan(lines(*job)[0].wavenumber_cm.to_numpy(float))
    return S.k, S.R, S.N, S.curve()


def scans(workers=2):
    """Reference scan of all lists: DataFrame and curves"""
    f = CACHE / "scan.npz"
    T = table()
    T = T[T.scanned.astype(str) == "True"].reset_index(drop=True)
    if not f.exists():
        with ProcessPoolExecutor(workers) as ex:
            q = list(ex.map(scan_one, zip(T.spectrum, T.set), chunksize=4))
        np.savez_compressed(f, spectrum=T.spectrum.to_numpy(str), k=[a[0] for a in q], R=[a[1] for a in q], N=[a[2] for a in q], D=np.array([a[3] for a in q]))
    z = np.load(f)
    assert (z["spectrum"] == T.spectrum).all()
    T["k"], T["R"], T["N"] = z["k"], z["R"], z["N"]
    return T, z["D"]


def moments(d, col):
    """mean ln E, width, lines of the groups of one list"""
    v = d[col].to_numpy(float)
    with np.errstate(all="ignore"):
        m = v if col in LOG else np.log(np.abs(v))
    s = (d.width_measured if col == "ln_measured" else d["HF width"]).to_numpy(float)
    w = d.lines.to_numpy(float)
    ok = np.isfinite(m) & np.isfinite(s) & (w > 0)
    return m[ok], s[ok], w[ok]


def by_length(k, f, lows):
    """argmax of f over k >= low, for every low. Returns indices, -1 if there is none"""
    o = np.argsort(k)[::-1]
    best = np.empty(len(o), int)
    b = -1
    for i, j in enumerate(o):
        if f[j] > 0 and (b < 0 or f[j] > f[b]):
            b = j
        best[i] = b
    n = np.searchsorted(-k[o], -(np.asarray(lows) - 1e-9), side="right")
    return np.where(n > 0, best[np.maximum(n, 1) - 1], -1)


def pair_table(m, s, w):
    """All terms of the pair rule: k, n, ln q, a, b, weight"""
    q = pair_rule(m, s, w, 1e9, top=100000) or []
    return np.array(q, float).reshape(-1, 6)


def exchange(seq, charge, g, draws=DRAWS):
    """Partner lists: every isoelectronic sequence gets the predictions of another one, matched by charge"""
    U = np.unique(seq)
    pos = {u: np.flatnonzero(seq == u)[np.argsort(charge[seq == u], kind="stable")] for u in U}
    out = np.empty((draws, len(seq)), int)
    for d in range(draws):
        while True:
            p = g.permutation(len(U))
            if len(U) < 4 or (p != np.arange(len(U))).all():
                break
            if (p == np.arange(len(U))).mean() < .02:
                break
        for u, v in zip(U, U[p]):
            a, b = pos[u], pos[v]
            out[d, a] = b[np.argmin(np.abs(charge[a][:, None] - charge[b][None]), 1)]
    return out


def judge(V, partners, own=None):
    """V[i, j]: result for list i with the prediction of list j"""
    n = len(V)
    d = np.nanmean(np.diag(V) if own is None else own)
    z = np.nanmean(V[np.arange(n)[None], partners], 1)
    return dict(value=float(d), chance=float(z.mean()), sd=float(z.std()), p=float((np.sum(z >= d - 1e-12) + 1) / (len(z) + 1)))


def rules(T, G, col):
    """k of the pair rule and of the group rule for every list i (its length) with the groups of every list j; own details"""
    lows = np.array([kmin(r) for r in T.R])
    n = len(T)
    KP, KGR, own = np.full((n, n), np.nan), np.full((n, n), np.nan), []
    C = np.zeros((n, len(KG)))
    for j, name in enumerate(T.spectrum):
        m, s, w = moments(G[name], col)
        if len(m) < 2:
            own.append(None)
            continue
        q = pair_table(m, s, w)
        if len(q):
            i = by_length(q[:, 0], q[:, 5], lows)
            KP[:, j] = np.where(i >= 0, q[i, 0], np.nan)
            names = G[name].array.to_numpy()[np.isfinite(G[name][col].to_numpy(float)) & np.isfinite((G[name].width_measured if col == "ln_measured" else G[name]["HF width"]).to_numpy(float)) & (G[name].lines.to_numpy() > 0)]
            own.append((q[i[j]], names, m) if i[j] >= 0 else None)
        else:
            own.append(None)
        C[j] = group_curve(m, s, w)
        i = by_length(KG, C[j], lows)
        KGR[:, j] = np.where(i >= 0, KG[i], np.nan)
    return KP, KGR, C, own


def hits(K, k, t):
    H = (np.abs(np.log(K / k[:, None])) < t).astype(float)  # no prediction counts as a miss
    return H


def main():
    sys.path.insert(0, str(SL))
    from agreement import matrix
    T, D = scans()
    A = pd.read_csv(PC / "groups.csv.gz")
    n = A.groupby("spectrum").size()
    keep = T.spectrum.isin(n.index[n >= 2]).to_numpy()
    T, D = T[keep].reset_index(drop=True), D[keep]
    G = {a: d.reset_index(drop=True) for a, d in A.groupby("spectrum")}
    g = np.random.default_rng(20261225)
    k, seq, q = T.k.to_numpy(), T.electrons.to_numpy(), T.charge.to_numpy()
    P = exchange(seq, q, g)
    klass = np.array([charge_class(c) for c in q])
    out = dict(lists=len(T), rules={})
    R = T[["spectrum", "element", "Z", "charge", "electrons", "set", "N", "R", "k"]].copy()
    for tag, col in ENERGY.items():
        KP, KR, C, own = rules(T, G, col)
        M = matrix(D, C)
        o = {"pair rule, k within 3%": judge(hits(KP, k, .03), P), "pair rule, k within 10%": judge(hits(KP, k, .1), P), "group rule, k within 3%": judge(hits(KR, k, .03), P), "group rule, k within 10%": judge(hits(KR, k, .1), P), "group rule, curve": judge(M, P)}
        o["by charge"] = {f"{CLASSES[c]}+": dict(lists=int((klass == c).sum()), pair_3=float(np.diag(hits(KP, k, .03))[klass == c].mean()), group_3=float(np.diag(hits(KR, k, .03))[klass == c].mean()), chance_3=float(hits(KR, k, .03)[klass == c].mean()), curve=float(np.nanmean(np.diag(M)[klass == c]))) for c in range(len(CLASSES))}
        out["rules"][tag] = o
        t = {"Hartree-Fock": "HF", "Hartree-Fock with neighbour": "HFN", "measured": "measured", "size of the orbit": "size"}.get(tag)
        if t:
            R[f"k_pair_{t}"], R[f"k_groups_{t}"], R[f"curve_{t}"] = np.diag(KP), np.diag(KR), np.diag(M)
            R[f"n_{t}"] = [np.nan if a is None else a[0][1] for a in own]
            R[f"q_{t}"] = [np.nan if a is None else np.exp(a[0][2]) for a in own]
            R[f"pair_{t}"] = ["" if a is None else " | ".join(sorted((a[1][int(a[0][3])], a[1][int(a[0][4])]))) for a in own]
        print(tag, {a: tuple(round(v[x], 4) for x in ("value", "chance", "p")) for a, v in o.items() if a != "by charge"}, flush=True)
    R.to_csv(PC / "closure.csv", index=False, float_format="%.6g")
    (PC / "results" / "closure.json").write_text(json.dumps(out, indent=1) + "\n")
    for t in ("Hartree-Fock", "Hartree-Fock with neighbour", "measured"):
        print(t, {a: {b: round(c, 3) for b, c in v.items()} for a, v in out["rules"][t]["by charge"].items()})


if __name__ == "__main__":
    main()
