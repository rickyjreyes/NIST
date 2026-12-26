"""Checks of the molecule result, made after it was known: python sr_after.py -> results/after.json

1. Exchange only among molecules of one class (hydrides, oxides, fluorides, equal atoms).
2. The same nearest-molecule test as M7 with other single quantities.
3. Equal ratio at different energy against equal energy at different ratio.
4. The integer pattern that all rotators share."""
import json

import sr_molecules as M
from sr_atoms import DRAWS, NEAR, RES, SR, match, np, pd
from sr_potential import reduced


def within(X, group, r):
    n, pos = len(X), [np.flatnonzero(group == g) for g in np.unique(group)]
    z = np.empty(DRAWS)
    for t in range(DRAWS):
        i = np.arange(n)
        for p in pos:
            i[p] = r.permutation(p)
        z[t] = X[np.arange(n), i].mean()
    v = float(np.diag(X).mean())
    return dict(value=v, chance=float(z.mean()), p=float((np.sum(z >= v - 1e-12) + 1) / (DRAWS + 1)))


def main():
    r = np.random.default_rng(31)
    D, z, p = pd.read_csv(SR / "molecules.csv", keep_default_na=False), np.load(SR / "molecules.npz"), np.load(SR / "predictions.npz")
    O = z["curves"].astype(float)
    at = {m: i for i, m in enumerate(p["molecule"])}
    t = np.array([at[m] for m in z["molecule"]])
    P, Q = p["direct"][t].astype(float), p["one"][t].astype(float)
    k = D.k.astype(float).to_numpy()
    cls = np.array(["hydride" if b in "HD" or a == "D" else "equal atoms" if a == b else {"O": "oxide", "F": "fluoride"}[b] for a, b in zip(D.a, D.b)])
    mat = lambda X: np.array([[match(q, o) for q in X] for o in O])
    MD, MO, OO = mat(P), mat(Q), mat(O)
    near = lambda x: (np.abs(np.log(x[None] / k[:, None])) < NEAR).astype(float)
    kd, ko = D.k_direct.astype(float).to_numpy(), D.k_one.astype(float).to_numpy()
    o = {"exchange within a class": {"direct curve": within(MD, cls, r), "direct k within 3%": within(near(kd), cls, r), "one number, curve": within(MO, cls, r), "one number, k within 3%": within(near(ko), cls, r)}}
    o["by class"] = {c: dict(molecules=int((cls == c).sum()), direct=float(np.diag(MD)[cls == c].mean()), direct_k=float(np.diag(near(kd))[cls == c].mean()), one=float(np.diag(MO)[cls == c].mean()), one_k=float(np.diag(near(ko))[cls == c].mean()), ratio_low=float(D.ratio.astype(float)[cls == c].min()), ratio_high=float(D.ratio.astype(float)[cls == c].max())) for c in np.unique(cls)}
    fam = np.array(["-".join("H" if q == "D" else q for q in s) for s in zip(D.a, D.b)])
    w, B = np.log(D.omega.astype(float).to_numpy()), np.log(D.B.astype(float).to_numpy())
    mu = np.log([reduced(a, b) for a, b in zip(D.a, D.b)])
    X = {"omega / B": w - B, "omega": w, "B": B, "reduced mass": mu}
    best = {}
    for n, x in X.items():  # measured quantities
        d = np.abs(x[:, None] - x[None]) + 1e9 * (fam[:, None] == fam[None])
        best[n] = OO[np.arange(len(D)), d.argmin(1)]
    o["match with the molecule nearest in"] = {n: float(v.mean()) for n, v in best.items()}
    o["omega / B against"] = {n: M.flips(best["omega / B"] - best[n], r) for n in ("B", "reduced mass")}
    i, j = np.triu_indices(len(D), 1)
    ok = fam[i] != fam[j]
    i, j = i[ok], j[ok]
    dr, dw = np.abs(X["omega / B"][i] - X["omega / B"][j]), np.abs(w[i] - w[j])
    a, b = (dr < .03) & (dw > np.log(1.5)), (dw < .03) & (dr > np.log(1.5))
    same = lambda m: float((np.abs(np.log(k[i][m] / k[j][m])) < NEAR).mean())
    o["equal ratio, energies differ by more than 1.5"] = dict(pairs=int(a.sum()), median_energy_factor=float(np.exp(np.median(dw[a]))), match=float(OO[i[a], j[a]].mean()), same_k=same(a))
    o["equal energy, ratios differ by more than 1.5"] = dict(pairs=int(b.sum()), median_ratio_factor=float(np.exp(np.median(dr[b]))), match=float(OO[i[b], j[b]].mean()), same_k=same(b))
    oct_ = 2 * np.pi / np.log(2)
    m = np.round(k / oct_)
    hit = np.abs(np.log(k / (np.maximum(m, 1) * oct_))) < NEAR
    o["k at a whole number of turns per factor 2"] = dict(share=float(hit.mean()), which={int(q): int(((m == q) & hit).sum()) for q in np.unique(m[hit])}, by_class={c: float(hit[cls == c].mean()) for c in np.unique(cls)}, share_expected_for_even_spread=float(np.mean([min(1, 2 * NEAR * q / oct_) for q in k])))
    miss = np.diag(near(kd)) == 0
    o["direct misses"] = [dict(molecule=q, k=float(x), predicted=float(y), match=float(v)) for q, x, y, v in zip(z["molecule"][miss], k[miss], kd[miss], np.diag(MD)[miss])]
    (RES / "after.json").write_text(json.dumps(o, indent=1) + "\n")
    print(json.dumps(o, indent=1))


if __name__ == "__main__":
    main()
