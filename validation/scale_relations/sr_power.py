"""Power of M3 to M7, with simulated constants and before the measured ones were read: python sr_power.py [workers] -> results/power.json

The five constants of every molecule are the calculated ones times exp(normal(0, error)); "exchanged": the constants of another molecule, where nothing should pass."""
import json
import sys
from concurrent.futures import ProcessPoolExecutor

import sr_molecules as M
from sr_atoms import NEAR, RES, SR, match, np, pd

DRAWS, REPEATS = 200, 6


def one(job):
    error, seed = job
    r = np.random.default_rng([33, seed, int(error * 1000) if error is not None else 9999])
    T, z = pd.read_csv(SR / "predictions.csv", keep_default_na=False), np.load(SR / "predictions.npz")
    fam = np.array(["-".join("H" if q == "D" else q for q in s) for s in zip(T.a, T.b)])
    t = T[M.C5].to_numpy(float)
    c = t[r.permutation(len(t))] if error is None else t * np.exp(r.normal(0, error, t.shape))
    S = [M.scan(M.levels(*q)) for q in c]
    k, O = np.array([a for a, _ in S]), np.array([b for _, b in S], float)
    M.DRAWS = DRAWS
    near = lambda p: (np.abs(np.log(p[None] / k[:, None])) < NEAR).astype(float)
    mat = lambda X: np.array([[match(p, o) for p in X.astype(float)] for o in O])
    out = {n: M.exchange(m, fam, r) for n, m in (("M3", mat(z["direct"])), ("M4", near(T.k_direct.to_numpy())), ("M5", mat(z["one"])), ("M6", near(T.k_one.to_numpy())))}
    out = {n: dict(value=e["value"], chance=e["chance"], z=(e["value"] - e["chance"]) / e["sd"]) for n, e in out.items()}
    OO, q, w = mat(O), np.log(t[:, 0] / t[:, 2]), np.log(t[:, 0])
    d = []
    for j in range(len(t)):
        o = np.flatnonzero(fam != fam[j])
        a, b = o[np.argsort(np.abs(q[o] - q[j]))], o[np.argsort(np.abs(w[o] - w[j]))]
        d.append(OO[j, a[0]] - OO[j, b[0] if b[0] != a[0] else b[1]])
    out["M7"] = dict(value=float(np.mean(d)), chance=0., z=float(np.mean(d) / (np.std(d) / len(d) ** .5)))
    return error, out


if __name__ == "__main__":
    assert not (SR / "constants.csv").exists()
    E = [.01, .03, .1, .3, None]
    with ProcessPoolExecutor(int(sys.argv[1]) if len(sys.argv) > 1 else 4) as ex:
        q = list(ex.map(one, [(e, s) for s in range(REPEATS) for e in E]))
    o = {("exchanged" if e is None else f"error {e:.0%}"): {n: dict(value=float(np.mean([x[n]["value"] for f, x in q if f == e])), chance=float(np.mean([x[n]["chance"] for f, x in q if f == e])), above_2_6_sigma=float(np.mean([x[n]["z"] > 2.6 for f, x in q if f == e]))) for n in ("M3", "M4", "M5", "M6", "M7")} for e in E}
    (RES / "power.json").write_text(json.dumps(o, indent=1) + "\n")
    print(json.dumps(o, indent=1))
