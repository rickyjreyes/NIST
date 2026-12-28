"""Law tests of PROTOCOL.md section 2 and power (section 7). Writes laws.json."""
import itertools
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from os import environ

environ.setdefault("OMP_NUM_THREADS", "1")
environ.setdefault("OPENBLAS_NUM_THREADS", "1")
from curves import *  # noqa: F403,E402
from relations import holm  # noqa: E402

NEUTRAL = 2.0
ENDS = np.arange(5.0, 80.0, 1.0)
LAWS = np.array(list(itertools.product(ENDS, ENDS)))
K0 = np.geomspace(0.1, 480, 1700)
NUMER = ["Z", "electrons", "outside_core", "n_d", "2S+1", "2L+1", "2J+1"]
DENOM = ["1", "valence_n", "charge+1", "2S+1", "L+1"]
KIN = {"n_d": "d", "2S+1": "S", "2L+1": "L", "L+1": "L"}


def cell(k):
    return np.clip(np.rint((k - K[0]) / (K[1] - K[0])).astype(int), 0, len(K) - 1)


def index_linear(x):
    """[law, spectrum] grid index of k; laws are given by k at the smallest and largest x."""
    u = (x - x.min()) / np.ptp(x)
    return cell(LAWS[:, :1] + (LAWS[:, 1:] - LAWS[:, :1]) * u)


def index_harmonic(h):
    """[k0, spectrum] grid index of k0 h; len(K) means neutral (outside 5 to 79, or no level)."""
    k = K0[:, None] * np.nan_to_num(h)
    return np.where((k >= 5) & (k <= 79), cell(k), len(K))


def pad(a):
    return np.concatenate([a, np.full(a.shape[:-1] + (1,), NEUTRAL, a.dtype)], -1)


def load_curves(names):
    z = [np.load(OUT / f"{n}.npz") for n in names]
    return pad(np.array([a["obs"] for a in z])), [pad(a["sim"].astype(np.float32)) for a in z]


def p_of(null, obs):
    return float(((null >= obs).sum() + 1) / (len(null) + 1))


def summed(sim, idx, which):
    """[simulation, law] summed over the spectra in which."""
    s = 0.0
    for i in which:
        s = s + sim[i][:, idx[:, i]]
    return s


def test(obs, sim, idx, perms, groups=None):
    """T, p_structure, p_config, held-out score."""
    n = len(obs)
    t = sum(obs[i][idx[:, i]] for i in range(n))
    out = dict(n=n, T=float(t.max()), best=int(t.argmax()))
    tot = summed(sim, idx, range(n))
    out["p_structure"] = p_of(tot.max(1), out["T"])
    s = np.zeros((len(perms), len(idx)), np.float32)
    for j in range(n):  # spectrum perms[:, j] gets the property of spectrum j
        s += np.stack([obs[i][idx[:, j]] for i in range(n)])[perms[:, j]]
    out["p_config"] = p_of(s.max(1), out["T"])
    for lab, g in (groups or {}).items():
        out[lab] = held_out(obs, sim, idx, tot, t, g)
    return out


def held_out(obs, sim, idx, tot, t, g):
    so, sn, rows = 0.0, 0.0, np.arange(len(tot))
    for q in np.unique(g):
        w = np.flatnonzero(g == q)
        a = sum(obs[i][idx[:, i]] for i in w)
        so += a[(t - a).argmax()]
        b = summed(sim, idx, w)
        sn = sn + b[rows, (tot - b).argmax(1)]
    return dict(score=float(so), expected=float(np.mean(sn)), p=p_of(sn, so))


def perms_of(n, T, stream):
    g = etv.rng_for(1100 + stream, n)
    return np.stack([g.permutation(n) for _ in range(T)])


def quantity(T, q):
    v = {"1": 1.0, "charge+1": T["charge"] + 1, "2S+1": 2 * T["S"] + 1, "2L+1": 2 * T["L"] + 1, "2J+1": 2 * T["J"] + 1, "L+1": T["L"] + 1}
    return np.broadcast_to(np.asarray(v[q] if q in v else T[q], float), len(T)).copy()


def harmonic_laws(T):
    """name -> h = n/j for every spectrum (nan: no level)."""
    out = {}
    for a, b in itertools.product(NUMER, DENOM):
        if a == b or (KIN.get(a) and KIN.get(a) == KIN.get(b)):
            continue
        n, j = quantity(T, a), quantity(T, b)
        out[f"{a} / {b}"] = np.where((n > 0) & (j <= 6), n / j, np.nan)
    return out


def linear_job(a):
    prop, setname, names, x, groups = a
    obs, sim = load_curves(names)
    r = test(obs, sim, index_linear(x), perms_of(len(names), 4000, 0), groups)
    u, (k1, k2) = x, LAWS[r["best"]]
    r |= dict(property=prop, set=setname, k_at_min=float(k1), k_at_max=float(k2), slope=float((k2 - k1) / np.ptp(u)), intercept=float(k1 - (k2 - k1) / np.ptp(u) * u.min()),
              constant_law_T=float(max(sum(obs[i][idx] for i in range(len(obs))) for idx in cell(ENDS))))
    return r


def harmonic_job(a):
    setname, names, H, g = a
    obs, sim = load_curves(names)
    n, laws = len(names), list(H)
    idx = np.concatenate([index_harmonic(H[q]) for q in laws])
    t = sum(obs[i][idx[:, i]] for i in range(n))
    per = {q: dict(T=float(v.max()), k0=float(K0[v.argmax()])) for q, v in zip(laws, t.reshape(len(laws), -1))}
    null, perm = [], []
    P = perms_of(n, 1000, 1)
    for i in range(len(laws)):
        w = slice(i * len(K0), (i + 1) * len(K0))
        a = summed(sim, idx[w], range(n)).max(1)
        s = np.zeros((len(P), len(K0)), np.float32)
        for j in range(n):
            s += np.stack([obs[m][idx[w][:, j]] for m in range(n)])[P[:, j]]
        null.append(a), perm.append(s.max(1))
        per[laws[i]] |= dict(p_structure=p_of(a, per[laws[i]]["T"]), p_config=p_of(perm[-1], per[laws[i]]["T"]))
    T = max(v["T"] for v in per.values())
    out = dict(set=setname, n=n, laws=per, best=max(per, key=lambda q: per[q]["T"]), T=T, p_structure=p_of(np.max(null, 0), T), p_config=p_of(np.max(perm, 0), T))
    few = [s[:1000] for s in sim]
    out["leave_element_out"] = held_out(obs, few, idx, summed(few, idx, range(n)), t, g)
    return out


def power_job(a):
    names, x, A, seed, reps = a
    g = np.random.default_rng([1200, seed, int(100 * A)])
    ends = g.uniform(15, 60, (reps, 2))
    u = (x - x.min()) / np.ptp(x)
    obs = np.empty((reps, len(names), len(K) + 1), np.float32)
    sim = []
    for i, n in enumerate(names):
        S = setup(LINES[n] if n in LINES else load(n))
        z = np.load(OUT / f"{n}.npz")
        k = ends[:, 0] + (ends[:, 1] - ends[:, 0]) * u[i]
        Y = cox160(S, etv.rng_for(seed_of(n, 1300 + seed), int(100 * A)), reps, *cox_of(n), (A, k[:, None], g.uniform(-np.pi, np.pi, (reps, 1))))
        obs[:, i] = pad(ranks(z["D"], curve(S, Y)))
        sim.append(pad(z["sim"].astype(np.float32)))
    idx = index_linear(x)
    crit = np.quantile(summed(sim, idx, range(len(names))).max(1), .95)
    P, hit = perms_of(len(names), 400, 2), []
    for o in obs:
        t = sum(o[i][idx[:, i]] for i in range(len(names))).max()
        s = np.zeros((len(P), len(idx)), np.float32)
        for j in range(len(names)):
            s += o[:, idx[:, j]][P[:, j]]
        hit.append((t >= crit, p_of(s.max(1), t) < .05))
    return hit


LINES = {}


def main():
    T = table()
    D = T[T.d_row > 0]
    prim = D.drop(TRIO)
    el = lambda q: np.array([n.split("_")[0] for n in q.index])
    jobs = [("n_d", "primary", list(prim.index), prim.n_d.to_numpy(float), {"leave_element_out": el(prim), "leave_row_out": prim.d_row.to_numpy()})]
    r3 = D[D.d_row == 3]
    jobs.append(("n_d", "3d row", list(r3.index), r3.n_d.to_numpy(float), {"leave_element_out": el(r3), "leave_n_d_out": r3.n_d.to_numpy()}))
    r3p = r3.drop(TRIO)
    jobs.append(("n_d", "3d row without trio", list(r3p.index), r3p.n_d.to_numpy(float), {"leave_element_out": el(r3p)}))
    for s, q in (("d-block", D), ("all", T)):
        for p in PROPS + CONTROLS:
            w = q[q[p].notna()]
            if s == "all" and p in ("d_change_share", "d_lower_mean"):
                continue
            jobs.append((p, s, list(w.index), w[p].to_numpy(float), {"leave_element_out": el(w)}))
    with ProcessPoolExecutor(4) as ex:
        L = list(ex.map(linear_job, jobs))
        H = list(ex.map(harmonic_job, [(s, list(q.index), harmonic_laws(q), el(q)) for s, q in (("d-block", D), ("primary", prim), ("all", T))]))
    for s in ("d-block", "all"):
        w = [r for r in L if r["set"] == s and r["property"] in PROPS]
        for r, h in zip(w, holm([r["p_config"] for r in w])):
            r["p_config_holm"] = float(h)
    (HERE / "laws.json").write_text(json.dumps(dict(primary=L[0], linear=L[1:], harmonic=H), indent=1) + "\n")
    show = lambda r: f"{r['set']:20s} {r['property']:22s} n={r['n']:2d} T={r['T']:6.1f} (one k: {r['constant_law_T']:5.1f}) k {r['k_at_min']:.0f}->{r['k_at_max']:.0f} structure {r['p_structure']:.3f} config {r['p_config']:.3f} holm {r.get('p_config_holm', float('nan')):.2f} " + " ".join(f"{a[6:]} {r[a]['p']:.2f}" for a in r if a.startswith("leave"))
    print("\n".join(map(show, L)))
    for h in H:
        print(h["set"], h["best"], round(h["T"], 1), "structure", h["p_structure"], "config", h["p_config"], "held out", h["leave_element_out"], sorted((round(v["p_config"], 3), q) for q, v in h["laws"].items())[:4])


def power():
    T = table()
    prim = T[T.d_row > 0].drop(TRIO)
    a = [(list(prim.index), prim.n_d.to_numpy(float), A, s, 50) for A in (.26, .5) for s in range(4)]
    with ProcessPoolExecutor(4) as ex:
        r = np.array(list(ex.map(power_job, a))).reshape(2, 200, 2)
    out = {str(A): dict(structure=float(q[:, 0].mean()), config=float(q[:, 1].mean()), both=float(q.all(1).mean())) for A, q in zip((.26, .5), r)}
    (HERE / "power.json").write_text(json.dumps(out, indent=1) + "\n")
    print(out)


if __name__ == "__main__":
    power() if sys.argv[1:] == ["power"] else main()
