"""Frequency ratios of all pairs of ions, and the correction for all tests of Part A (PROTOCOL.md, A8 and A11).

alpha_ij = k_i / k_j. The relation of the manuscript predicts (n_i / n_j) ln q_j / ln q_i, for fundamentals ln q_j / ln q_i, with q from the pair rule.
Chance: isoelectronic sequences exchange their predictions. -> results/ratios.json, results/tests.json"""
import json
from concurrent.futures import ProcessPoolExecutor

from pc_closure import exchange, moments, pair_table, rules
from pc_lists import PC, np, pd
from pc_measure import kmin

DRAWS = 20000


def holm(p):
    o, out, m = np.argsort(p), np.empty(len(p)), 0.
    for i, j in enumerate(o):
        m = max(m, min(1., (len(p) - i) * p[j]))
        out[j] = m
    return out


def within(a, b, seq, tol):
    """Share of pairs of ions of different sequences whose predicted ratio is within tol of the measured one. a, b: ln k measured, predicted"""
    d = np.abs((a - b)[:, None] - (a - b)[None]) < tol
    u = seq[:, None] != seq[None]
    return float(d[u].mean())


def test(k, p, seq, charge, tol=.03):
    ok = np.isfinite(p) & (p > 0)
    a, b, seq, charge = np.log(k[ok]), np.log(p[ok]), seq[ok], charge[ok]
    P = exchange(seq, charge, np.random.default_rng(12), DRAWS)
    r = float(np.corrcoef(a, b)[0, 1])
    z = np.array([np.corrcoef(a, b[q])[0, 1] for q in P])
    s = np.array([within(a, b[q], seq, tol) for q in P])
    w = within(a, b, seq, tol)
    return dict(ions=int(ok.sum()), pairs=int(ok.sum() * (ok.sum() - 1) // 2), correlation_ln_k=r, chance=float(z.mean()), p=float((np.sum(z >= r - 1e-12) + 1) / (DRAWS + 1)),
                ratios_within_3=w, ratios_within_3_chance=float(s.mean()), ratios_p=float((np.sum(s >= w - 1e-12) + 1) / (len(s) + 1)))


def ratios():
    C = pd.read_csv(PC / "closure.csv")
    k, seq, q = C.k.to_numpy(), C.electrons.to_numpy(), C.charge.to_numpy()
    jobs = {}
    with ProcessPoolExecutor(3) as ex:
        for c, name in (("measured", "measured energies"), ("HF", "Hartree-Fock"), ("HFN", "Hartree-Fock with neighbour"), ("size", "size of the orbit")):
            jobs[f"one ratio, one integer; {name}"] = ex.submit(test, k, C[f"k_pair_{c}"].to_numpy(), seq, q)
            jobs[f"fundamental only, n = 1; {name}"] = ex.submit(test, k, 2 * np.pi / np.abs(np.log(C[f"q_{c}"].to_numpy())), seq, q)
            jobs[f"all groups; {name}"] = ex.submit(test, k, C[f"k_groups_{c}"].to_numpy(), seq, q)
        return {a: j.result() for a, j in jobs.items()}


def any_peak():
    """Several frequencies per spectrum: is the predicted k one of the four highest peaks (within 3%)? Exchanged groups go through the same rule with the length of the list"""
    C = pd.read_csv(PC / "closure.csv")
    A = dict(tuple(pd.read_csv(PC / "groups.csv.gz").groupby("spectrum")))
    S = pd.read_csv(PC / "spectra.csv").set_index("spectrum").loc[C.spectrum, ["k", "k_second_1", "k_second_2", "k_second_3"]].to_numpy(float)
    P = exchange(C.electrons.to_numpy(), C.charge.to_numpy(), np.random.default_rng(15), DRAWS)
    at, out = np.arange(len(C)), {}
    for c, name in (("ln_measured", "measured energies"), ("ln HF", "Hartree-Fock")):
        K = rules(C, A, c)
        for q, rule in zip(K, ("one ratio, one integer", "all groups")):
            with np.errstate(invalid="ignore"):
                H = (np.abs(np.log(q[:, :, None] / S[:, None])) < .03).any(2)
            z = np.array([H[at, p].mean() for p in P])
            own = H[at, at].mean()
            out[f"{rule}; {name}"] = dict(value=float(own), chance=float(z.mean()), p=float((np.sum(z >= own - 1e-12) + 1) / (DRAWS + 1)))
    return out


def free_choice():
    """What a search would find: share of the lists for which some pair of groups and some integer give the measured k within 3%, own groups and groups of another sequence"""
    C = pd.read_csv(PC / "closure.csv")
    A = dict(tuple(pd.read_csv(PC / "groups.csv.gz").groupby("spectrum")))
    t = [np.unique(pair_table(*moments(A[n], "ln_measured"))[:, 0]) if len(moments(A[n], "ln_measured")[0]) > 1 else np.array([]) for n in C.spectrum]
    P = exchange(C.electrons.to_numpy(), C.charge.to_numpy(), np.random.default_rng(14), 200)

    def hit(i, j):
        q = t[j][t[j] >= kmin(C.R[i])]
        return len(q) > 0 and np.abs(np.log(q / C.k[i])).min() < .03
    own = np.mean([hit(i, i) for i in range(len(C))])
    other = np.mean([[hit(i, j) for i, j in enumerate(p)] for p in P])
    return dict(lists=len(C), own=float(own), exchanged=float(other), median_choices=float(np.median([len(q) for q in t])))


def tests():
    """Every p-value of Part A, corrected together"""
    J = lambda f: json.loads((PC / "results" / f).read_text())  # noqa: E731
    out = {}

    def walk(o, name):
        if isinstance(o, dict):
            for a, b in o.items():
                if a in ("p", "ratios_p") or a.endswith(", p"):
                    if b is not None and np.isfinite(b):
                        out[name if a == "p" else f"{name}, {a}"] = float(b)
                else:
                    walk(b, f"{name} / {a}" if name else a)
    for f in ("closure.json", "inputs.json", "pairs.json", "ratios.json"):
        d = J(f)
        if f == "closure.json":  # the same tests with more exchanges
            d["rules"] = {a: {b: (J("draws.json")["rules"][a][b] if "p" in c else c) for b, c in v.items()} for a, v in d["rules"].items()}
        walk(d, f[:-5])
    n = list(out)
    h = holm(np.array([out[a] for a in n]))
    return dict(tests=len(n), significant=int((h < .05).sum()), p={a: [out[a], float(b)] for a, b in sorted(zip(n, h), key=lambda t: out[t[0]])})


if __name__ == "__main__":
    R = ratios()
    R["free choice of pair and integer"] = free_choice()
    R["one of the four highest peaks"] = any_peak()
    (PC / "results" / "ratios.json").write_text(json.dumps(R, indent=1) + "\n")
    for a, b in R.items():
        print(f"{a:60s}", {i: j if isinstance(j, dict) else round(j, 4) for i, j in b.items()})
    T = tests()
    (PC / "results" / "tests.json").write_text(json.dumps(T, indent=1) + "\n")
    print(T["tests"], "tests,", T["significant"], "significant after correction")
