"""Chance that a true law would have passed the blind test: waves injected at the L1 frequencies. Writes blind_power.json."""
from blind import *  # noqa: F403


def job(a):
    n, k, A = a
    S, z = setup(raw(n)), np.load(OUT / f"{n}.npz")
    g = np.random.default_rng([1700, int(100 * A), seed_of(n, 0) % 2 ** 31])
    Y = cox160(S, g, 1000, *cox_of(n), (A, k, g.uniform(-np.pi, np.pi, (1000, 1))))
    j = int(cell(np.array([k]))[0])
    return ranks(z["D"][:, [j]], curve(S, Y)[:, [j]])[:, 0]


if __name__ == "__main__":
    P, ns = json.loads(FILE.read_text())["targets"], json.loads((HERE / "blind_result.json").read_text())["eligible"]
    ks = [P[n]["L1"] for n in ns]
    _, sim = load_curves(ns)
    crit = np.quantile(sum(s[:, int(cell(np.array([k]))[0])] for s, k in zip(sim, ks)), .99)
    with ProcessPoolExecutor() as ex:
        out = {str(A): float((sum(ex.map(job, [(n, k, A) for n, k in zip(ns, ks)])) > crit).mean()) for A in (0.0, .26, .5)}
    (HERE / "blind_power.json").write_text(json.dumps(out, indent=1) + "\n")
    print(out)
