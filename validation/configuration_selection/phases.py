"""Phase tests of PROTOCOL.md section 3. Writes phases.json.

mass_rule: a phase rule linear in Z whose two constants come from an unpublished source. They are not in this repository.
The values in phases.json were computed with them; to repeat that part set PHASE_RULE="slope,intercept".
"""
import os

from laws import *  # noqa: F403

RULE = [float(v) for v in os.environ["PHASE_RULE"].split(",")] if "PHASE_RULE" in os.environ else None

X0 = np.exp(np.arange(np.log(1e3), np.log(1e6), .01))


def resultant(ph):
    return np.abs(np.exp(1j * ph).mean(-1))


def origin(phi_ln, k, stream, T=20000):
    """Largest agreement of phases over a common reference x0."""
    n = len(k)
    E = np.exp(1j * k[:, None] * np.log(X0)[None])
    obs = np.abs((np.exp(1j * phi_ln)[:, None] * E).mean(0))
    g = etv.rng_for(1400 + stream, n)
    null = np.concatenate([np.abs(np.exp(1j * g.uniform(-np.pi, np.pi, (1000, n))) @ E / n).max(1) for _ in range(T // 1000)])
    return dict(n=n, resultant=float(obs.max()), x0=float(X0[obs.argmax()]), noise_median=float(np.median(null)), p=p_of(null, obs.max()))


def rayleigh(ph, mu=None, stream=0, T=100000):
    n = len(ph)
    z = np.exp(1j * etv.rng_for(1450 + stream, n).uniform(-np.pi, np.pi, (T, n))).mean(1)
    w = np.exp(1j * ph).mean()
    a, b = (np.abs(z), abs(w)) if mu is None else (z.real, (np.exp(1j * (ph - mu))).mean().real)
    return dict(n=n, statistic=float(b), direction=float(np.angle(w)), p=p_of(a, b))


def main():
    T = table()
    R = {n: json.loads((SIG / "results" / f"{n}.json").read_text()) for n in T.index}
    st = [n for n in T.index if json.loads((SIG / "audit" / f"{n}.json").read_text())["stable"]]
    sets = {"d-block": list(T.index[T.d_row > 0]), "25 main spectra": [n for n in T.index if R[n]["tier"] == "A"], "stable": st}
    out = dict(origin={}, fixed={}, mass_rule={})
    ref = lambda ns: {"20,000 per cm": np.full(len(ns), X_MID), "R_inf": np.full(len(ns), X_RYD), "R_inf (charge+1)^2": X_RYD * (T.charge[ns].to_numpy() + 1.0) ** 2, "own ionization energy": T.ionization_energy[ns].to_numpy() * EV}
    for i, (s, ns) in enumerate(sets.items()):
        k, p = np.array([R[n]["k"] for n in ns]), np.array([R[n]["phi_ln"] for n in ns])
        out["origin"][s] = origin(p, k, i)
        ph = {q: phase_at(p, k, x) for q, x in ref(ns).items()}
        out["fixed"][s] = {q: rayleigh(v, stream=i) for q, v in ph.items()}
        if RULE is None:
            continue
        rule = RULE[0] * T.Z[ns].to_numpy() + RULE[1]
        out["mass_rule"][s] = {q: rayleigh(ph[q], rule, stream=10 + i) for q in ("20,000 per cm", "R_inf", "own ionization energy")}
    if RULE is None:
        out["mass_rule"] = json.loads((HERE / "phases.json").read_text())["mass_rule"]
    for f in ("fixed", "mass_rule") if RULE else ("fixed",):
        a = [(s, q) for s in out[f] for q in out[f][s]]
        for (s, q), h in zip(a, holm([out[f][s][q]["p"] for s, q in a])):
            out[f][s][q]["holm"] = float(h)
    (HERE / "phases.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out["origin"]), *[(f, s, q, round(v["statistic"], 2), round(v["p"], 3), round(v["holm"], 2)) for f in ("fixed", "mass_rule") for s in out[f] for q, v in out[f][s].items()], sep="\n")


if __name__ == "__main__":
    main()
