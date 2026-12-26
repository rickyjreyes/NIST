"""Clumped twins: python fs_twins.py [--workers N]. Two simulated catalogues per spectrum, drawn from its own Cox background and put
through the same tuning and tests as the real one. They show what the whole procedure gives when there is no wave. Writes twins/<ion>.json.
"""
import sys

import fs_run as R
from fs_run import *  # noqa: F403

OUT = FS / "twins"


class Twin(Spectrum):
    """A spectrum given by counts per cell instead of positions."""

    def __init__(self, S, g):
        fine = g.poisson(S.rates(g, 1, *S.cox, S.cells))[0]
        c = S.lo + S.cell * (np.arange(S.cells) + g.random(S.cells) * .98 + .01)
        l = np.repeat(c, fine)
        super().__init__(S.name, np.exp(np.r_[l, S.lo + 1e-9, S.lo + S.R - 1e-9]))


def tests(S, name, i):
    S.name = f"{name}~{i}"
    S.tune()
    q = dict(trials=0, scan=0, own=0, star=0, invalid=0)
    simulate(S, "cox", 2000, q)
    b = Blocks(S)
    o = b.score(S.y[None], S.base[None])[0][0]
    h = np.concatenate([b.score(*S.draw("cox", gen(S.name, 4, j), 500))[0] for j in range(2)])
    out = dict(lines=S.N, k=S.k, k_by_bins=S.kb, stable=stable(S.kb), peak=S.obs, amplitude=S.A, cox=S.cox, p_scan=(q["scan"] + 1) / 2001, p_star=(q["star"] + 1) / 2001, p_holdout=float((np.sum(h >= o) + 1) / 1001))
    if S.N >= 400:
        out["agreement_200"] = coherence(S, S.y, S.k, 200, gen(S.name, 8), 100, detail=False)
    return out


def job(name):
    p = OUT / f"{name}.json"
    if p.exists():
        return name
    S = Spectrum(name, lines(name)[0]["wavenumber_cm"])
    S.cox = tuple(json.loads((RESULTS / f"{name}.json").read_text())["cox"])
    out = dict(twins=[tests(Twin(S, gen(name, 20, i)), name, i) for i in range(2)])
    b = json.loads((RESULTS / f"{name}.json").read_text())["beyond"]
    if b:  # the frozen note against clumped lines beyond the old window
        q = json.loads((FS / "predictions" / "own_notes.json").read_text())[name]
        Z = Spectrum(name, lines(name, "beyond")[0]["wavenumber_cm"])
        Z.cox = tuple(b["cox"])
        out["beyond"] = []
        for i in range(2):
            T = Twin(Z, gen(name, 21, i))
            T.name = f"{name}~b{i}"
            T.tune()
            c, s, k = np.array([q["A"] * np.cos(q["phi"])]), np.array([-q["A"] * np.sin(q["phi"])]), np.array([q["k"]])
            f = lambda Y, B: frozen_score(Y, fit(Y, B, T.ell, q["k"], iters=20)[2], np.repeat(c, len(Y)), np.repeat(s, len(Y)), np.repeat(k, len(Y)), T.ell)
            out["beyond"].append(float((np.sum(f(*T.draw("cox", gen(T.name, 7), 2000)) >= f(T.y[None], T.base[None])[0]) + 1) / 2001))
    p.write_text(json.dumps(out, indent=1) + "\n")
    return name


if __name__ == "__main__":
    lib()  # noqa: F405
    OUT.mkdir(exist_ok=True)
    w = int(sys.argv[sys.argv.index("--workers") + 1]) if "--workers" in sys.argv else 4
    M = [p.stem for p in RESULTS.glob("*.json")]
    with ProcessPoolExecutor(w) as ex:
        for i, f in enumerate(as_completed([ex.submit(job, n) for n in M])):
            if f.exception():
                print("FAILED", repr(f.exception()), flush=True)
            elif i % 25 == 0:
                print(i, f.result(), flush=True)
