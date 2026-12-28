"""Deep runs: python fs_deep.py [--workers N]. Writes deep.json (read by fs_summary.py). Resumable.

Takes up every stable spectrum where fewer than 10 simulated spectra beat the data when the survey stopped: always for `cox`, for the other
models only if adequate. Goes on with 200,000, 2,000,000 and 20,000,000 trials and stops at a stage with at least 10 exceedances.
The frozen rule asks for this only after 200,000 Cox trials, which the survey runs only for adequate models. The spectra that reach this
script through an inadequate Cox model are an addition, and their p-values are descriptive.
"""
import argparse

import fs_run as R
from fs_run import *  # noqa: F403

OUT = FS / "deep.json"
STAGES = (200000, 2000000, 20000000)
CHUNK = 20000


def todo():
    for p in sorted(R.RESULTS.glob("*.json")):
        d = json.loads(p.read_text())
        for m, q in d["nulls"].items():
            if m != "resmooth" and d["stable"] and d["lines"] >= 200 and q["scan"] < 10 and (m == "cox" or q["adequate"]):
                yield d["spectrum"], m, q


_S = {}


def chunk(name, model, i):
    """Trials i*CHUNK to (i+1)*CHUNK, with the same random numbers whatever the order."""
    if name not in _S:
        L = lines(name)[0]
        S = _S[name] = Spectrum(name, L["wavenumber_cm"], *terms(L), L["source"].to_numpy())
        S._levels()
        S.tune()
        assert abs(S.k - json.loads((R.RESULTS / f"{name}.json").read_text())["k"]) < 1e-9
    q = dict(trials=i * CHUNK, scan=0, own=0, star=0, invalid=0)
    simulate(_S[name], model, (i + 1) * CHUNK, q)
    return {k: q[k] for k in ("scan", "own", "star", "invalid")}


def main():
    a = argparse.ArgumentParser()
    a.add_argument("--workers", type=int, default=4)
    a.add_argument("--list", action="store_true")
    a = a.parse_args()
    D = json.loads(OUT.read_text()) if OUT.exists() else {}
    J = [(n, m, q) for n, m, q in todo()]
    if a.list:
        for n, m, q in J:
            print(n, m, q["trials"], q["scan"], "adequate" if q["adequate"] else "not adequate")
        return
    lib()  # noqa: F405
    with ProcessPoolExecutor(a.workers) as ex:
        for n, m, q in J:
            s = D.setdefault(n, {}).setdefault(m, {k: q[k] for k in ("trials", "scan", "own", "star", "invalid")})
            for T in STAGES:
                if s["scan"] >= 10 or s["trials"] >= T:
                    continue
                i0 = s["trials"] // CHUNK
                for b in range(i0, T // CHUNK, 50):  # saved every million trials
                    c = range(b, min(b + 50, T // CHUNK))
                    for r in ex.map(chunk, [n] * len(c), [m] * len(c), c):
                        for k, v in r.items():
                            s[k] += v
                    s["trials"] = c[-1] * CHUNK + CHUNK
                    OUT.write_text(json.dumps(D, indent=1) + "\n")
                print(n, m, s, flush=True)


if __name__ == "__main__":
    main()
