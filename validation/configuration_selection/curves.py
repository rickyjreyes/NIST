"""x_i(k) = -2 ln p_i(k) for the data and for Cox simulations of every spectrum.

python curves.py [names]    writes build/curves/<name>.npz (not committed; a few minutes for all)
"""
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from os import environ

environ.setdefault("OMP_NUM_THREADS", "1")
environ.setdefault("OPENBLAS_NUM_THREADS", "1")
from config import *  # noqa: F403,E402

N, STEP = 4000, 5
K = KG[::STEP]
OUT = HERE / "build" / "curves"


def ranks(D, obs):
    """-2 ln p of obs [T, k] against sorted simulations D [N, k]."""
    ge = np.stack([len(D) - np.searchsorted(D[:, j], obs[:, j], "left") for j in range(D.shape[1])], 1)
    return -2 * np.log((ge + 1) / (len(D) + 1))


def cox_of(name):
    p = SIG / "results" / f"{name}.json"
    if p.exists():
        return json.loads(p.read_text())["cox_settings"][0][1:]
    return json.loads((HERE / "blind_cox.json").read_text())[name]


def curve(S, Y):
    return scan(etv.Scanner(S.res[1].ell), Y, etv.baseline_of(Y), curves=True)[3][:, ::STEP]


def seed_of(name, stream):
    return stream + int.from_bytes(name.encode(), "big")


def one(name, L=None):
    S = setup(load(name) if L is None else L)
    s, l = cox_of(name)
    D = np.concatenate([curve(S, cox160(S, etv.rng_for(seed_of(name, 1000), b), 500, s, l)) for b in range(N // 500)])
    r = N - D.argsort(0).argsort(0)
    D.sort(0)
    OUT.mkdir(parents=True, exist_ok=True)
    np.savez(OUT / f"{name}.npz", obs=ranks(D, curve(S, S.res[1].y[None]))[0].astype(np.float32),
             sim=(-2 * np.log(r / (N + 1))).astype(np.float16), D=D.astype(np.float32))
    return name


if __name__ == "__main__":
    with ProcessPoolExecutor() as ex:
        for x in ex.map(one, sys.argv[1:] or list(spectra())):
            print(x, end=" ", flush=True)
