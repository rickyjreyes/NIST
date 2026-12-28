"""Numerical audit and stability of every spectrum (PROTOCOL_HARMONICS.md A and B): python audit.py [name ...]. Writes audit/<name>.json."""
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from os import environ

environ.setdefault("OMP_NUM_THREADS", "1")
environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np

from core import *  # noqa: F403

OUT = HERE / "audit"


def profile_sigma(D, disp):
    """Half-width of the region within disp of the maximum, at least half a grid step (math PR 124)."""
    i = int(D.argmax())
    cut, lo, hi = D[i] - disp, i, i
    while lo > 0 and D[lo - 1] >= cut:
        lo -= 1
    while hi < len(D) - 1 and D[hi + 1] >= cut:
        hi += 1
    return max(KG[hi] - KG[lo], KG[1] - KG[0]) / 2


def one(name):
    r0 = json.loads((HERE / "results" / f"{name}.json").read_text())
    S = setup(load(name))
    _, s, L = r0["cox_settings"][0]
    Y = alt_nulls.cox_counts(S, etv.rng_for(970, 0), 500, s, L)
    out = dict(name=name, lines=r0["lines"], tier=r0["tier"], bins=[])
    for r, y in zip(S.res, Y):
        sc = etv.Scanner(r.ell)
        D = scan(sc, r.y, r.baseline, curves=True)[3][0]
        ref = etv.canon.scan_k(r.ell, r.y, r.baseline, KG, etv.DEGREE)[0]["deltaD"].to_numpy()
        f = sc.scan(y, etv.baseline_of(y))[0]
        i = int(D.argmax())
        mu = fit(r.y, r.baseline, r.ell, KG[i])[3][0]
        disp = float(((r.y - mu) ** 2 / mu).sum() / (r.bins - 4))
        out["bins"].append(dict(bins=r.bins, k=float(KG[i]), dD=float(D[i]), sigma_k=float(profile_sigma(D, disp)), dispersion=disp,
                                max_abs_difference=float(np.abs(D - ref).max()), canonical_k=float(KG[int(np.nanargmax(ref))]),
                                finite=bool(np.isfinite(D).all()), min_dD=float(D.min()), float32_nonfinite=float((~np.isfinite(f)).mean()),
                                boundary=bool(KG[i] < 5 or KG[i] > 79)))
    k = [b["k"] for b in out["bins"]]
    out["stable"] = bool(max(k) - min(k) <= 2 * max(b["sigma_k"] for b in out["bins"]) and min(k) > 5)
    (OUT / f"{name}.json").write_text(json.dumps(out, indent=1) + "\n")
    return name, out["stable"], max(b["max_abs_difference"] for b in out["bins"])


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    names = sys.argv[1:] or sorted(p.stem for p in (HERE / "results").glob("*.json"))
    with ProcessPoolExecutor() as ex:
        for x in ex.map(one, names):
            print(*x, flush=True)
