"""Observed scan curves dDelta(k) for a range of Gaussian baseline widths (160 bins).
Deterministic recomputation from the data with the canonical scanner; cached in cache/landscape.npz."""
import numpy as np
import common as c

SIGMAS = np.round(np.arange(3.0, 14.01, 0.5), 2)


def compute():
    f = c.HERE / "cache" / "landscape.npz"
    if f.exists():
        d = np.load(f)
        if np.array_equal(d["sigmas"], SIGMAS):
            return d["sigmas"], d["k"], d["dD"]
    curves = []
    for s in SIGMAS:
        scan, _ = c.observed_scan(160, float(s))
        curves.append(scan.deltaD.to_numpy())
        print("sigma", s, "max", curves[-1].max(), "at k", scan.k.to_numpy()[curves[-1].argmax()])
    dD = np.array(curves)
    f.parent.mkdir(exist_ok=True)
    np.savez_compressed(f, sigmas=SIGMAS, k=c.K_GRID, dD=dD)
    return SIGMAS, c.K_GRID, dD


if __name__ == "__main__":
    compute()
