"""Test 5 of PROTOCOL.md: the size of the energies. python absolute.py. Writes results/absolute.json.

Measured ionization energies (NIST) of all ions H to U against hbar c sqrt(lambda) and hbar^2 lambda / 2m of the outermost electron.
needed factor = ionization energy / geometric energy. If the operator gave energies, one constant would do for all ions.
Conventional semiclassics says instead: binding = (charge / 2) / a, so the factor must grow like the charge that the electron sees."""
import json

import numpy as np
import pandas as pd

from arrays import GEOMETRY
from energies import OUT
from geometry import C, CT, EV


def fit(x, y):
    A = np.column_stack([np.ones(len(x)), x])
    b, *_ = np.linalg.lstsq(A, y, rcond=None)
    r = y - A @ b
    g = np.random.default_rng(1)
    i = g.integers(0, len(x), (1000, len(x)))
    s = [np.linalg.lstsq(A[j], y[j], rcond=None)[0][1] for j in i]
    return dict(slope=float(b[1]), slope_95=[float(v) for v in np.percentile(s, [2.5, 97.5])], intercept=float(b[0]), scatter=float(np.median(np.abs(r))))


def main():
    T = pd.read_csv(CT / "ions.csv")
    T = T[np.isfinite(T.ionization_energy) & (T.ionization_energy > 0) & np.isfinite(T.energy)]
    q = np.log(T.charge + 1.0).to_numpy()
    out = dict(ions=len(T), median_error_of_orbit_energy=float(np.median(np.abs(np.log(-T.energy * EV / T.ionization_energy)))), versions={})
    one = T.electrons == 1
    for v in GEOMETRY:
        r = np.log((T.ionization_energy / T["ionization " + v]).to_numpy())
        d = fit(q, r)
        d |= dict(median_factor=float(np.exp(np.median(r))), factor_5_95=[float(x) for x in np.exp(np.percentile(r, [5, 95]))], error_with_one_constant=float(np.median(np.abs(r - np.median(r)))), neutral_factor=float(np.exp(np.median(r[T.charge == 0]))), by_n={int(n): float(np.exp(np.median(r[(T.charge == 0) & (T.outer.str[0] == str(n))]))) for n in range(1, 8)})
        out["versions"][v] = d
    # the same with the charge put in by hand: E = (charge/2) sqrt(lambda), hydrogen-like dynamics on top of the geometry
    r = np.log((T.ionization_energy / ((T.charge + 1) / 2 * np.sqrt(T.lam3) * EV)).to_numpy())
    out["charge_put_in"] = fit(q, r) | dict(median_factor=float(np.exp(np.median(r))), error_with_one_constant=float(np.median(np.abs(r - np.median(r)))))
    r = np.log((T.ionization_energy / ((T.charge + 1) / 2 / T.a * EV)).to_numpy())
    out["charge_put_in_size_only"] = fit(q, r) | dict(median_factor=float(np.exp(np.median(r))), error_with_one_constant=float(np.median(np.abs(r - np.median(r)))))
    out["hydrogen_like"] = dict(ions=int(one.sum()), rest_factor_Z1=float(T.ionization_energy[one & (T.Z == 1)].iloc[0] / T["ionization orbit ground rest"][one & (T.Z == 1)].iloc[0]), rest_factor_Z92=float(T.ionization_energy[one & (T.Z == 92)].iloc[0] / T["ionization orbit ground rest"][one & (T.Z == 92)].iloc[0]))
    s = T
    out["torsion"] = dict(largest_tau2_over_kappa2=float((s.tau2 / s.k2).max()), ion=str(s.ion[(s.tau2 / s.k2).idxmax()]), median=float((s.tau2 / s.k2)[s.tau2 > 0].median()), median_shift_of_lambda=float((2 / 3 * s.tau2 / s.lam3)[s.tau2 > 0].median()), largest_shift_of_lambda=float((2 / 3 * s.tau2 / s.lam3).max()))
    OUT.mkdir(exist_ok=True)
    (OUT / "absolute.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
