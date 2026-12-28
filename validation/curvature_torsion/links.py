"""Test 7 of PROTOCOL.md: does k, its amplitude or its phase follow a geometric property of the ion? python links.py. Writes results/links.json, links.csv.

Geometry of the outermost orbit of the ground state (ions.csv) for the 242 survey spectra with at least 200 lines, next to the conventional
properties of scaling_law/property_tests.py. Rank correlations, 20,000 permutations, Holm over all tests here.
gain  the law k = k0 x^p in the machinery of scaling_law/candidates.py, leave one element out, in nats over all spectra."""
import json

import numpy as np
import pandas as pd

from energies import OUT, holm
from geometry import CT, SL

from candidates import Data, Points, held_out, power, table  # noqa: E402
from property_tests import circular, spearman  # noqa: E402

GEO = {"kappa_rms": "curvature, rms", "kappa_mean": "curvature, mean", "gap": "sqrt(lambda_0)", "mode_ratio": "lambda_1/lambda_0", "shape": "sqrt(lambda_0) a (shape alone)", "size": "size of the orbit a", "loop_kappa": "curvature of the current loops", "density_kappa": "curvature weighted with the density, <1/r>",
       "tau": "torsion, rms", "density": "confinement density 3/(4 pi <r>^3)", "waves": "de Broglie waves per radial period", "precession": "turns per radial period"}
KNOWN = {"Z": "nuclear charge", "charge": "charge of the ion", "electrons": "number of electrons", "Zeff_Slater": "effective charge (Slater)", "ionization_energy_eV": "ionization energy", "spin_orbit_cm": "spin-orbit constant", "L": "orbital angular momentum L", "J": "J", "arrays_effective": "effective number of arrays", "two_array_ratio": "energy ratio of the two main arrays"}


def frame():
    T = table().set_index("spectrum")
    I = pd.read_csv(CT / "ions.csv").set_index("ion").reindex(T.index)
    D = pd.read_csv(SL / "atomic_scaling_database.csv").set_index("spectrum").reindex(T.index)
    T["kappa_rms"], T["kappa_mean"], T["gap"], T["mode_ratio"] = np.sqrt(I.k2), I.k1, np.sqrt(I.lam3), I.second / I.lam3
    T["shape"], T["size"], T["loop_kappa"], T["tau"] = np.sqrt(I.lam3) * I.a, I.a, np.sqrt(I.loop), np.sqrt(I.tau2)
    T["density_kappa"] = I.rinv
    T["density"], T["waves"], T["precession"], T["l_outer"] = 3 / 4 / np.pi / I.r ** 3, I.turns, I.angle, I.outer.str[1].map(dict(s=0, p=1, d=2, f=3))
    for c in KNOWN:
        T[c] = D[c]
    T["k_theory"], T["phi"], T["amp"] = D.k_theory, D.phase if "phase" in D else np.nan, D.amplitude
    return T.reset_index()


def main():
    T, g, rows = frame(), np.random.default_rng(20261225), []
    names = {**GEO, **KNOWN, "l_outer": "l of the outermost electron"}
    D = Data(T, T.k, T.Z.to_numpy())
    for c, label in names.items():
        for y in ("k", "amp"):
            v = T[[c, y, "lines", "length"]].dropna()
            r, p = spearman(v[c], v[y], g)
            rc, pc = spearman(v[c], v[y], g, [v["lines"], v["length"]])
            rows.append(dict(property=label, geometric=c in GEO, of="k" if y == "k" else "amplitude", spectra=len(v), rho=r, p=p, rho_controlled=rc, p_controlled=pc))
        v = T[[c, "phi"]].dropna()
        if len(v) > 50:
            r, p = circular(v[c], v.phi, g)
            rows.append(dict(property=label, geometric=c in GEO, of="phase", spectra=len(v), rho=r, p=p))
        x = T[c].to_numpy(float)
        if np.nanmin(x) > 0:
            rows[-3 if len(v) > 50 else -2]["gain_power_law"] = float(held_out(Points(power(c)).gains(D), T.Z.to_numpy()).sum())
    R = pd.DataFrame(rows)
    R["p_holm"] = holm(R.p)
    q = R.p_controlled.notna()
    R.loc[q, "p_controlled_holm"] = holm(R.p_controlled[q])
    R.to_csv(OUT / "links.csv", index=False, float_format="%.4g")
    print(R.round(4).to_string())
    (OUT / "links.json").write_text(json.dumps(dict(tests=len(R), geometric=int(R.geometric.sum()), geometric_significant=int((R.p_holm[R.geometric] < .05).sum()), geometric_significant_controlled=int((R.p_controlled_holm[R.geometric] < .05).sum()), best_gain=float(R.gain_power_law.max()), rows=json.loads(R.to_json(orient="records"))), indent=1) + "\n")


if __name__ == "__main__":
    main()
