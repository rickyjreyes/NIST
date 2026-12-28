"""Matrices across ionization stages and isoelectronic ions: python fs_matrices.py (after fs_run.py). Written after the scans; descriptive.

matrices/ionization_<k|amplitude|agreement|p_cox>.csv   elements by ionization stage, one value per spectrum
matrices/isoelectronic_<k|amplitude>.csv                 number of electrons by charge
matrices/similarity.csv                                  correlation of the frequency curves of all pairs of spectra, k = 20 to 78
matrices/pairs.csv                                       pairs with the same element, or the same number of electrons
"""
import numpy as np
import pandas as pd

from fs_engine import FS
from fs_prospective import load, pc

OUT = FS / "matrices"
ROMAN = "I II III IV V VI VII VIII IX X XI XII XIII XIV XV XVI XVII XVIII XIX XX".split()


def main():
    OUT.mkdir(exist_ok=True)
    T = sorted((d for d in load() if d["lines"] >= 200), key=lambda d: (d["Z"], d["charge"]))
    R = pd.DataFrame([dict(spectrum=d["spectrum"], Z=d["Z"], element=d["spectrum"].split("_")[0], charge=d["charge"], electrons=d["electrons"], k=d["k"] if d["stable"] else np.nan, amplitude=d["amplitude"], agreement=d["coherence_reference"]["agreement"], p_cox=pc(d)) for d in T])
    for v in ("k", "amplitude", "agreement", "p_cox"):  # k only where three bin widths agree
        M = R.pivot(index=["Z", "element"], columns="charge", values=v)
        M.columns = [ROMAN[c] for c in M.columns]
        M.to_csv(OUT / f"ionization_{v}.csv", float_format="%.4g")
    for v in ("k", "amplitude"):
        R.pivot(index="electrons", columns="charge", values=v).to_csv(OUT / f"isoelectronic_{v}.csv", float_format="%.4g")
    ks, X = np.arange(20, 78.1, .25), []
    for d in T:
        c = np.load(FS / "curves" / f"{d['spectrum']}.npz")
        X.append(np.where(ks >= d["k_min"], np.interp(ks, c["k"], np.log1p(np.maximum(c["d160"], 0))), np.nan))
    C = pd.DataFrame(np.array(X).T, columns=R.spectrum).corr(min_periods=80)
    C.round(3).to_csv(OUT / "similarity.csv")
    a, b = np.triu_indices(len(R), 1)
    A, B, c = R.iloc[a].reset_index(drop=True), R.iloc[b].reset_index(drop=True), C.to_numpy()[a, b]
    P = pd.DataFrame(dict(a=A.spectrum, b=B.spectrum, relation=np.where(A.Z == B.Z, "same element", np.where(A.electrons == B.electrons, "same electrons", "")), k_a=A.k, k_b=B.k, difference=(A.k - B.k).abs(), similarity=c))
    P[P.relation != ""].sort_values(["relation", "similarity"], ascending=[True, False]).to_csv(OUT / "pairs.csv", index=False, float_format="%.4g")
    print(P.groupby("relation").agg(pairs=("a", "size"), mean_similarity=("similarity", "mean"), both_stable=("difference", "count"), median_difference=("difference", "median")).round(3).to_string())


if __name__ == "__main__":
    main()
