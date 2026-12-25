"""One row per measured list and one per element: python cc_tables.py -> spectra.csv, elements.csv"""
from cc_law import CC, NEAR, PC, np, pd
from pc_lists import table

K_GW = 9.7


def main():
    S = pd.read_csv(PC / "spectra.csv")
    A = S[["spectrum", "element", "Z", "charge", "electrons", "lines", "length", "k", "k_low", "k_high", "kept", "steady", "amplitude", "phase", "r2", "r3", "r4", "psi2", "psi3", "psi4", "k_second_1", "k_second_2", "k_second_3"]].copy()
    A["electrons"] = A.spectrum.map(dict(zip(table().spectrum, table().electrons)))
    A["ratio_to_GWTC"] = A.k / K_GW
    G = pd.read_csv(CC / "shares.csv")[["spectrum", "groups", "unnamed", "coherence", "effective", "top", "half", "nine", "critical", "pair_share", "pair_hit", "rank"]]
    G.columns = ["spectrum", "groups", "lines_without_configuration", "coherence", "effective_groups", "share_of_largest_group", "groups_for_half", "groups_for_90_percent", "critical_groups", "share_of_strongest_pair", "strongest_pair_gives_k", "rank_against_exchanged_centres"]
    R = pd.read_csv(CC / "rule.csv")
    A = A.merge(G, on="spectrum", how="left").merge(R[["spectrum", "k plain"]].rename(columns={"k plain": "k_calculated"}), on="spectrum", how="left")
    A["calculated_within_3_percent"] = np.where(A.k_calculated.notna(), (np.abs(np.log(A.k_calculated / A.k)) < NEAR).astype(float), np.nan)
    A.to_csv(CC / "spectra.csv", index=False, float_format="%.5g")
    g = A.groupby(["Z", "element"])
    E = g.agg(lists=("k", "size"), lines=("lines", "sum"), steady=("steady", "sum"), k_median=("k", "median"), k_min=("k", "min"), k_max=("k", "max"), effective_groups=("effective_groups", "median"), calculated=("k_calculated", "count"), calculated_within_3_percent=("calculated_within_3_percent", "sum")).reset_index()
    E.to_csv(CC / "elements.csv", index=False, float_format="%.5g")
    print(len(A), len(E), E.calculated.sum(), E.calculated_within_3_percent.sum(), int(A.steady.sum()))


if __name__ == "__main__":
    main()
