"""One row per spectrum and one per element: python pc_tables.py (after all other parts). Writes ions.csv and elements.csv."""
from pc_lists import PC, np, pd, table


def main():
    S = pd.read_csv(PC / "spectra.csv")
    T = S[["spectrum", "element", "Z", "charge", "electrons", "set", "lines", "length", "k", "k_low", "k_high", "steady", "agree", "kept", "recurrence_ratio", "cycles", "amplitude", "phase", "r2", "r3", "r4", "psi2", "psi3", "psi4", "k_second_1", "height_second_1", "k_second_2", "height_second_2", "k_unbinned"]]
    C = pd.read_csv(PC / "closure.csv")
    T = T.merge(C[["spectrum", "pair_HFN", "q_HFN", "n_HFN", "k_pair_HFN", "k_groups_HFN", "curve_HFN", "pair_measured", "q_measured", "n_measured", "k_pair_measured", "k_groups_measured", "curve_measured"]].rename(columns=lambda c: c.replace("_HFN", "_calculated")), on="spectrum", how="left")
    M = pd.read_csv(PC / "complete.csv")
    T = T.merge(M[["spectrum", "k all allowed", "lines all allowed", "k stronger", "k measured"]].rename(columns={"k all allowed": "k_all_allowed_lines", "lines all allowed": "allowed_lines", "k stronger": "k_stronger_half", "k measured": "k_observed_wavelengths"}), on="spectrum", how="left")
    R = pd.read_csv(PC / "regular.csv")
    T = T.merge(R[["spectrum", "groups", "p", "cycles_occupied"]].rename(columns=dict(p="p_groups_regular")), on="spectrum", how="left")
    F = pd.read_csv(PC / "families.csv")
    T = T.merge(F[["spectrum"] + [c for c in F if c.startswith("family")]].rename(columns=lambda c: c.replace("family, ", "family_").replace(" ", "_")), on="spectrum", how="left")
    near = lambda a: np.abs(np.log(T[a] / T.k)) < .03
    for c in ("k_pair_calculated", "k_groups_calculated", "k_pair_measured", "k_groups_measured", "k_all_allowed_lines"):
        T["match_" + c[2:]] = np.where(T[c].notna(), near(c), None)
    T.to_csv(PC / "ions.csv", index=False, float_format="%.5g")
    L = table()
    L["scanned"] = L.scanned.astype(str) == "True"
    E = L.groupby(["Z", "element"]).agg(lists=("spectrum", "size"), usable_lines=("usable", "sum"), scanned=("scanned", "sum")).reset_index()
    share = lambda c: lambda d: float(pd.to_numeric(d[c]).mean()) if d[c].notna().any() else np.nan
    G = T.groupby("element")
    E = E.merge(pd.DataFrame(dict(steady=G.steady.sum(), k_lowest=G.k.min(), k_median=G.k.median(), k_highest=G.k.max(), with_groups=G.curve_calculated.count(), mean_curve_match=G.curve_calculated.mean(), **{f"share_{c}": G.apply(share("match_" + c)) for c in ("pair_calculated", "groups_calculated", "all_allowed_lines")})).reset_index(), on="element", how="left")
    E.to_csv(PC / "elements.csv", index=False, float_format="%.4g")
    print(len(T), "spectra;", len(E), "elements")


if __name__ == "__main__":
    main()
