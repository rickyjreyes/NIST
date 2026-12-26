"""The atomic scaling database: python database.py. Writes atomic_scaling_database.csv (all 255 spectra) and DATABASE.md (what every column means)."""
import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

from atom import shells
from model import FS, SL, bare, complete, ion, text

COLUMNS = {
    "spectrum": "element and stage, I = neutral atom", "element": "chemical symbol", "Z": "nuclear charge", "charge": "charge of the ion", "electrons": "number of electrons; the isoelectronic sequence",
    "period": "row of the periodic table", "group": "column of the periodic table; empty for lanthanides and actinides", "block": "s, p, d or f", "configuration": "ground configuration (NIST)", "S": "spin of the ground term", "L": "orbital angular momentum of the ground term", "J": "total angular momentum of the ground level",
    "valence_electrons": "electrons in the open and outermost shells", "ionization_energy_eV": "NIST",
    "ionization_energy_HF_eV": "difference of two Hartree-Fock calculations", "correlation_eV": "NIST minus Hartree-Fock: what electron correlation adds to the binding",
    "Zeff_energy": "n sqrt(2 e), e = Hartree-Fock energy of the outermost electron", "Zeff_radius": "charge of the hydrogen-like orbital with the same mean radius", "Zeff_Slater": "Z minus Slater's screening constant", "screening_Slater": "Slater's screening constant for the outermost electron",
    "radius_outer_a0": "mean radius of the least bound shell, Hartree-Fock, in Bohr radii", "radius_ion_a0": "mean radius of the largest shell", "radius_core_a0": "mean radius of the largest inner shell", "radius_peak_a0": "radius of maximum density of the largest shell",
    "radius_rms_a0": "root mean square radius of all electrons", "ionic_radius_Shannon_pm": "tabulated crystal value, six neighbours where available (mendeleev)", "atomic_radius_pm": "empirical, neutral atoms only (mendeleev)", "polarizability_au": "neutral atoms only (mendeleev)",
    "spin_orbit_cm": "largest spin-orbit constant of an open shell, Hartree-Fock", "repulsion_F2_cm": "largest Slater integral F2 of an open shell, Hartree-Fock", "coupling_ratio": "spin-orbit / F2: small = LS, large = jj coupling", "fine_structure_cm": "median measured splitting of a term",
    "lines": "usable lines", "measured_share": "share of the usable lines with an observed wavelength; the others are calculated from energy levels", "decades": "range of the list in powers of ten", "lowest_cm": "smallest wavenumber of the usable lines", "highest_cm": "largest wavenumber of the usable lines", "sources": "literature sources in the list", "listed_share": "share of the allowed pairs of known levels that are listed", "labelled_share": "lines with two usable configurations",
    "forbidden_share": "lines marked as forbidden (not electric dipole) in the list", "spin_change_share": "lines that change the spin (LS-labelled lines only)", "same_shell_share": "lines with no change of n (labelled lines)", "sp_share": "lines in which an electron goes between s and p (labelled lines)", "pd_share": "between p and d", "df_share": "between d and f", "fg_share": "between f and g", "arrays": "number of transition arrays",
    "arrays_effective": "1 / sum of squared shares", "array_1": "largest array", "array_1_lines": "number of its lines", "array_1_cm": "geometric mean energy", "array_2": "second largest array", "array_2_lines": "number of its lines", "array_2_cm": "geometric mean energy", "two_array_share": "share of the labelled lines in these two", "two_array_ratio": "higher / lower mean energy", "k_first_order": "2 pi / ln(ratio)",
    "k": "best frequency in ln E (survey scan, at least 3 cycles)", "k_low": "68% interval, lower end", "k_high": "68% interval, upper end", "recurrence_ratio": "lambda = exp(2 pi / k)", "amplitude": "relative amplitude A of the fitted wave", "phase": "phase in ln(E / 1 per cm)", "cycles": "cycles inside the range", "stable": "same k with three bin sizes",
    "p_poisson": "against a smooth list without clumps", "p_cox": "against clumped lists without a wave (primary)", "p_cox_holm": "the same, corrected for 242 spectra", "p_holdout": "k, phase and amplitude learned on 3 of 4 regions, tested on the 4th", "p_levels": "against shifted terms", "p_sources": "against source-by-source coverage", "p_resmooth": "Poisson, background and bin size refitted", "verdict": "survey rule",
    "k_theory": "best frequency of the Hartree-Fock line list", "theory_match": "correlation of the observed with the theoretical curve", "theory_match_measured": "the same with lines of observed wavelength only", "p_height_theory": "share of ordinary theoretical lists with a peak at least as high",
}


def lists(name):
    """What the labels and positions of one list say."""
    from fs_data import lines as nist, num
    L = nist(name)[0]
    x = L["wavenumber_cm"].to_numpy()
    seen = [np.isfinite(num(L[c])) for c in L if c.startswith("obs_wl")]
    out = dict(spectrum=name, lowest_cm=x.min(), highest_cm=x.max(), measured_share=float(seen[0].mean()) if seen else 0.0)
    N = ion(name)[1]
    a, b = L["conf_i"].map(bare), L["conf_k"].map(bare)
    full = {c: complete(c, N) if c else None for c in set(a) | set(b)}
    mult = L[["term_i", "term_k"]].astype(str).apply(lambda s: s.str.extract(r"(?:^|\s)[a-z]?\s?(\d+)[A-Z]", expand=False)) if "term_i" in L else None
    if mult is not None:
        ok = mult.notna().all(axis=1)
        if ok.sum() >= .5 * len(L):
            out["spin_change_share"] = float((mult.term_i[ok] != mult.term_k[ok]).mean())
    jump, arr = [], []
    for p, q in zip(a, b):
        p, q = full[p], full[q]
        if not p or not q:
            jump.append(None)
            arr.append("")
            continue
        u, v = {s[:2]: s[2] for s in p}, {s[:2]: s[2] for s in q}
        d = {s: v.get(s, 0) - u.get(s, 0) for s in set(u) | set(v)}
        lo, up = [s for s, w in d.items() if w == -1], [s for s, w in d.items() if w == 1]
        jump.append((lo[0], up[0]) if len(lo) == len(up) == 1 else None)
        arr.append(f"{text(p)}>{text(q)}")
    out["labelled_share"] = float(np.mean([bool(s) for s in arr]))
    J = [j for j in jump if j]
    if len(J) >= .5 * len(L):
        out["same_shell_share"] = float(np.mean([p[0] == q[0] for p, q in J]))
        l = [tuple(sorted((p[1], q[1]))) for p, q in J]
        out |= {f"{t}_share": float(np.mean([w == v for w in l])) for t, v in (("sp", (0, 1)), ("pd", (1, 2)), ("df", (2, 3)), ("fg", (3, 4)))}
    s = pd.Series(np.log(x)).groupby(np.array(arr))
    n = s.size().drop("", errors="ignore").sort_values(ascending=False)
    if n.sum() >= .5 * len(L):
        out |= dict(arrays=len(n), arrays_effective=float(1 / ((n / n.sum()) ** 2).sum()))
        for i, k in enumerate(n.index[:2]):
            out |= {f"array_{i + 1}": short(k), f"array_{i + 1}_lines": int(n[k]), f"array_{i + 1}_cm": float(np.exp(s.mean()[k]))}
        if len(n) > 1:
            r = out["array_1_cm"] / out["array_2_cm"]
            r = max(r, 1 / r)
            out |= dict(two_array_share=float(n.iloc[:2].sum() / n.sum()), two_array_ratio=r, k_first_order=2 * np.pi / np.log(r) if r > 1.001 else np.nan)
    return out


def short(a):
    """Array without the shells that both configurations share as closed shells."""
    p, q = (shells(c) for c in a.split(">"))
    same = [s for s in p if s in q and s[2] == 4 * s[1] + 2]
    return " - ".join(text([s for s in c if s not in same]) for c in (p, q))


def tabulated(T):
    from mendeleev import element
    rows = []
    for z, c in zip(T.Z, T.charge):
        e = element(int(z))
        r = [q for q in e.ionic_radii if q.charge == c]
        six = [q for q in r if q.coordination == "VI"] or r
        rows.append(dict(element=e.symbol, period=e.period, group=e.group_id, block=e.block, ionic_radius_Shannon_pm=float(np.mean([q.ionic_radius for q in six])) if six else np.nan,
                         atomic_radius_pm=e.atomic_radius if c == 0 else np.nan, polarizability_au=e.dipole_polarizability if c == 0 else np.nan))
    return pd.DataFrame(rows)


def main():
    R = pd.read_csv(FS / "ranking.csv")
    P = pd.read_csv(FS / "properties.csv").drop(columns=["k", "stable", "amplitude", "lines", "unseen", "arrays_effective"])
    G = pd.read_csv(SL / "ground.csv").drop(columns=["configuration"])
    T = R.merge(P, on="spectrum").merge(G, on="spectrum", how="left").sort_values(["Z", "charge"]).reset_index(drop=True)
    with ProcessPoolExecutor(2) as ex:
        T = T.merge(pd.DataFrame(list(ex.map(lists, T.spectrum, chunksize=8))), on="spectrum")
    T = pd.concat([T, tabulated(T)], axis=1)
    T["correlation_eV"] = T.ionization_energy - T.ionization_hf
    A = pd.read_csv(SL / "agreement.csv").rename(columns=dict(match="theory_match"))[["spectrum", "k_theory", "theory_match"]]
    O = pd.read_csv(SL / "ordinary.csv").rename(columns=dict(p_height="p_height_theory"))[["spectrum", "p_height_theory"]]
    V = pd.read_csv(SL / "posthoc" / "measured.csv")
    V = V[V.set == "survey"].rename(columns=dict(match_measured="theory_match_measured"))[["spectrum", "theory_match_measured"]]
    T = T.merge(A, on="spectrum", how="left").merge(O, on="spectrum", how="left").merge(V, on="spectrum", how="left")
    T = T.rename(columns=dict(ionization_energy="ionization_energy_eV", ionization_hf="ionization_energy_HF_eV", zeff_energy="Zeff_energy", zeff_radius="Zeff_radius", zeff_slater="Zeff_Slater", screening_slater="screening_Slater", radius_outer="radius_outer_a0",
                              radius_largest="radius_ion_a0", radius_core="radius_core_a0", radius_peak="radius_peak_a0", radius_atom="radius_rms_a0", spin_orbit="spin_orbit_cm", repulsion_F2="repulsion_F2_cm", fine_structure="fine_structure_cm", k_lo="k_low", k_hi="k_high"))
    T = T[list(COLUMNS)]
    T.to_csv(SL / "atomic_scaling_database.csv", index=False, float_format="%.6g")
    (SL / "DATABASE.md").write_text("# Atomic scaling database\n\n`atomic_scaling_database.csv`: one row for each of the 255 eligible NIST spectra. Empty = not defined or not available, never zero.\nThe 13 spectra with fewer than 200 usable lines are listed but left out of every test. The p-values are separate tests and must not be merged.\n\n"
                                    "| Column | Filled | Meaning |\n|---|---|---|\n" + "\n".join(f"| `{c}` | {T[c].notna().sum()} | {m or c.replace('_', ' ')} |" for c, m in COLUMNS.items()) + "\n")
    print(len(T), "rows", T.shape[1], "columns; filled:", {c: int(T[c].notna().sum()) for c in T.columns if T[c].notna().sum() < 255})
    return T


if __name__ == "__main__":
    main()
