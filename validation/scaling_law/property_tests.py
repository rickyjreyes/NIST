"""Every atomic property against k, amplitude and phase: python property_tests.py. Writes property_tests.csv, group_tests.csv.

Rank correlations over the 242 spectra with at least 200 lines; 20,000 permutations; Holm over all tests of the table.
rho_controlled   line count, range of the list and number of arrays removed (ranks)
rho_twins        mean of the two wave-free twins: what the catalogue alone gives
rho_beyond       what is left of the k correlation after the k of conventional theory is removed as well (198 spectra)
Phase is an angle: its correlation is the largest linear-circular correlation, always positive.
"""
from candidates import FS, SL, holm, json, np, pd
from scipy.stats import rankdata

NUM = """Z charge electrons valence_electrons ionization_energy_eV correlation_eV Zeff_energy Zeff_radius Zeff_Slater radius_outer_a0 radius_ion_a0 radius_core_a0 radius_rms_a0 ionic_radius_Shannon_pm polarizability_au
spin_orbit_cm repulsion_F2_cm coupling_ratio fine_structure_cm S L J same_shell_share spin_change_share forbidden_share sp_share pd_share df_share fg_share two_array_share two_array_ratio arrays arrays_effective listed_share lines decades sources""".split()
CAT = ["block", "period", "electrons", "Z", "charge"]
CONTROL = ["lines", "decades"]
rk = lambda v: (rankdata(v) - (len(v) + 1) / 2)


def spearman(x, y, g, controls=(), n=20000):
    a, b = rk(x), rk(y)
    if len(controls):
        C = np.column_stack([np.ones(len(a))] + [rk(c) for c in controls])
        a, b = (v - C @ np.linalg.lstsq(C, v, rcond=None)[0] for v in (a, b))
    q = np.sqrt((a @ a) * (b @ b))
    if q < 1e-9:
        return np.nan, np.nan
    z = g.permuted(np.repeat(b[None], n, 0), axis=1) @ a / q
    o = a @ b / q
    return float(o), float((np.sum(np.abs(z) >= abs(o) - 1e-12) + 1) / (n + 1))


def circular(x, phi, g, n=20000):
    a = rk(x)
    a = a / np.sqrt(a @ a)
    U = np.column_stack([np.cos(phi), np.sin(phi)])
    U = U - U.mean(0)
    W = U @ np.linalg.inv(np.linalg.cholesky(U.T @ U)).T
    o = np.sqrt(((a @ W) ** 2).sum())
    z = np.sqrt(((g.permuted(np.repeat(a[None], n, 0), axis=1) @ W) ** 2).sum(1))
    return float(o), float((np.sum(z >= o - 1e-12) + 1) / (n + 1))


def main():
    g = np.random.default_rng(20261224)
    T = pd.read_csv(SL / "atomic_scaling_database.csv")
    T = T[T.lines >= 200].reset_index(drop=True)
    tw = [json.loads((FS / "twins" / f"{n}.json").read_text())["twins"] for n in T.spectrum]
    rows = []
    for tag, Q in (("k", T), ("k, stable spectra", T[T.stable]), ("amplitude", T)):
        y = "amplitude" if tag == "amplitude" else "k"
        for x in NUM:
            v = Q[[x, y, "k_theory", *CONTROL]].copy() if x not in CONTROL else Q[[x, y, "k_theory", *[c for c in CONTROL if c != x]]].copy()
            v = v[v[x].notna()]
            if len(v) < 30 or v[x].nunique() < 3:
                continue
            c = [v[q] for q in CONTROL if q != x]
            r, p = spearman(v[x], v[y], g)
            rc, pc = spearman(v[x], v[y], g, c)
            r2 = np.mean([spearman(v[x], [tw[i][j]["k" if y == "k" else "amplitude"] for i in v.index], g, n=2)[0] for j in (0, 1)])
            w = v[v.k_theory.notna()]
            rb, pb = spearman(w[x], w[y], g, [w.k_theory] + [w[q] for q in CONTROL if q != x]) if y == "k" and len(w) >= 30 else (np.nan, np.nan)
            rows.append(dict(outcome=tag, property=x, spectra=len(v), rho=r, p=p, rho_controlled=rc, p_controlled=pc, rho_twins=float(r2), rho_beyond=rb, p_beyond=pb))
    for x in NUM:
        v = T[T[x].notna()]
        if len(v) >= 30 and v[x].nunique() >= 3:
            r, p = circular(v[x], v.phase, g)
            rows.append(dict(outcome="phase", property=x, spectra=len(v), rho=r, p=p))
    R = pd.DataFrame(rows)
    R["p_holm"] = holm(R.p.to_numpy())
    q = R.p_controlled.notna()
    R.loc[q, "p_controlled_holm"] = holm(R.p_controlled[q].to_numpy())
    R.to_csv(SL / "property_tests.csv", index=False, float_format="%.4g")
    print(R[(R.p_holm < .05) | (R.p_controlled_holm < .05)].round(4).to_string())
    print("tests", len(R), "smallest corrected p for phase", R[R.outcome == "phase"].p_holm.min())
    G = []
    for x in CAT:  # do members of a group share their k?
        for tag, k in (("observed", T.k), ("twin 0", pd.Series([t[0]["k"] for t in tw])), ("twin 1", pd.Series([t[1]["k"] for t in tw]))):
            n = T.groupby(x).k.transform("size")
            a, i = rk(k[n >= 3]), pd.factorize(T[x][n >= 3])[0]
            c = np.bincount(i)
            f = lambda u: (np.stack([u[:, i == j].sum(1) for j in range(len(c))], 1) ** 2 / c).sum(1)
            o, z = f(a[None])[0], f(g.permuted(np.repeat(a[None], 20000, 0), axis=1))
            G.append(dict(group=x, data=tag, groups=len(c), spectra=len(a), eta2=o / (a @ a), eta2_shuffled=z.mean() / (a @ a), p=(np.sum(z >= o) + 1) / 20001))
    G = pd.DataFrame(G)
    G.to_csv(SL / "group_tests.csv", index=False, float_format="%.4g")
    print(G.round(4).to_string())


if __name__ == "__main__":
    main()
