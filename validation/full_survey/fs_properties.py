"""Physical and catalogue properties of every spectrum and their rank correlations: python fs_properties.py [weights.txt]

weights.txt is NIST's plain-text table of atomic weights; it is read once and kept as data/atomic_weights.json.
Writes properties.csv, correlations.csv, relations.json.
"""
import json
import re
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
from scipy.stats import norm, rankdata

from fs_data import arrays, ionization, lines, terms
from fs_engine import FS
from fs_prospective import pc
from hp_engine import names
from config import SHELL, bare, describe, num as number
from relations import holm

g = np.random.default_rng(20261226)
PHYS = ["Z", "mass", "charge", "electrons", "valence_electrons", "open_shell", "orbital_l", "S", "L", "J", "ionization_energy", "fine_structure", "levels", "level_density", "lines_per_level", "arrays_effective", "configurations_effective", "listed_share", "forbidden_share"]
CAT = ["lines", "line_density", "decades", "sources", "main_source_share", "intensity_share", "ritz_only_share"]
OUT = ["k", "amplitude", "agreement_200", "evidence"]


def weights(path=None):
    f = FS / "data" / "atomic_weights.json"
    if path:
        w, z = {}, None
        for r in open(path, encoding="utf-8", errors="replace"):
            if r.startswith("Atomic Number"):
                z = int(r.split("=")[1])
            m = re.match(r"Standard Atomic Weight = \[?([\d.]+)(?:,\s*([\d.]+))?", r)
            if m and z not in w:
                w[z] = (float(m[1]) + float(m[2])) / 2 if m[2] else float(m[1])
        f.write_text(json.dumps(w) + "\n")
    return {int(k): v for k, v in json.loads(f.read_text()).items()}


def jnum(j):
    m = re.fullmatch(r"(\d+)(?:/(\d+))?", str(j).strip())
    return float(m[1]) / float(m[2] or 1) if m else np.nan


def level_facts(L):
    """Levels, measured fine-structure splitting, share of allowed pairs that are listed."""
    a, b, x = number(L["Ei(cm-1)"]), number(L["Ek(cm-1)"]), L["wavenumber_cm"].to_numpy(float)
    ok = np.isfinite(a) & np.isfinite(b) & (np.abs(np.abs(b - a) - x) < np.maximum(5, 1e-3 * x))
    if ok.sum() < 50:
        return {}
    lo, up = terms(L)
    lev = {}
    for e, t, j in ((a, lo, "J_i"), (b, up, "J_k")):
        for p, q, w in zip(e[ok], t[ok], L[j][ok]):
            lev[round(float(p), 2)] = (q, jnum(w), q.endswith("*"))
    E = np.array(sorted(lev))
    T = pd.DataFrame([(e, lev[e][0]) for e in E], columns=["e", "t"])
    r = T[~T.t.str.strip("| ").eq("")].groupby("t").e.agg(["min", "max", "size"])
    r = r[r["size"] > 1]
    out = dict(levels=len(E), level_density=len(E) / max(E[-1] - E[0], 1) * 1000, lines_per_level=2 * len(L) / len(E), fine_structure=float((r["max"] - r["min"]).median()) if len(r) >= 5 else np.nan)
    if len(E) <= 4000:
        J, odd = np.array([lev[e][1] for e in E]), np.array([lev[e][2] for e in E])
        i, k = np.triu_indices(len(E), 1)
        d = E[k] - E[i]
        w = (d >= x.min()) & (d <= x.max()) & (odd[i] != odd[k]) & (np.abs(J[i] - J[k]) <= 1) & (J[i] + J[k] > 0)
        code = {e: n for n, e in enumerate(E)}
        lst = {tuple(sorted((code[round(float(p), 2)], code[round(float(q), 2)]))) for p, q in zip(a[ok], b[ok])}
        out["listed_share"] = float(np.mean([(p, q) in lst for p, q in zip(i[w], k[w])])) if w.any() else np.nan
    return out


def one(a):
    name, w = a
    d = json.loads((FS / "results" / f"{name}.json").read_text())
    info = ionization()
    L, n = lines(name)
    q = info[name]
    val = [(int(c or 1), "spdfghi".index(l)) for _, l, c in SHELL.findall(bare(q["conf"].split("]")[-1]))]
    row = dict(spectrum=name, configuration=q["conf"], Z=q["Z"], mass=w.get(q["Z"], np.nan), charge=q["charge"], electrons=q["Z"] - q["charge"], ionization_energy=q["ie"], valence_electrons=sum(c for c, _ in val),
               open_shell=int(any(c not in (2 * (2 * l + 1),) for c, l in val)), orbital_l=val[-1][1] if val else np.nan)
    try:
        f = describe(name, info)
        row |= dict(S=f["S"], L=f["L"], J=f["J"])
    except Exception:  # ground-state label that is not in LS form
        pass
    row |= level_facts(L)
    if d["labelled_configurations"] >= .8:
        for key, v in (("arrays_effective", arrays(L)), ("configurations_effective", np.r_[L["conf_i"].astype(str), L["conf_k"].astype(str)])):
            s = pd.Series(v).value_counts(normalize=True)
            row[key] = float(1 / (s ** 2).sum())
    row |= dict(lines=d["lines"], line_density=d["lines"] / d["decades"], decades=d["decades"], sources=L["source"].nunique(), main_source_share=float(L["source"].value_counts(normalize=True).iloc[0]), intensity_share=n["with_intensity"] / n["rows"],
                ritz_only_share=n["ritz_only"] / n["rows"], forbidden_share=n["forbidden"] / n["rows"])
    return row | dict(k=d["k"], stable=d["stable"], amplitude=d["amplitude"], agreement_200=d["coherence"][0]["agreement"] if d["coherence"] else np.nan, evidence=float(norm.isf(np.clip(pc(d), 1e-9, 1 - 1e-9))))


def correlate(a, b, n=20000):
    r = [rankdata(v) - (len(a) + 1) / 2 for v in (a, b)]
    q = np.sqrt((r[0] @ r[0]) * (r[1] @ r[1]))
    if q == 0:
        return np.nan, 1.0
    o = r[0] @ r[1] / q
    z = np.array([r[0] @ g.permutation(r[1]) for _ in range(n)]) / q
    return float(o), float((np.sum(np.abs(z) >= abs(o) - 1e-12) + 1) / (n + 1))


def controlled(v, x, y):
    """Rank correlation with line count and window length removed."""
    r = np.column_stack([rankdata(v[c]) for c in (x, y, "lines", "decades")])
    Z = np.column_stack([np.ones(len(r)), r[:, 2:]])
    a, b = (r[:, i] - Z @ np.linalg.lstsq(Z, r[:, i], rcond=None)[0] for i in (0, 1))
    q = np.sqrt((a @ a) * (b @ b))
    if q < 1e-9:
        return np.nan, np.nan
    z = np.array([a @ g.permutation(b) for _ in range(20000)]) / q
    return float(a @ b / q), float((np.sum(np.abs(z) >= abs(a @ b / q)) + 1) / 20001)


def closeness(T, key, col, tol):
    """Pairs that share key: share with col within tol, and the mean difference, against shuffled values."""
    T = T.dropna(subset=[col])
    a, b = np.triu_indices(len(T), 1)
    s = T[key].to_numpy()
    w = s[a] == s[b]
    a, b, v = a[w], b[w], T[col].to_numpy()
    f = lambda u: (float((np.abs(u[a] - u[b]) <= tol).mean()), float(np.abs(u[a] - u[b]).mean()))
    o, z = f(v), np.array([f(g.permutation(v)) for _ in range(10000)])
    return dict(pairs=int(len(a)), close=o[0], close_shuffled=float(z[:, 0].mean()), p_close=float((np.sum(z[:, 0] >= o[0]) + 1) / 10001), mean_difference=o[1], mean_difference_shuffled=float(z[:, 1].mean()), p_difference=float((np.sum(z[:, 1] <= o[1]) + 1) / 10001))


def main():
    w = weights(sys.argv[1] if len(sys.argv) > 1 else None)
    N = [p.stem for p in (FS / "results").glob("*.json")]
    with ProcessPoolExecutor(4) as ex:
        T = pd.DataFrame(list(ex.map(one, [(n, w) for n in N])))
    seen = set(names())
    T["unseen"] = [n not in seen for n in T.spectrum]
    T = T.sort_values(["Z", "charge"])
    T.to_csv(FS / "properties.csv", index=False, float_format="%.6g")
    tw = {p.stem: json.loads(p.read_text())["twins"] for p in (FS / "twins").glob("*.json")}  # the same correlations in spectra without a wave
    W = pd.concat([T[T.spectrum.isin(tw)].assign(**{c: [f(tw[n][i]) for n in T.spectrum if n in tw] for c, f in (("k", lambda q: q["k"]), ("stable", lambda q: q["stable"]), ("amplitude", lambda q: q["amplitude"]), ("agreement_200", lambda q: q.get("agreement_200", np.nan)), ("evidence", lambda q: float(norm.isf(np.clip(q["p_scan"], 1e-9, 1 - 1e-9)))))}) for i in (0, 1)]) if tw else T.iloc[:0]
    W = W[W.lines >= 200]
    T = T[T.lines >= 200]
    R = []
    for y in OUT:
        Q = T[T.stable] if y == "k" else T
        for x in PHYS + CAT:
            v = Q[[x, y, "lines"]].dropna() if x != "lines" else Q[[x, y]].dropna()
            if len(v) >= 30:
                rho, p = correlate(v[x].to_numpy(float), v[y].to_numpy(float))
                r2, p2 = controlled(Q[list(dict.fromkeys([x, y, "lines", "decades"]))].dropna(), x, y) if x not in ("lines", "decades", "line_density") else (np.nan, np.nan)
                w = (W[W.stable.astype(bool)] if y == "k" else W)[[x, y]].dropna().astype(float)
                R.append(dict(outcome=y, property=x, kind="physical" if x in PHYS else "catalogue", spectra=len(v), rho=rho, p=p, rho_controlled=r2, p_controlled=p2, rho_twins=float(np.corrcoef(rankdata(w[x]), rankdata(w[y]))[0, 1]) if len(w) >= 30 and w[x].nunique() > 1 else np.nan))
    R = pd.DataFrame(R)
    R["p_holm"] = holm(R.p.to_numpy())
    ok = R.p_controlled.notna()
    R.loc[ok, "p_controlled_holm"] = holm(R.p_controlled[ok].to_numpy())
    R.sort_values("p").to_csv(FS / "correlations.csv", index=False, float_format="%.4g")
    s = T[T.stable]
    rel = {}
    for lab, key in (("same element, different charge", "Z"), ("same number of electrons", "electrons"), ("same ground configuration", "configuration")):
        rel[lab] = {f"k, stable spectra": closeness(s, key, "k", 1.0), "amplitude": closeness(T, key, "amplitude", .05), "agreement of subsets of 200": closeness(T, key, "agreement_200", .1)}
    rel["same number of electrons, charge 3 or more"] = {"k, stable spectra": closeness(s[s.charge >= 3], "electrons", "k", 1.0)}
    (FS / "relations.json").write_text(json.dumps(rel, indent=1) + "\n")
    print(R.sort_values("p").head(24).round(4).to_string(index=False))
    print(json.dumps(rel, indent=0)[:3000])


if __name__ == "__main__":
    main()
