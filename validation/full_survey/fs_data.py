"""Raw NIST files to clean line lists, with every exclusion counted. python fs_data.py writes inventory.csv and inventory_small.csv."""
import csv
import json
import re
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

FS = Path(__file__).resolve().parent
sys.path[:0] = [str(FS.parent / "high_precision")]
from hp_engine import etv, names  # noqa: E402

TEXT = ("conf_i", "term_i", "J_i", "conf_k", "term_k", "J_k", "line_ref", "tp_ref", "Type", "intens", "Ei(cm-1)", "Ek(cm-1)")
TRIM = .005  # share of lines cut at each end of the full window
OLD_WINDOW = (5000.0, 50000.0)
RESERVED = {"Fe_II": 50000.0}


def num(s):
    return pd.to_numeric(s.astype(str).str.extract(r"(\d+(?:\.\d+)?(?:[eE][-+]?\d+)?)")[0], errors="coerce").to_numpy(float)


def raw(name):
    L = etv.canon.read_nist_csv(FS / "data" / "raw" / f"{name}.csv.gz")
    L = L[~L["wn(cm-1)"].astype(str).str.startswith("wn(")]  # NIST repeats the header where vacuum changes to air wavelengths
    for c in TEXT:
        if c not in L:
            L[c] = ""
    return L.astype(object).fillna("").reset_index(drop=True)


def lines(name, window="full"):
    """Clean list and counts. window: full (central 99% of the lines), old (5,000 to 50,000 per cm), beyond (above 50,000), none."""
    L = raw(name)
    n = dict(rows=len(L))
    wl = {k: next((c for c in L if c.startswith(p)), None) for k, p in (("observed", "obs_wl"), ("ritz", "ritz_wl"))}
    val = {k: num(L[c]) if c else np.full(len(L), np.nan) for k, c in wl.items()}
    n |= {f"with_{k}_wavelength": int(np.isfinite(v).sum()) for k, v in val.items()}
    both = np.isfinite(val["observed"]) & np.isfinite(val["ritz"])
    n["with_both"] = int(both.sum())
    n["ritz_only"] = int((np.isfinite(val["ritz"]) & ~np.isfinite(val["observed"])).sum())
    n["median_abs_difference_ppm"] = float(np.median(np.abs(val["observed"] / val["ritz"] - 1)[both]) * 1e6) if both.any() else np.nan
    u = num(L["unc_obs_wl"]) if "unc_obs_wl" in L else np.full(len(L), np.nan)
    ok = np.isfinite(u) & np.isfinite(val["observed"])
    n["with_uncertainty"] = int(ok.sum())
    n["median_uncertainty_ppm"] = float(np.median((u / val["observed"])[ok]) * 1e6) if ok.any() else np.nan
    n["with_intensity"] = int(L["intens"].astype(str).str.contains(r"\d").sum())
    n["with_transition_probability"] = int((L["Aki(s^-1)"].astype(str).str.strip() != "").sum()) if "Aki(s^-1)" in L else 0
    typ = L["Type"].astype(str).str.strip()
    n["forbidden"] = int((typ != "").sum())
    lab = (L["conf_i"].astype(str).str.strip() != "") & (L["conf_k"].astype(str).str.strip() != "")
    n["with_configurations"] = int(lab.sum())
    x = num(L["wn(cm-1)"])
    L["wavenumber_cm"] = x
    bad = ~(np.isfinite(x) & (x > 0))
    n["excluded_no_wavenumber"] = int(bad.sum())
    L = L[~bad].sort_values("wavenumber_cm", kind="stable")
    if name in RESERVED:
        assert L["wavenumber_cm"].max() <= RESERVED[name] * 1.0001, "reserved lines present"
        L = L[L["wavenumber_cm"] <= RESERVED[name]]
    key = L[["conf_i", "term_i", "J_i", "conf_k", "term_k", "J_k"]].astype(str).agg("|".join, axis=1)
    d = L["wavenumber_cm"].duplicated().to_numpy()
    n["excluded_same_wavenumber"] = int(d.sum())  # blended or unresolved components listed at one position
    n["of_these_same_transition"] = int((L.assign(k=key).duplicated(["wavenumber_cm", "k"]) & (key.str.strip("|") != "")).sum())
    L = L[~d]
    x = L["wavenumber_cm"].to_numpy()
    if window == "old":
        w = (x >= OLD_WINDOW[0]) & (x <= OLD_WINDOW[1])
    elif window == "beyond":
        w = x > OLD_WINDOW[1]
    elif window == "full":
        q = int(TRIM * len(x))
        w = np.zeros(len(x), bool)
        w[q: len(x) - q] = True
    else:
        w = np.ones(len(x), bool)
    n["excluded_outside_window"] = int((~w).sum())
    n["usable"] = int(w.sum())
    L = L[w].reset_index(drop=True)
    L["source"] = L["line_ref"].astype(str).str.split(",").str[0].str.strip()
    return L, n


def ionization():
    """Ground states and ionization energies of all ions, H to U (data/ionization_energies.csv, from NIST)."""
    d, cl = {}, lambda s: s.strip('="[]() ')
    for w in csv.reader(open(FS / "data" / "ionization_energies.csv")):
        if len(w) > 9 and cl(w[0]).isdigit():
            e = cl(w[9])
            d[cl(w[1]).replace(" ", "_")] = dict(Z=int(cl(w[0])), charge=int(cl(w[2]).strip("+")), seq=cl(w[4]), conf=cl(w[5]), level=w[6].strip('="'), ie=float(e) if e else np.nan)
    return d


def terms(L):
    f = lambda a, b: (L[a].astype(str).str.strip() + "|" + L[b].astype(str).str.strip()).to_numpy()
    return f("conf_i", "term_i"), f("conf_k", "term_k")


def arrays(L):
    """Transition array: lower and upper configuration with parent terms."""
    return (L["conf_i"].astype(str) + ">" + L["conf_k"].astype(str)).to_numpy()


def row(name):
    L, n = lines(name)
    x = L["wavenumber_cm"].to_numpy() if len(L) else np.array([np.nan])
    s = L["source"].value_counts()
    old = lines(name, "old")[1]["usable"]
    return dict(spectrum=name, **n, wavenumber_min=x[0], wavenumber_max=x[-1], usable_5000_50000=old, sources=int(len(s)), main_source=s.index[0] if len(s) else "", main_source_share=float(s.iloc[0] / len(L)) if len(L) else np.nan)


def main():
    M = json.loads((FS / "data" / "manifest.json").read_text())
    H = pd.read_csv(FS / "holdings.csv", keep_default_na=False)
    with ProcessPoolExecutor(4) as ex:
        T = pd.DataFrame(list(ex.map(row, M)))
    seen = set(names())
    T.insert(1, "catalogued", [M[n]["catalogued"] for n in T.spectrum])
    T.insert(2, "retrieved", T.pop("rows"))
    T.insert(3, "scanned_before", [n in seen for n in T.spectrum])
    T["not_retrieved"] = T.catalogued - T.retrieved
    T = T.sort_values("catalogued", ascending=False, kind="stable")
    T.to_csv(FS / "inventory.csv", index=False, float_format="%.6g")
    S = H[~((H.label == H.element) & (H.lines >= 200))].copy()
    S["reason"] = ["isotope list, a copy of the element's structure" if a != b else "fewer than 200 catalogued lines" for a, b in zip(S.label, S.element)]
    S["smallest_detectable_amplitude"] = np.where(S.lines > 0, 2 * np.sqrt(20 / S.lines.clip(lower=1)), np.nan).round(2)
    S.to_csv(FS / "inventory_small.csv", index=False)
    print(len(T), "spectra; catalogued", T.catalogued.sum(), "retrieved", T.retrieved.sum(), "usable", T.usable.sum())
    print(T[["excluded_no_wavenumber", "excluded_same_wavenumber", "excluded_outside_window"]].sum().to_dict(), "usable below 200:", T[T.usable < 200].spectrum.tolist())
    print("rows that differ from the holdings:", T[T.not_retrieved != 0][["spectrum", "catalogued", "retrieved"]].values.tolist()[:30])
    print("not eligible:", len(S), S.reason.value_counts().to_dict())


if __name__ == "__main__":
    main()
