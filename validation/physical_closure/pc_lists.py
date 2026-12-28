"""All NIST line lists held in this repository, each once. python pc_lists.py writes lists.csv.

Sets: survey (255 lists, 200 lines and more), later (335, 60 to 199), unopened (420, 1 to 59, opened in the curvature study), rest (62, never opened
before). Closed: the 7 ions of the open predictions and Fe II beyond 50,000 per cm. The 14 isotope lists repeat the structure of their element."""
import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

PC = Path(__file__).resolve().parent
FS, SL, CT = (PC.parent / d for d in ("full_survey", "scaling_law", "curvature_torsion"))
for p in (SL, FS, PC):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))
import fs_data  # noqa: E402

RAW = {"survey": FS / "data" / "raw", "later": SL / "prospective" / "raw", "unopened": CT / "unused" / "raw", "rest": PC / "rest" / "raw"}
LEAST, RANGE = 20, .3  # a list is scanned if it has at least 20 usable lines over at least 0.3 in ln E
CM = 219474.6313632


def where():
    """Spectrum -> set"""
    return {f.name[:-7]: s for s, d in RAW.items() for f in sorted(d.glob("*.csv.gz"))}


def raw(name, group):
    L = fs_data.etv.canon.read_nist_csv(RAW[group] / f"{name}.csv.gz")
    L = L[~L["wn(cm-1)"].astype(str).str.startswith("wn(")] if "wn(cm-1)" in L else L.assign(**{"wn(cm-1)": ""})
    for c in fs_data.TEXT:
        if c not in L:
            L[c] = ""
    return L.astype(object).fillna("").reset_index(drop=True)


def lines(name, group=None):
    """Clean list by the rules of the survey, and the counts of everything left out."""
    group = group or where()[name]
    keep, fs_data.raw = fs_data.raw, lambda n: raw(n, group)
    try:
        return fs_data.lines(name)
    finally:
        fs_data.raw = keep


ROMAN = dict(I=1, V=5, X=10, L=50, C=100)


def charge(name):
    v = [ROMAN[c] for c in name.split("_")[1]]
    return sum(-a if a < b else a for a, b in zip(v, v[1:] + [0])) - 1


def one(job):
    name, group = job
    L, n = lines(name, group)
    x = L.wavenumber_cm.to_numpy(float) if len(L) else np.array([])
    named = ((L.conf_i.astype(str).str.strip() != "") & (L.conf_k.astype(str).str.strip() != "")).mean() if len(L) else 0
    o = n["with_observed_wavelength"] / max(1, n["rows"])
    return dict(spectrum=name, element=name.split("_")[0], set=group, charge=charge(name), rows=n["rows"], usable=len(x), range=float(np.log(x[-1] / x[0])) if len(x) > 1 else 0., named=float(named), observed=o)


def table():
    return pd.read_csv(PC / "lists.csv", keep_default_na=False)


def main():
    W = where()
    H = pd.read_csv(FS / "holdings.csv", keep_default_na=False)
    Z = dict(zip(H.element, H.Z))
    with ProcessPoolExecutor(4) as ex:
        T = pd.DataFrame(list(ex.map(one, W.items(), chunksize=8)))
    T.insert(2, "Z", T.element.map(Z))
    T.insert(4, "electrons", T.Z - T.charge)
    T["scanned"] = (T.usable >= LEAST) & (T.range >= RANGE)
    T = T.sort_values(["Z", "charge"], kind="stable")
    T.to_csv(PC / "lists.csv", index=False, float_format="%.6g")
    q = dict(natural_lists=int((H.label == H.element).sum()), held=len(T), elements=int(T.element.nunique()), usable_lines=int(T.usable.sum()), scanned=int(T.scanned.sum()), scanned_elements=int(T[T.scanned].element.nunique()),
             by_set=T.groupby("set").agg(lists=("spectrum", "size"), scanned=("scanned", "sum"), lines=("usable", "sum")).to_dict("index"), pairs_586=586 * 585 // 2, pairs=int(T.scanned.sum() * (T.scanned.sum() - 1) // 2))
    (PC / "results" / "lists.json").write_text(json.dumps(q, indent=1) + "\n")
    print(q)


if __name__ == "__main__":
    main()
