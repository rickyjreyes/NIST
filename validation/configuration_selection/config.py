"""Electronic configuration of every spectrum, from NIST ground states and line labels."""
import csv
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

SIG = Path(__file__).resolve().parent.parent / "atomic_signatures"
sys.path[:0] = [str(SIG)]
from core import *  # noqa: E402,F403
from run import ionization  # noqa: E402

HERE = Path(__file__).resolve().parent
TRIO = ["Ti_I", "Fe_II", "Co_II"]
BLIND = "Ni_I Co_I Zn_I Ti_III V_IV Fe_IV Ni_IV Sc_IV Y_I Zr_III Nb_IV Tc_I Ag_II La_I La_II W_IV Re_IV Pt_I Hg_I Hg_II".split()
SHELL = re.compile(r"(\d)([spdfghi])(\d*)")
CORE = {"He": "1s2", "Ne": "1s2.2s2.2p6"}
CORE["Ar"] = CORE["Ne"] + ".3s2.3p6"
CORE["Kr"] = CORE["Ar"] + ".3d10.4s2.4p6"
CORE["Cd"] = CORE["Kr"] + ".4d10.5s2"
CORE["Xe"] = CORE["Cd"] + ".5p6"
CORE["Rn"] = CORE["Xe"] + ".4f14.5d10.6s2.6p6"
LETTER = "SPDFGHIKLMNOQ"


def shells(conf):
    """'[Ar].3d6.4s' -> core dict, valence dict {(n, l): count}."""
    m = re.match(r"\[?([A-Z][a-z])\]", conf)
    read = lambda s: {(int(n), "spdfghi".index(l)): int(c or 1) for n, l, c in SHELL.findall(re.sub(r"\([^)]*\)|<[^>]*>", "", s))}
    return (read(CORE[m[1]]) if m else {}), read(conf[m.end():] if m else conf)


def slater(occ, n, l):
    """Slater shielding for one electron in (n, l); occ includes it."""
    grp = lambda a, b: (a, 0 if b < 2 else b)
    me, s = grp(n, l), 0.0
    for (a, b), c in occ.items():
        if grp(a, b) == me:
            s += (c - (1 if (a, b) == (n, l) else 0)) * (0.30 if n == 1 else 0.35)
        elif l < 2:
            s += c * (0.85 if a == n - 1 else 1.0 if a < n - 1 else 0.0)
        elif a < n or (a == n and b < l):
            s += c
    return s


def term(level):
    """Ground level label -> S, L, J (nan where the label is not LS)."""
    m = re.match(r"(\d+)([A-Z])", level)
    j = re.search(r"<([\d/]+)>", level) or re.search(r"[A-Z]\*?(\d+(?:/\d+)?)$", level)
    f = lambda t: (lambda a: float(a[0]) / (float(a[1]) if len(a) > 1 else 1))(t.split("/"))
    J = f(j[1]) if j else np.nan
    return ((int(m[1]) - 1) / 2, LETTER.index(m[2]), J) if m and m[2] in LETTER else (np.nan, np.nan, J)


def num(s):
    return pd.to_numeric(s.astype(str).str.extract(r"([-\d.]+)")[0], errors="coerce").to_numpy()


def bare(conf):
    """Configuration label without parent terms."""
    return re.sub(r"\.+", ".", re.sub(r"\([^)]*\)|<[^>]*>", "", str(conf))).strip(". ")


def d_count(conf, nd_shell):
    """Occupancy of the nd subshell in a line label; nan if the label is empty."""
    if not isinstance(conf, str) or not conf.strip():
        return np.nan
    return sum(int(k or 1) for n, l, k in SHELL.findall(bare(conf)) if (int(n), l) == (nd_shell, "d"))


def mult(t):
    m = re.search(r"(\d+)[A-Z]", str(t).split(" ")[-1])
    return float(m[1]) if m else np.nan


def describe(name, info, L=None):
    """Ground-state properties, and transition properties if a line list is given."""
    w = info[name]
    core, val = shells(w["conf"])
    occ = {**core, **val}
    S, Lq, J = term(w["level"])
    Z, row = w["Z"], 0
    for a, b, r in ((21, 30, 3), (39, 48, 4), (57, 57, 5), (72, 80, 5)):
        if a <= Z <= b:
            row = r
    d = {k: v for k, v in val.items() if k[1] == 2}
    nd = val.get((row, 2), 0) if row else (d[max(d)] if d else 0)
    n, l = act = (row, 2) if row and nd else max(val)
    ze = Z - slater(occ, *act)
    out = dict(spectrum=name, Z=Z, charge=w["charge"], electrons=Z - w["charge"], configuration="[" + w["conf"] if "]" in w["conf"] and w["conf"][0] != "[" else w["conf"], level=w["level"],
               d_row=row, n_d=nd, d_holes=10 - nd if row else np.nan, S=S, L=Lq, J=J, multiplicity=2 * S + 1, parity="odd" if sum(b * c for (_, b), c in occ.items()) % 2 else "even",
               outside_core=sum(val.values()), valence_n=max(a for a, _ in val), ionization_energy=w["ie"], Z_eff=ze, spin_orbit_scale=ze ** 4 / (n ** 3 * l * (l + .5) * (l + 1)) if l else 0.0,
               hole_symmetry=min(nd, 10 - nd), half_filling_distance=abs(nd - 5))
    if L is None:
        return out
    x = L["wavenumber_cm"].to_numpy(float)
    out |= dict(lines=len(L), median_ln_x=float(np.median(np.log(x))), spread_ln_x=float(np.log(x).std()))
    ci, ck = L["conf_i"], L["conf_k"]
    lab = np.array([isinstance(a, str) and bool(a.strip()) and isinstance(b, str) and bool(b.strip()) for a, b in zip(ci, ck)])
    out["labelled_share"] = float(lab.mean())
    if row and lab.sum() >= 50:
        a, b = (np.array([d_count(c, row) for c in q]) for q in (ci, ck))
        out |= dict(d_change_share=float((a != b)[lab].mean()), d_lower_mean=float(a[lab].mean()))
    m1, m2 = (np.array([mult(t) for t in L[q]]) for q in ("term_i", "term_k"))
    ok = np.isfinite(m1) & np.isfinite(m2)
    if ok.sum() >= 50:
        out["spin_change_share"] = float((m1 != m2)[ok].mean())
    if lab.sum() >= 50:
        for q, c in (("lower", ci), ("upper", ck)):
            out[f"main_{q}_configurations"] = "; ".join(f"{k} ({v})" for k, v in pd.Series([bare(z) for z in c[lab]]).value_counts().head(3).items())
        E = num(L["Ei(cm-1)"])
        t = L["term_i"].astype(str).str.strip().str.split(" ").str[-1]
        g = re.match(r"\d+[A-Z]\*?", w["level"])
        m = (np.isfinite(E) & (E < 15000) & (t == g[0]).to_numpy()) if g else np.zeros(len(L), bool)
        if m.any() and E[m].min() < 1:
            conf0 = ci[m].iloc[int(np.argmin(E[m]))]
            e = np.unique(E[m & (ci == conf0).to_numpy()])
            out["ground_term_splitting_cm"] = float(e.max() - e.min()) if len(e) > 1 else np.nan
    return out


PROPS = ["n_d", "hole_symmetry", "half_filling_distance", "L", "S", "J", "Z", "charge", "electrons", "ionization_energy", "Z_eff", "spin_orbit_scale",
         "d_change_share", "spin_change_share", "d_lower_mean"]
CONTROLS = ["lines", "median_ln_x", "spread_ln_x"]


def table():
    info = ionization()
    names = sorted(spectra(), key=lambda n: (info[n]["Z"], info[n]["charge"]))
    return pd.DataFrame([describe(n, info, load(n)) for n in names]).set_index("spectrum")


if __name__ == "__main__":
    T = table()
    inv = pd.read_csv(SIG / "inventory.csv")
    inv.index = inv["spectrum"].str.replace(" ", "_")
    T = T.join(inv[["k_120", "k_160", "k_200", "stable", "k_lo68", "k_hi68", "phase_rad_at_20000", "amplitude", "p_free_cox", "p_holdout_cox"]])
    T.to_csv(HERE / "configuration_inventory.csv", float_format="%.6g", quoting=csv.QUOTE_MINIMAL)
    print(T[T.d_row > 0][["configuration", "level", "n_d", "S", "L", "J", "Z_eff", "spin_orbit_scale", "d_change_share", "spin_change_share", "ground_term_splitting_cm", "k_160", "stable"]].to_string())
