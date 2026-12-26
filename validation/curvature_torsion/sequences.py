"""Test 6 and the scale question: what happens to the ratio of two array energies along an isoelectronic sequence? python sequences.py

For every pair of arrays that three or more ions of a sequence have in common: slope of ln(E_a/E_b) against ln(net charge + 1).
A curve that only grows or shrinks with the atom leaves all ratios, and so k, unchanged. Writes results/sequences.json, sequences.csv."""
import json

import numpy as np
import pandas as pd

from arrays import PRIMARY, read
from energies import OUT

COLS = {"measured": "ln_measured", "Hartree-Fock": "HF total energy", "geometry": PRIMARY, "size": "size of the orbit", "density": "density ground rest"}


def principal(a):
    """change of the principal quantum number of the jumping electron, None if more than one electron moves"""
    from atom import shells
    lo, up = (dict(((n, l), w) for n, l, w in shells(c)) for c in a.split(">"))
    lost = [k for k in lo if lo[k] > up.get(k, 0)]
    won = [k for k in up if up[k] > lo.get(k, 0)]
    return won[0][0] - lost[0][0] if len(lost) == 1 and len(won) == 1 and lo[lost[0]] - up.get(lost[0], 0) == 1 else None


def main():
    T = read()
    T = T[(T.found >= 3) & np.isfinite(T.ln_measured)].copy()
    T["jump"] = [principal(a) for a in T.array]
    T = T[T.jump.notna()]
    for k, c in COLS.items():
        T[k] = T[c] if c.startswith("ln_") else np.log(np.abs(T[c]))
    rows = []
    for N, d in T.groupby("electrons"):
        d = d[d.array.isin((c := d.groupby("array").spectrum.nunique()).index[c >= 3])]
        P = {k: d.pivot_table(index="charge", columns="array", values=k) for k in COLS}
        a, w = P["measured"], d.groupby("array").lines.sum()
        jump = d.groupby("array").jump.first()
        for i, x in enumerate(a.columns):
            for y in a.columns[i + 1:]:
                if jump[x] == jump[y]:
                    continue
                hi, lo = (x, y) if jump[x] > jump[y] else (y, x)
                r = {k: (P[k][hi] - P[k][lo]) for k in COLS}
                ok = np.all([np.isfinite(v) for v in r.values()], 0)
                if ok.sum() < 3:
                    continue
                q = np.log(a.index[ok] + 1.0)
                rows.append(dict(electrons=N, high=hi, low=lo, jump_high=jump[hi], jump_low=jump[lo], ions=int(ok.sum()), charge_min=int(a.index[ok].min()), charge_max=int(a.index[ok].max()), weight=float(np.sqrt(w[hi] * w[lo])), **{k: float(np.polyfit(q, v[ok], 1)[0]) for k, v in r.items()}))
    R = pd.DataFrame(rows)
    R.to_csv(OUT / "sequences.csv", index=False, float_format="%.4g")
    z = R[(R.jump_low == 0) & (R.jump_high >= 1)]
    med = lambda d: {k: float(d.groupby("electrons")[k].median().median()) for k in COLS}
    out = dict(pairs=len(R), sequences=int(R.electrons.nunique()), inner_and_outer=dict(pairs=len(z), sequences=int(z.electrons.nunique()), median_slope=med(z)), all_pairs=dict(median_slope=med(R)),
               correlation_with_measured={k: float(np.corrcoef(R["measured"], R[k])[0, 1]) for k in COLS if k != "measured"}, median_error={k: float((R[k] - R["measured"]).abs().median()) for k in COLS if k != "measured"}, error_if_no_change=float(R["measured"].abs().median()))
    (OUT / "sequences.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
