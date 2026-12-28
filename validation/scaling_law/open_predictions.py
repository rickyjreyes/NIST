"""Predictions for d-shell ions that have fewer than 60 lines in the NIST database, or none: python open_predictions.py [workers].
Writes predictions/open.csv and predictions/open.json. Only future measurements can test them.

nd^N ions, n = 3, 4, 5, 3 <= N <= 9, charge 2 to 8, not beyond uranium. Two arrays by the rule of transfer.py, Hartree-Fock energies, the strongest lines.
The length of a future list is not known: k is given for 100, 200 and 400 lines. `steady` = the three agree within 3%.
The curve, k68 and k90 belong to 200 lines; the weight of the curve is the frozen one of tier A.
"""
import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone

import numpy as np
import pandas as pd

from ground import table as ions
from model import FS, predict, select
from prospective import PRE, New, density, region, score, sha, short, theory_curve
from transfer import rule

LENGTHS = (100, 200, 400)


def wanted():
    """Ions of the rule and the number of their lines in the database."""
    H = pd.read_csv(FS / "holdings.csv", keep_default_na=False)
    have = dict(zip(H.spectrum.str.replace(" ", "_"), H.lines))
    out = []
    for n, i in ions().items():
        q = i["charge"]
        if 2 <= q <= 8 and have.get(n, 0) < 60 and rule(i["Z"], i["Z"] - q, i["conf"]) is not None:
            out.append((n, i["Z"], i["Z"] - q, i["conf"], int(have.get(n, 0))))
    return out


def one(job):
    n, Z, N, conf, lines = job
    try:
        d = predict(Z, N, rule(Z, N, conf) * max(LENGTHS))
        if d is None or len(d["table"]) < 2:
            return n, None
        q = {m: theory_curve(d["x"][select(d, False, m)]) for m in LENGTHS if len(d["x"]) >= m}
        if 200 not in q or q[200] is None:
            return n, None
        i = select(d, False, 200)
        l, a = np.log(d["x"][i]), d["array"][i]
        m = sorted((float(l[a == j].mean()), int((a == j).sum())) for j in np.unique(a))
        return n, dict(Z=Z, charge=Z - N, electrons=N, ground=conf, lines_in_database=lines, E_low=np.exp(m[0][0]), E_high=np.exp(m[-1][0]), lines_low=m[0][1], lines_high=m[-1][1], k={j: (v[1] if v else None) for j, v in q.items()}, R=q[200][2], curve=q[200][0])
    except Exception as e:
        return n, f"{type(e).__name__}: {e}"[:120]


def main(workers):
    J = wanted()
    b = json.loads((PRE / "tier_a.json").read_text())["weights"]["rule"]["2+"]
    seen_k, rows, C, bad = short()[1], [], {}, {}
    with ProcessPoolExecutor(workers) as ex:
        for n, d in ex.map(one, J):
            if not isinstance(d, dict):
                bad[n] = d
                continue
            k = d["k"][200]
            p = density(New(pd.DataFrame(dict(length=[d["R"]])), [k], seen_k).P0[0], score(d["curve"]), b)
            v = [x for x in d["k"].values() if x]
            C[n] = d["curve"]
            rows.append(dict(ion=n, **{c: d[c] for c in ("Z", "charge", "electrons", "ground", "lines_in_database")}, E_low=round(d["E_low"]), E_high=round(d["E_high"]), ratio=round(d["E_high"] / d["E_low"], 4), k=round(k, 2), recurrence_ratio=round(float(np.exp(2 * np.pi / k)), 4),
                             k_100_lines=round(d["k"][100], 2) if d["k"].get(100) else None, k_400_lines=round(d["k"][400], 2) if d["k"].get(400) else None, steady=bool(len(v) == 3 and max(v) / min(v) < 1.03), k68=region(p, .68)[0], k90=region(p, .90)[0]))
            print(n, rows[-1]["ratio"], rows[-1]["k"], rows[-1]["steady"], flush=True)
    T = pd.DataFrame(rows).sort_values(["Z", "charge"])
    T.to_csv(PRE / "open.csv", index=False)
    np.savez_compressed(PRE / "curves_open.npz", **C)
    (PRE / "open.json").write_text(json.dumps(dict(frozen=datetime.now(timezone.utc).isoformat(timespec="seconds"), ions=len(T), steady=int(T.steady.sum()), weight=b, not_calculated=bad, curves_sha256=sha(PRE / "curves_open.npz"), table_sha256=sha(PRE / "open.csv"),
        rejection="With at least 20 new lists of 60 or more measured lines: the rule is rejected if the mean correlation of measured and predicted curves does not exceed that of shuffled predictions with p < 0.01, or if fewer than 70% of the 90% sets hold the measured best k."), indent=1) + "\n")
    print(len(T), "ions,", int(T.steady.sum()), "steady; not calculated:", bad)


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 2)
