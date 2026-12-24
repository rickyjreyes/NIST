"""The headline of the frozen test once more without the scan code of this study: python independent_check.py. Writes posthoc/independent.json.

Uses numpy, the raw NIST lists in prospective/raw and the frozen curves in predictions/. No bins, no fits: the spectrum of a list is
|sum over lines of exp(i k ln E)|^2 / N, with the smooth background removed by the factor 1 - exp(-(0.0863 k)^2 / 2).
Written after the evaluation. No verdict of PROTOCOL.md depends on it.
"""
import csv
import gzip
import json
import re
from pathlib import Path

import numpy as np

SL = Path(__file__).resolve().parent
K = np.linspace(.5, 80, 2500)
NUMBER = re.compile(r"\d+(\.\d+)?([eE][-+]?\d+)?")


def wavenumbers(name):
    """Distinct wavenumbers of a list without the outer 0.5% of lines at each end."""
    with gzip.open(SL / "prospective" / "raw" / f"{name}.csv.gz", "rt") as f:
        rows = list(csv.reader(f))
    i = next(j for j, h in enumerate(rows[0]) if h.strip().startswith("wn("))
    found = (NUMBER.search(r[i]) for r in rows[1:] if len(r) > i and not r[i].strip().startswith("wn("))
    x = np.array(sorted({float(m[0]) for m in found if m} - {0.0}))
    q = int(.005 * len(x))
    return x[q:len(x) - q]


def curve(x):
    s = np.log(x)
    d = np.abs(np.exp(1j * np.outer(K, s)).sum(1) * (1 - np.exp(-(.0863 * K) ** 2 / 2))) ** 2 / len(s)
    d[K * (s[-1] - s[0]) < 3 * 2 * np.pi] = np.nan  # at least three cycles
    return d


def correlation(a, b):
    m = np.isfinite(a) & np.isfinite(b)
    return np.corrcoef(a[m], b[m])[0, 1]


def compare(tier, limit=None, exchanges=20000):
    """tier: a or b. Lists that had never been used in this repository, as in section 6 of REPORT.md."""
    with open(SL / "prospective.csv") as f:
        rows = [r for r in csv.DictReader(f) if r[f"tier_{tier}_match"] and r["strict"] == "True"][:limit]
    C = np.load(SL / "predictions" / f"curves_{tier}.npz")
    names = [r["spectrum"] for r in rows]
    O = {n: curve(wavenumbers(n)) for n in names}
    M = np.array([[correlation(O[a], C[b]) for b in names] for a in names])
    g, n = np.random.default_rng(1), len(names)
    z = np.array([M[np.arange(n), g.permutation(n)].mean() for _ in range(exchanges)])
    best = np.array([K[np.nanargmax(O[a])] for a in names])
    near = lambda c: float(np.mean(np.abs(np.log(best / np.array([float(r[c]) for r in rows]))) < .03))
    return dict(lists=n, own=float(np.diag(M).mean()), exchanged=float(z.mean()), largest_exchanged=float(z.max()), p=float((np.sum(z >= np.diag(M).mean()) + 1) / (exchanges + 1)),
                own_in_report=float(np.mean([float(r[f"tier_{tier}_match"]) for r in rows])), best_k_as_predicted_3pct=near(f"tier_{tier}_k"), best_k_as_in_report_3pct=near("k"))


if __name__ == "__main__":
    out = {f"tier_{t}": compare(t) for t in "ba"}
    (SL / "posthoc" / "independent.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))
