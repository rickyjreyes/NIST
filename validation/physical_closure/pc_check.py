"""Independent check of the blind test: python pc_check.py -> results/check.json

Own reading of the NIST tables, own list of lines, own scan (no bins, background as a filter in frequency), own estimate of chance.
Nothing of this study is imported. Only the measured and predicted k are read from levels/blind.csv."""
import csv
import gzip
import io
import json
import re
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

D = Path(__file__).parent
K, Q = np.linspace(.5, 80, 2500), .0863


def configuration(s):
    """3d8.(3F).4s -> {(3, 2): 8, (4, 0): 1}"""
    out = Counter()
    for t in re.sub(r"\([^)]*\)?|<[^>]*>", "", s).split("."):
        m = re.fullmatch(r"(\d+)([spdfghik])(\d*)\*?", t.strip())
        if m:
            out[int(m[1]), "spdfghik".index(m[2])] += int(m[3] or 1)
        elif t.strip():
            return None
    return out


def filled(C):
    """Some configurations of a table leave out a full inner shell that others name. All get the same number of electrons"""
    n, most, out = max(sum(c.values()) for c in C), Counter(), []
    for c in C:
        for s, v in c.items():
            most[s] = max(most[s], v)
    for c in C:
        c = Counter(c)
        for s in sorted(most):
            if s not in c and most[s] == 4 * s[1] + 2 <= n - sum(c.values()) and s < min(c):
                c[s] = most[s]
        out.append(frozenset(c.items()) if sum(c.values()) == n else None)
    return out


def lines(name):
    L = []
    for r in csv.DictReader(io.StringIO(gzip.open(D / "levels" / "raw" / f"{name}.tsv.gz", "rt").read()), delimiter="\t"):
        try:
            a, _, b = r["J"].strip().partition("/")
            j, e, c = float(a) / float(b or 1), float(r["Level (cm-1)"].replace(" ", "")), configuration(r["Configuration"])
        except ValueError:
            continue
        if c and not r["Prefix"].strip() and not r["Suffix"].strip():
            L.append((c, j, e))
    L = [(c, j, e) for c, (_, j, e) in zip(filled([q[0] for q in L]), L) if c]
    G = defaultdict(list)
    for i, (c, j, e) in enumerate(L):
        for d, l, f in L[i + 1:]:
            x = Counter(dict(c))
            x.subtract(dict(d))
            x = {s: v for s, v in x.items() if v}
            if sorted(x.values()) == [-1, 1] and abs(np.diff([s[1] for s in x])[0]) == 1 and abs(j - l) <= 1 and j + l > 0 and e != f:
                G[frozenset((c, d))].append(abs(e - f))
    x = np.unique([v for g in G.values() for v in g if v >= np.mean(g) / 4])
    q = int(.005 * len(x))
    return np.log(x[q:len(x) - q])


def frequency(l):
    P = np.abs(np.exp(1j * np.outer(K, l)).sum(1) * (1 - np.exp(-(K * Q) ** 2 / 2))) ** 2
    P[K < 6 * np.pi / (l[-1] - l[0])] = 0
    return K[P.argmax()]


def main():
    T = [r for r in csv.DictReader(open(D / "levels" / "blind.csv")) if r["calculated levels too"] == "False"]
    X = [(r, lines(r["spectrum"])) for r in T]
    X = [(r, l) for r, l in X if len(l) >= 20]
    k, old, seq = np.array([frequency(l) for _, l in X]), np.array([float(r["k"]) for r, _ in X]), np.array([int(r["electrons"]) for r, _ in X])
    near = lambda a, b: np.abs(np.log(a / b)) < .03  # noqa: E731
    out = {"ions": len(X), "of": len(T), "same number of lines": sum(len(l) == int(r["lines"]) for r, l in X), "same k within 3%": float(near(k, old).mean())}
    g, U = np.random.default_rng(5), np.unique(seq)
    for name, c in (("all calculated lines", "k, lines mixed"), ("one ratio, one integer", "k, pairs mixed")):
        p = np.array([float(r[c] or "nan") for r, _ in X])
        z = []
        for _ in range(4000):
            m = dict(zip(U, g.permutation(U)))
            z.append(np.mean([near(a, g.choice(p[seq == m[s]])) for a, s in zip(k, seq)]))
        v = float(near(k, p).mean())
        out[name] = {"k within 3%": v, "exchanged": float(np.mean(z)), "p": float((np.sum(np.array(z) >= v - 1e-12) + 1) / 4001)}
    (D / "results" / "check.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
