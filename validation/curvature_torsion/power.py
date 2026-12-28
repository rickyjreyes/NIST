"""How large would the gains of the regressions have to be for the frozen test to see them? python power.py

Run after `unused.py predict` and before `unused.py evaluate`: it uses the names of the arrays and the number of lines in the unopened lists, no position.
Every unopened list is imitated by a list analysed before with at least as many arrays: its strongest arrays, the numbers of lines of the unopened list, and
measured means with the scatter that so few lines have. The test of unused.py is then applied. Writes unused/power.json."""
import json

import numpy as np
import pandas as pd

import energies as E
import unused as U

PAIRS = {"E3": ("HF + geometry", "HF"), "E4": ("HF + size + geometry", "HF + size"), "E8": ("HF + best", "HF"), "E9, first part": ("HF + size + best", "HF + size"), "E9, second part": ("conventional + best", "conventional"), "C6": ("HF + size", "HF"), "C7": ("size + geometry", "size")}


def main(draws=400, seed=20261225):
    from prospective import committed
    assert committed(U.PRED), "commit the predictions first"
    g, rule = np.random.default_rng(seed), json.loads(U.RULE.read_text())
    T = pd.read_csv(U.PRED)
    new = [np.sort(d.lines.to_numpy(int))[::-1][:25] for _, d in T.groupby("spectrum", sort=False) if len(d) >= 2]
    A = E.read()
    old = []
    for _, d in A[(A.found >= 1) & np.isfinite(A.ln_measured)].groupby("spectrum", sort=False):
        d = d.sort_values("found", ascending=False, kind="stable").head(25)
        old.append((d[E.EVERY].to_numpy(float), d.ln_measured.to_numpy(), d.width_measured.fillna(0).to_numpy(), d.found.to_numpy(float), int(d.electrons.iloc[0])))
    size = np.array([len(o[1]) for o in old])
    models = {k: (np.array([E.EVERY.index(c) for c in b]), np.array(list(b.values()))) for k, b in rule["coefficients"].items()}
    p, gains = {k: [] for k in PAIRS}, {k: [] for k in PAIRS}
    for _ in range(draws):
        err, var, seq = {k: [] for k in models}, [], []
        for n in new:
            m = len(n)
            X, y, s, f, q = old[g.choice(np.flatnonzero(size >= min(m, size.max())))]
            X, y, s, f = X[:m], y[:m], s[:m], f[:m]
            n = np.minimum(n[:len(y)], f)
            y = y + g.normal(size=len(y)) * s * np.sqrt(1 / n - 1 / f)
            with np.errstate(all="ignore"):
                L = np.log(np.abs(X))
                mid = np.nanmedian(np.where(np.isfinite(L), L, np.nan), 0)
                L = np.clip(L, mid - E.FAR, mid + E.FAR)  # as in energies.ions
            w = n / n.sum()
            z = y - w @ y
            for k, (c, b) in models.items():
                Q = np.where(np.isfinite(L[:, c]), L[:, c], np.nanmean(L[:, c], 0))
                err[k].append(w @ (z - (Q - w @ Q) @ b) ** 2)
            var.append(w @ z ** 2), seq.append(q)
        for k, (a, b) in PAIRS.items():
            d = (np.array(err[b]) - np.array(err[a])) / np.mean(var)
            r = E.flips(d, np.array(seq), 3, 1000)
            p[k].append(r["p_better"]), gains[k].append(r["mean"])
    out = dict(lists=len(new), arrays=int(sum(map(len, new))), draws=draws, note="share of imitated tests with p below the level, if the effect in the new lists were as large as in the old ones")
    out["tests"] = {k: dict(gain=float(np.mean(gains[k])), sd=float(np.std(gains[k])), power_single=float(np.mean(np.array(p[k]) < .05)), power_strictest=float(np.mean(np.array(p[k]) < .05 / 16))) for k in PAIRS}
    (U.UN / "power.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
