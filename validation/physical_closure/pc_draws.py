"""The tests of closure.json with 20,000 instead of 2,000 exchanges (PROTOCOL.md, A11): python pc_draws.py -> results/draws.json

pc_closure.py is part of the frozen rule and stays as it is. Rules, statistics, seed and exchange are its own; the first 2,000 exchanges are the same."""
import json
import sys

from pc_closure import ENERGY, SL, exchange, hits, judge, rules, scans
from pc_lists import PC, np, pd

DRAWS = 20000


def main():
    sys.path.insert(0, str(SL))
    from agreement import matrix
    T, D = scans()
    A = pd.read_csv(PC / "groups.csv.gz")
    n = A.groupby("spectrum").size()
    keep = T.spectrum.isin(n.index[n >= 2]).to_numpy()
    T, D = T[keep].reset_index(drop=True), D[keep]
    G = {a: d.reset_index(drop=True) for a, d in A.groupby("spectrum")}
    k = T.k.to_numpy()
    P = exchange(T.electrons.to_numpy(), T.charge.to_numpy(), np.random.default_rng(20261225), DRAWS)
    old = json.loads((PC / "results" / "closure.json").read_text())["rules"]
    out = {}
    for tag, col in ENERGY.items():
        KP, KR, C, _ = rules(T, G, col)
        V = {"pair rule, k within 3%": hits(KP, k, .03), "pair rule, k within 10%": hits(KP, k, .1), "group rule, k within 3%": hits(KR, k, .03), "group rule, k within 10%": hits(KR, k, .1), "group rule, curve": matrix(D, C)}
        out[tag] = {a: judge(v, P) for a, v in V.items()}
        for a, v in out[tag].items():
            assert abs(v["value"] - old[tag][a]["value"]) < 1e-9, (tag, a)
            print(f"{tag:30s} {a:26s} {v['value']:.4f} chance {v['chance']:.4f} p {old[tag][a]['p']:.5f} -> {v['p']:.5f}", flush=True)
    (PC / "results" / "draws.json").write_text(json.dumps(dict(draws=DRAWS, rules=out), indent=1) + "\n")


if __name__ == "__main__":
    main()
