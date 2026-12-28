"""Why did Ag II have p = 0.0110 before and 0.0062 with 20,000,000 trials? python hp_check_ag.py. Writes compare/ag_check.json.

Runs the simulator of configuration_selection/blind.py with its own seeds and with fresh ones.
"""
import json
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from hp_engine import CS, HP
sys.path.insert(0, str(CS))
import blind as B  # noqa: E402
import etv  # noqa: E402
from core import cox160  # noqa: E402

S = B.setup(B.raw("Ag_II"))
OBS = B.curve(S, S.res[1].y[None])[0].max()
COX = json.loads((CS / "blind_targets.json").read_text())["Ag_II"]["cox"]


def f(a):
    g = etv.rng_for(B.seed_of("Ag_II", 1000), a[1]) if a[0] == "published" else np.random.default_rng([77, a[1]])
    return a[0], int((B.curve(S, cox160(S, g, 500, *COX)).max(1) >= OBS).sum())


if __name__ == "__main__":
    with ProcessPoolExecutor(3) as ex:
        R = list(ex.map(f, [("published", b) for b in range(B.N // 500)] + [("fresh", b) for b in range(120)]))
    out = {k: dict(trials=500 * sum(q == k for q, _ in R), exceed=sum(v for q, v in R if q == k)) for k in ("published", "fresh")}
    for v in out.values():
        v["p"] = (v["exceed"] + 1) / (v["trials"] + 1)
    r = json.loads((HP / "runs" / "Ag_II_cox.json").read_text())
    out["twenty_million"] = dict(trials=r["trials"], exceed=r["exceed_scan"], p=(r["exceed_scan"] + 1) / (r["trials"] + 1))
    (HP / "compare" / "ag_check.json").write_text(json.dumps(out, indent=1) + "\n")
    print(out)
