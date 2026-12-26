"""Predictions for GWTC-7 and the rule that scores them (PROTOCOL.md, B4). The frozen GWTC-7 test of the GWTC repository is not touched.

python cc_future.py freeze          densities of ln(chirp mass) for every model -> predictions/gwtc7.csv.gz, predictions/gwtc7.json; once
python cc_future.py score FILE      one source-frame chirp mass per line (events not in GWTC-1 to GWTC-6, p_astro >= 0.5)"""
import hashlib
import json
import sys
from datetime import datetime, timezone

import cc_gw as G
import cc_population as P
from cc_law import CC, np, pd

OUT = CC / "predictions"
KEEP = ["frozen wave", "two peaks and broken power law", "Gaussian mixture", "ladder, r = 1.9032", "one loop (circle)", "Gaussian mixture x frozen wave"]
GRID = np.round(np.arange(-1., 6.49, .01), 2)


def freeze(B=4000):
    f = OUT / "gwtc7.json"
    assert not f.exists(), "already frozen"
    OUT.mkdir(exist_ok=True)
    z = np.load(CC / "models.npz")
    l = np.log(pd.read_csv(G.DATA / "events.csv").M_chirp.to_numpy())
    T = {"smooth density": P.kde(GRID)} | {f"{t} | 173 events": np.interp(GRID, P.LG, z[t]) for t in KEEP}
    new = P.fitted(l)[0]
    T |= {f"{t} | 344 events": np.interp(GRID, P.LG, new[t]) for t in KEEP if t != "frozen wave"}
    T = {t: p / np.trapezoid(p, GRID) for t, p in T.items()}
    D = pd.DataFrame(dict(ln_chirp_mass=GRID) | T)
    D.to_csv(OUT / "gwtc7.csv.gz", index=False, float_format="%.8g", compression=dict(method="gzip", mtime=0))
    s = {t: np.log(np.maximum(p, 1e-30) / T["smooth density"]) * 2 for t, p in T.items()}
    g, expect = np.random.default_rng(70), {}
    a, w = "two peaks and broken power law | 173 events", "frozen wave | 173 events"
    for n in (50, 100, 200):
        for true in (w, a):
            c = np.cumsum(T[true])
            X = np.interp(g.random((B, n)) * c[-1], c, GRID)
            d = np.interp(X, GRID, s[a]).sum(1) - np.interp(X, GRID, s[w]).sum(1)
            expect[f"{n} events, {true.split(' |')[0]} true"] = dict(quantiles_5_50_95=[float(v) for v in np.quantile(d, (.05, .5, .95))], share_positive=float((d > 0).mean()))
    ok = P.LG > P.CUT
    f.write_text(json.dumps(dict(frozen=datetime.now(timezone.utc).isoformat(timespec="seconds"), table_sha256=hashlib.sha256((OUT / "gwtc7.csv.gz").read_bytes()).hexdigest(),
        score="T(model) = 2 sum over events of ln[p(model) / p(smooth density)] at ln(source-frame chirp mass)",
        primary="lead = T(two peaks and broken power law | 173 events) - T(frozen wave | 173 events). lead > 0 supports the conventional model against the wave, lead < 0 the wave; decided if the value lies outside the central 90% of the losing model",
        secondary={"does the wave add to peaks": "T(Gaussian mixture x frozen wave) - T(Gaussian mixture), both 173 events, against its distribution when the mixture is true", "second harmonic": "|c(19.4)| / |c(9.7)| of all events above 4 solar masses; wave alone predicts the value under 'wave', the peaks the one under 'peaks'"},
        second_harmonic={t: P.power(P.LG[ok], np.interp(P.LG[ok], GRID, T[u]), np.array([9.7, 19.4])).__abs__().tolist() for t, u in (("wave", w), ("peaks", a))},
        expected_lead=expect), indent=1) + "\n")
    print(f.read_text())


def score(path):
    J = json.loads((OUT / "gwtc7.json").read_text())
    assert hashlib.sha256((OUT / "gwtc7.csv.gz").read_bytes()).hexdigest() == J["table_sha256"]
    D = pd.read_csv(OUT / "gwtc7.csv.gz")
    l = np.log(np.loadtxt(path, ndmin=1))
    at = lambda t: np.interp(l, D.ln_chirp_mass, D[t])
    T = {t: float(2 * np.log(at(t) / at("smooth density")).sum()) for t in D.columns[1:]}
    print(json.dumps(dict(events=len(l), T=T, lead=T["two peaks and broken power law | 173 events"] - T["frozen wave | 173 events"]), indent=1))


if __name__ == "__main__":
    {"freeze": freeze, "score": score}[sys.argv[1]](*sys.argv[2:])
