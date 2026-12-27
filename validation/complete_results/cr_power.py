"""How strong must a wave be to show up against clumped lines? python cr_power.py <gfall.dat> -> results/power_fe.json
A wave of amplitude A at the fixed k is put into clumped lists (lines are removed at random with the wave as probability); share of lists above the 95% limit of clumped lists without a wave."""
import json
import sys

import cr_kurucz as Q
from cr_kurucz import CR, K0, MAIN, Spectrum, gen, np


def power(name, x, n=2000):
    S = Spectrum(name, x)
    j = int(np.argmin(np.abs(S.K - K0)))
    S.tune()
    r = gen(name, 78, 0)
    null = S.curve(MAIN, *S.draw("cox", gen(name, 78, 1), n))[:, j]
    out = dict(lines=S.N, amplitude_measured=float(S.at(K0)) if hasattr(S, "at") else None, limit=float(np.quantile(null, .95)), observed=float(S.curves[MAIN][j]), power={})
    for a in (.1, .2, .3, .4, .6):
        Y = S.draw("cox", gen(name, 78, 2), n)
        y = np.round(Y[0]).astype(int)
        f = r.random((n, 1)) * 2 * np.pi
        p = (1 + a * np.cos(K0 * S.ell[None] + f)) / (1 + a)
        out["power"][str(a)] = float((S.curve(MAIN, r.binomial(y, p).astype(float))[:, j] >= out["limit"]).mean())
    return out


if __name__ == "__main__":
    x, n = Q.kurucz(sys.argv[1]), Q.nist()
    out = {"NIST": power("Fe_II", n), "Kurucz": power("kurucz_all", x)}
    (CR / "results" / "power_fe.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))
