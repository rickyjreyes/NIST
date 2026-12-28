"""What stays under a common factor, and how a change of the observable acts (PROTOCOL.md, T0 and Part C): python sr_between.py -> results/between.json

Both parts use data that earlier studies had opened. They check derived properties and are no new evidence for a wave in any catalogue."""
import json

import sr_atoms as A  # sets the paths
import cc_population as P
from cc_gw import DATA
from sr_atoms import RES, SR, np, pd


def partial(y, x, z):
    """Correlation of the ranks of y and x with the ranks of z removed"""
    r = lambda v: pd.Series(v).rank().to_numpy()
    y, x, Z = r(y), r(x), np.stack([np.ones(len(z)), r(z)], 1)
    e = lambda v: v - Z @ np.linalg.lstsq(Z, v, rcond=None)[0]
    return A.corr(e(y), e(x))


def atoms(r):
    """Does the curve change with the common factor or with the change of the ratios?"""
    D = pd.read_csv(SR / "pairs.csv")
    f, c, m, s = np.abs(np.log(D.dilation)).to_numpy(), D.change.to_numpy(), D.match_copy.to_numpy(), D.electrons.to_numpy()
    u, o = np.unique(s), {}
    for name, x, z in (("change of the ratios, factor held", c, f), ("common factor, ratios held", f, c)):
        b = [partial(*(v[i] for v in (m, x, z))) for i in (np.concatenate([np.flatnonzero(s == q) for q in r.choice(u, len(u))]) for _ in range(2000))]
        o[name] = dict(value=partial(m, x, z), low=float(np.quantile(b, .025)), high=float(np.quantile(b, .975)))
    q = D[(D.change < .02) & (D.lines >= 50)].sort_values("dilation", ascending=False).drop_duplicates("electrons").head(8)
    o["largest common factors with ratios kept to 2%"] = q[["source", "target", "lines", "dilation", "change", "k_source", "k_target", "match_copy"]].round(4).to_dict("records")
    return o


def masses():
    """The same mergers in several mass variables. x' = x g(q): k stays if g is nearly constant, the phase turns by k <ln g>; x' = x^b: k -> k / b"""
    E = pd.read_csv(DATA / "events.csv")
    E = E[np.log(E.M_chirp) > P.CUT]
    l, m1, m2 = np.log(E.M_chirp).to_numpy(), E.mass_1_source.to_numpy(), E.mass_2_source.to_numpy()
    K = np.linspace(2, 20, 3601)
    o = {}
    for name, y in {"chirp mass": l, "total mass": np.log(m1 + m2), "larger mass": np.log(m1), "smaller mass": np.log(m2), "chirp mass seen at the detector": l + np.log1p(E.redshift.to_numpy())}.items():
        ok = np.isfinite(y)
        c = np.abs(P.power(y[ok], k=K))
        d = (y - l)[ok]
        k0 = o["chirp mass"]["k"] if o else None
        b = P.power(l[ok], k=np.array([k0]))[0] * np.exp(1j * k0 * d.mean()) if o else None
        a = P.power(y[ok], k=np.array([k0]))[0] if o else None
        o[name] = dict(events=int(ok.sum()), k=float(K[c.argmax()]), amplitude=float(2 * c.max()), mean_ln_ratio=float(d.mean()), spread_ln_ratio=float(d.std())) | (dict(amplitude_at_k_of_chirp=float(2 * abs(a)), damping_expected=float(np.exp(-k0 ** 2 * d.var() / 2)), phase_error=float(np.angle(a / b))) if o else {})
    c = np.abs(P.power(l, k=K))
    o["exponent 2, same background in turns"] = dict(k=float(K[np.argmax([abs(np.exp(1j * q * 2 * l).mean()) * (1 - np.exp(-(2 * q * P.H) ** 2 / 2)) for q in K])]), expected=float(K[c.argmax()] / 2))
    return o


if __name__ == "__main__":
    o = dict(atoms=atoms(np.random.default_rng(28)), black_holes=masses())
    (RES / "between.json").write_text(json.dumps(o, indent=1) + "\n")
    print(json.dumps(o, indent=1))
