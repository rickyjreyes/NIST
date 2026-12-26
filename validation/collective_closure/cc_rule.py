"""The collective law with the known errors of the calculated energies (development on examined lists): python cc_rule.py [workers] -> rule.csv, results/rule.json

Plain rule: the highest peak of all calculated lines. Two rules that use the size of the errors: every group is shifted by a random error of ln E of the
size found in other elements of the same charge class, DRAWS times.
mean   highest point of the mean normalized curve
vote   the k that is within 3% of the highest peak in most draws; the share of draws is the stated probability"""
import json
import sys
from concurrent.futures import ProcessPoolExecutor

from cc_law import CC, FILTER, KG, NEAR, OLD, PC, RES, group_sums, np, pd
from pc_groups import CLASSES, charge_class
from pc_measure import kmin

DRAWS = 300
LNK = np.log(KG)


def sizes(A, Z=None):
    """Spread of the error of ln E (Hartree-Fock) per charge class: half the distance between the 16% and 84% points; without element Z"""
    ok = (A.found >= 2) & np.isfinite(A.ln_measured) & np.isfinite(A["ln HF"])
    if Z is not None:
        ok &= A.Z != Z
    A = A[ok]
    e = (A.ln_measured - A["ln HF"]).to_numpy()
    c = np.array([charge_class(q) for q in A.charge])
    return {i: float((np.quantile(e[c == i], .84) - np.quantile(e[c == i], .16)) / 2) for i in range(len(CLASSES))}


def rules(l, g, size, R, seed, draws=DRAWS):
    """l: ln E of the calculated lines, g: group numbers. Returns plain curve, mean curve, vote per k"""
    n = int(g.max()) + 1
    A = group_sums(l, g, n, KG)
    r = np.random.default_rng([51, seed])
    ok = KG >= kmin(R) - 1e-9
    plain = np.where(ok, (np.abs(A.sum(0)) * FILTER) ** 2, np.nan)
    mean, top = np.zeros(len(KG)), np.empty(draws)
    for i in range(draws):
        P = (np.abs((A * np.exp(1j * r.normal(0, size, n)[:, None] * KG[None])).sum(0)) * FILTER) ** 2
        P = np.where(ok, P, 0)
        mean += P / P.max()
        top[i] = LNK[P.argmax()]
    vote = (np.abs(top[None] - LNK[:, None]) < NEAR).mean(1)
    return plain, np.where(ok, mean / draws, np.nan), np.where(ok, vote, np.nan)


def match(a, b):
    ok = np.isfinite(a) & np.isfinite(b)
    return float(np.corrcoef(np.sqrt(np.maximum(a[ok], 0)), np.sqrt(np.maximum(b[ok], 0)))[0, 1])


def one(job):
    name, k, R, Z, q = job
    f = OLD / f"hf_{name}.npz"
    if not f.exists():
        return None
    z = np.load(f)
    g = np.unique(z["group"], return_inverse=True)[1]
    if g.max() < 1 or len(g) < 20:
        return None
    s = one.sizes[Z][charge_class(q)]
    P = rules(np.log(z["x"]), g, s, R, int.from_bytes(name.encode(), "big") % 2 ** 61)
    D = np.load(OLD / f"{name}.npz")["curve"]
    o = dict(spectrum=name, charge=q, size=s, k=k)
    for t, c in zip(("plain", "mean", "vote"), P):
        o[f"k {t}"] = float(KG[np.nanargmax(c)])
        o[f"match {t}"] = match(c, D)
    return o | dict(probability=float(np.nanmax(P[2])))


def main(workers=4):
    S = pd.read_csv(PC / "spectra.csv")
    A = pd.read_csv(PC / "groups.csv.gz")
    one.sizes = {z: sizes(A, z) for z in S.Z.unique()}
    with ProcessPoolExecutor(workers) as ex:
        T = pd.DataFrame([q for q in ex.map(one, zip(S.spectrum, S.k, S.length, S.Z, S.charge), chunksize=2) if q])
    T.to_csv(CC / "rule.csv", index=False, float_format="%.5g")
    h = {t: np.abs(np.log(T[f"k {t}"] / T.k)) < NEAR for t in ("plain", "mean", "vote")}
    o = dict(lists=len(T), sizes=sizes(A), hits={t: float(v.mean()) for t, v in h.items()}, match={t: float(T[f"match {t}"].mean()) for t in h}, stated=float(T.probability.mean()),
             by_probability=[dict(low=a, high=b, lists=int(m.sum()), stated=float(T.probability[m].mean()), hits=float(h["vote"][m].mean())) for a, b in ((0, .1), (.1, .2), (.2, .4), (.4, .7), (.7, 1.01)) for m in [(T.probability >= a) & (T.probability < b)] if m.any()])
    (RES / "rule.json").write_text(json.dumps(o, indent=1) + "\n")
    print(json.dumps(o, indent=1))


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 4)
