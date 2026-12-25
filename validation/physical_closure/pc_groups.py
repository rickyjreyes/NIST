"""Transition groups of every list: energies, neighbour correction, and the frozen rules for q, n and k (PROTOCOL.md, A4 and A5).

python pc_groups.py rest             Hartree-Fock for the lists that no earlier study opened -> rest/groups.csv
python pc_groups.py lines [workers]  calculated lines of all lists -> cache/hf_<spectrum>.npz (for the line rule)
python pc_groups.py                  groups.csv.gz: one row per list and group
"""
import sys
import time
from concurrent.futures import ProcessPoolExecutor

from pc_lists import CM, CT, PC, np, pd, table
from pc_measure import CACHE, KG, QBG, kmin

sys.path.append(str(CT))
KEEP = ["spectrum", "set", "Z", "charge", "electrons", "array", "lines", "found", "ln_measured", "width_measured", "HF lines", "HF width", "HF total energy", "Slater's rules", "hydrogen formula", "size of the orbit"]
CLASSES = (0, 1, 2, 3, 5, 9)  # lowest charge of each class
SPAN = 4


# ------------------------------------------------------------------- the rules
def pair_rule(m, s, w, R, top=1):
    """Pair of groups and integer with the largest expected interference term: (k, n, ln q, a, b), k = 2 pi n / ln q. m: mean ln E, s: widths, w: lines."""
    i, j = np.triu_indices(len(m), 1)
    d = np.abs(m[i] - m[j])
    ok = d > 2 * np.pi / KG[-1]
    i, j, d = i[ok], j[ok], d[ok]
    if not len(d):
        return None
    n = np.arange(1, int(KG[-1] * d.max() / (2 * np.pi)) + 1)
    k = 2 * np.pi * n[None] / d[:, None]
    f = (w[i] * w[j])[:, None] * np.exp(-k ** 2 * (s[i] ** 2 + s[j] ** 2)[:, None] / 2) * (1 - np.exp(-(k * QBG) ** 2 / 2)) ** 2
    f = np.where((k >= kmin(R)) & (k <= KG[-1]), f, -1)
    o = np.argsort(-f, axis=None)[:top]
    out = [(float(k[a, b]), int(n[b]), float(d[a]), int(i[a]), int(j[a]), float(f[a, b])) for a, b in zip(*np.unravel_index(o, f.shape)) if f[a, b] > 0]
    return (out[0] if out else None) if top == 1 else out


def group_curve(m, s, w, k=KG):
    """D(k) of all groups together up to a factor (closed form of the interference law)"""
    a = (w[:, None] * np.exp(1j * k[None] * m[:, None] - (k[None] * s[:, None]) ** 2 / 2)).sum(0) / w.sum()
    return np.abs(a * (1 - np.exp(-(k * QBG) ** 2 / 2))) ** 2


def group_rule(m, s, w, R):
    c = np.where(KG >= kmin(R) - 1e-9, group_curve(m, s, w), np.nan)
    return float(KG[np.nanargmax(c)]), c


# ------------------------------------------------------- neighbour correction
def charge_class(q):
    return int(np.searchsorted(CLASSES, q, side="right") - 1)


def neighbours(T, known=None):
    """Error of Hartree-Fock expected from the isoelectronic neighbours, before shrinking. T: rows to correct; known: rows with measured energies."""
    known = T if known is None else known
    ok = np.isfinite(known.ln_measured) & (known["HF lines"] > 0) & (known.found > 0)
    K = known[ok]
    e = (K.ln_measured - np.log(K["HF lines"] * CM)).to_numpy()
    D = {}
    for a, z, q, f, y in zip(zip(K.electrons, K.array), K.Z, K.charge, K.found, e):
        D.setdefault(a, []).append((z, q, f / (f + 2), y))
    out = np.full(len(T), np.nan)
    for i, (n, a, z, q) in enumerate(zip(T.electrons, T.array, T.Z, T.charge)):
        g = [(w / (z - Z) ** 2, y * (c + 1) / (q + 1)) for Z, c, w, y in D.get((n, a), ()) if Z != z and abs(Z - z) <= SPAN]
        if g:
            g = np.array(g)
            out[i] = (g[:, 0] * g[:, 1]).sum() / g[:, 0].sum()
    return out


GRID = np.arange(0, 1.51, .1)


def shrink(y, c, w, klass, Z, leave=True):
    """Factor per charge class with the least mean absolute error, on a grid of 0.1; without the element itself if leave"""
    ok = np.isfinite(y) & np.isfinite(c)
    loss = np.where(ok, w, 0)[:, None] * np.abs(np.where(ok, y, 0)[:, None] - GRID * np.where(ok, c, 0)[:, None])
    total = {q: loss[klass == q].sum(0) for q in np.unique(klass)}
    if not leave:
        return {int(q): float(GRID[t.argmin()]) for q, t in total.items()}
    out = np.zeros(len(y))
    for q, t in total.items():
        for z in np.unique(Z[klass == q]):
            m = (klass == q) & (Z == z)
            out[m] = GRID[(t - loss[m].sum(0)).argmin()]
    return out


def corrected(T):
    """Hartree-Fock ln E (1/cm) with the neighbour correction; every element is left out of its own correction"""
    hf = np.log(T["HF lines"].to_numpy(float) * CM)
    c = neighbours(T)
    k = np.array([charge_class(q) for q in T.charge])
    y = T.ln_measured.to_numpy(float) - hf
    f = T.found.fillna(0).to_numpy(float)
    c = np.clip(c, -.5, .5)
    return hf + shrink(y, c, f / (f + 2), k, T.Z.to_numpy()) * np.nan_to_num(c), c


# ------------------------------------------------------------------ the tables
def conf(c):
    from atom import shells
    return tuple(tuple(int(v) for v in s) for s in shells(c))


def rest_one(job):
    name, group = job
    import arrays
    import gaps
    from model import ion, labels, predict, select
    from pc_lists import lines
    try:
        L = lines(name, group)[0]
        n, share = labels(name, L)
        if share < .5 or len(n) < 2:
            return name, f"names of {len(n)} groups cover {share:.2f} of the list"
        Z, N = ion(name)
        d = predict(Z, N, n)
        if d is None or len(d["table"]) < 2:
            return name, "no theory"
        i = select(d)
        l, a, t = np.log(d["x"][i]), d["array"][i], d["table"]
        g = [l[a == int(r)] for r in t[:, 0]]
        names = [str(x) for x in d["arrays"]]
        gaps.save(name, [names[int(x)] for x in t[:, 0]])
        x = np.log(L.wavenumber_cm.astype(float))
        from model import bare, complete, text
        full = {c: (lambda q: text(q) if q else "")(complete(c, N) if c else None) for c in set(L.conf_i.map(bare)) | set(L.conf_k.map(bare))}
        h = x.groupby(L.conf_i.map(bare).map(full) + ">" + L.conf_k.map(bare).map(full))
        M = pd.DataFrame(dict(found=h.size(), ln_measured=h.mean(), width_measured=h.std(ddof=0)))
        return name, arrays.rows_of(name, "rest", Z, N, t, names, np.array([[v.mean() if len(v) else np.nan, v.std() if len(v) else np.nan, w] for v, w in zip(g, t[:, 1])]), M)
    except Exception as e:
        return name, f"{type(e).__name__}: {e}"[:120]


def rest(workers=2):
    from fs_data import ionization
    I = ionization()
    T = table()
    T = T[(T.set == "rest") & T.spectrum.isin(I) & (T.usable >= 2)]
    rows, no = [], {}
    with ProcessPoolExecutor(workers) as ex:
        for n, r in ex.map(rest_one, zip(T.spectrum, T.set)):
            if isinstance(r, str):
                no[n] = r
            else:
                rows += r
    Q = pd.DataFrame(rows)
    Q[[c for c in KEEP if c in Q]].to_csv(PC / "rest" / "groups.csv", index=False, float_format="%.7g")
    print(Q.spectrum.nunique(), "lists;", len(Q), "groups; without:", no)


def rows():
    """All groups of all lists"""
    A = pd.read_csv(CT / "arrays.csv.gz")
    B = pd.read_csv(CT / "results" / "unused.csv")
    C = pd.read_csv(PC / "rest" / "groups.csv")
    B["set"] = "unopened"
    return pd.concat([q[[c for c in KEEP if c in q]] for q in (A, B, C)], ignore_index=True)


def lines_one(name):
    """Calculated lines of the groups of a list, as many of the strongest per group as the list has"""
    f = CACHE / f"hf_{name}.npz"
    if f.exists():
        return name, 0
    from model import TH, ion, predict, select
    t = time.time()
    p = TH / f"{name}.npz"
    if p.exists():
        d = dict(np.load(p))
    else:
        T = lines_one.rows
        T = T[T.spectrum == name]
        n = pd.Series(T.lines.to_numpy(int), index=[tuple(conf(c) for c in a.split(">")) for a in T.array])
        d = predict(*ion(name), n, cover=1.)
    i = select(d)
    np.savez_compressed(f, x=d["x"][i], group=np.array([str(d["arrays"][a]) for a in d["array"][i]]))
    return name, time.time() - t


def all_lines(workers):
    T = lines_one.rows = rows()
    J = T.groupby("spectrum").lines.sum().sort_values().index.tolist()
    with ProcessPoolExecutor(workers) as ex:
        for i, (n, t) in enumerate(ex.map(lines_one, J)):
            if i % 50 == 0 or t > 60:
                print(i, n, round(t), flush=True)


def main():
    T = rows()
    T["HF neighbour"], c = corrected(T)
    T["neighbour"] = np.isfinite(c)
    T["ln HF"] = np.log(T["HF lines"] * CM)
    T.drop(columns=["HF lines"]).to_csv(PC / "groups.csv.gz", index=False, float_format="%.7g", compression=dict(method="gzip", mtime=0))
    print(len(T), "groups of", T.spectrum.nunique(), "lists; with a neighbour", int(T.neighbour.sum()))
    k = np.array([charge_class(q) for q in T.charge])
    ok = (T.found >= 2).to_numpy() & np.isfinite(T.ln_measured).to_numpy() & np.isfinite(T["ln HF"]).to_numpy()
    for q in range(len(CLASSES)):
        m = ok & (k == q)
        e = lambda c, m=m: np.median(np.abs(T.ln_measured[m] - T[c][m]))
        n = m & T.neighbour.to_numpy()
        print(f"charge {CLASSES[q]}+: {m.sum()} groups, median error of ln E: HF {e('ln HF'):.4f}, corrected {e('HF neighbour'):.4f}; with neighbour ({n.sum()}) {e('ln HF', n):.4f} -> {e('HF neighbour', n):.4f}")


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[:1] == ["rest"]:
        rest()
    elif a[:1] == ["lines"]:
        all_lines(int(a[1]) if len(a) > 1 else 3)
    else:
        main()
