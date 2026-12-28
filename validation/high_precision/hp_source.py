"""Post hoc: is a note carried by one source of lines only? python hp_source.py. Writes compare/source.json.

Dominant reference against the other references, inside the central 95% range of the others. Amplitude at the frozen k is compared
with 2,000 random splits of the lines of that window (labels shuffled within 20 bands of equal line count, so coverage is kept).
"""
from hp_compare import *  # noqa: F403


def note(t, x, e):
    """Complex amplitude at the frozen k of the lines x, histogrammed on edges e."""
    y = np.histogram(np.log(x), e)[0].astype(float)
    c, s, *_ = fit(y, etv.baseline_of(y), (e[1:] + e[:-1]) / 2, t.k)
    return complex(c[0], -s[0])


def one(name):
    t = Target(name)
    ref = t.lines["line_ref"].fillna("").astype(str).str.split(",").str[0].to_numpy()
    top = pd.Series(ref[ref != ""]).value_counts().index[0]
    d = ref == top
    lo, hi = np.quantile(t.x[~d], [.025, .975])
    w = (t.x >= lo) & (t.x <= hi)
    x, d = t.x[w], d[w]
    if min(d.sum(), (~d).sum()) < 150:
        return dict(species=name, note="fewer than 150 lines in one part")
    e = np.linspace(np.log(lo), np.log(hi), max(40, int(round(160 * np.log(hi / lo) / (t.r.edges[-1] - t.r.edges[0])))) + 1)
    a, b = note(t, x[d], e), note(t, x[~d], e)
    band = (pd.Series(x).rank(method="first").to_numpy() - 1) * 20 // len(x)
    g, z = stream("completeness", name, 5), []
    for _ in range(2000):
        q = d.copy()
        for v in range(20):
            i = np.flatnonzero(band == v)
            q[i] = g.permutation(q[i])
        z.append(abs(note(t, x[q], e) - note(t, x[~q], e)))
    deg = lambda v: float(np.degrees(np.angle(v)))
    return dict(species=name, reference=top, window=[float(lo), float(hi)], lines_dominant=int(d.sum()), lines_other=int((~d).sum()), amplitude_dominant=abs(a), amplitude_other=abs(b), phase_difference_deg=deg(a / b),
                difference=abs(a - b), random_median=float(np.median(z)), p=p_of(int((np.array(z) >= abs(a - b)).sum()), len(z)))


if __name__ == "__main__":
    r = pmap(one, TARGETS)
    write("source", r)
    for v in r:
        print({k: (round(q, 3) if isinstance(q, float) else q) for k, q in v.items()})
