"""Why do jumps with f electrons carry so much of the wave? python hp_widths.py. Writes compare/widths.json. Not part of the protocol.

For every kind of jump: the width of the transition arrays in ln(wavenumber), and how far their lines add up in step at the frozen k
(1 = all in step, 0 = they cancel). A wave of frequency k needs arrays narrower than about 1/k. arrays_in_step: how far the arrays of one kind
add up with one another.
"""
from hp_compare import *  # noqa: F403

NAMES = "spdfghik"


def main():
    out = {}
    for n in TARGETS:
        t = Target(n)
        L, l = t.lines, np.log(t.x)
        ci, ck = L["conf_i"].fillna(""), L["conf_k"].fillna("")
        J = [jump(a, b) for a, b in zip(ci, ck)]
        kind = np.array(["other" if j is None else "-".join(sorted((NAMES[j[0][1]], NAMES[j[1][1]]), key=NAMES.index)) for j in J])
        arr = np.array([f"{bare(a)}>{bare(b)}" for a, b in zip(ci, ck)])
        g = pd.Series(l).groupby(arr)
        width = g.transform("std").fillna(0).to_numpy()
        step = g.transform(lambda v: abs(np.exp(1j * t.k * v).mean())).to_numpy()
        z = {q: pd.Series(np.exp(1j * t.k * l[kind == q])).groupby(arr[kind == q]).sum() for q in set(kind)}
        out[n] = dict(one_over_k=1 / t.k, jumps={q: dict(lines=int((kind == q).sum()), median_width=float(np.median(width[kind == q])), in_step=float(step[kind == q].mean()), arrays_in_step=float(abs(z[q].sum()) / np.abs(z[q]).sum()), median_wavenumber=float(np.median(t.x[kind == q]))) for q in ("s-p", "p-d", "d-f", "f-g", "other") if (kind == q).sum() >= 20})
        print(n, round(1 / t.k, 3), {q: (v["lines"], round(v["median_width"], 3), round(v["in_step"], 2)) for q, v in out[n]["jumps"].items()})
    write("widths", out)


if __name__ == "__main__":
    main()
