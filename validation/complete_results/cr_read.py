"""Measured constants of the frozen molecules: python cr_read.py -> constants.csv. First the WebBook, then the CCCBDB (B2 of the protocol). No k is calculated here.

Written after the pages were downloaded and before cr_blind.py evaluate. A missing D, or one more than 100 times too large, becomes 4 B^3 / omega^2; a missing omega x becomes 0 (B8)."""
import re

import cr_blind as B
import sr_molecules as M
from cr_blind import CR, SR, np, pd
from sr_read import number

M.number = number
C5 = ["omega", "omega_x", "B", "alpha", "D"]


def table():
    """neutral two-atom rows of the CCCBDB: {(a, b): values}; a repeated molecule keeps its first complete row"""
    s = (B.RAW / "expdiatomicsx.html").read_text(encoding="utf-8", errors="replace")
    out, again = {}, []
    for r in re.findall(r"<tr>(.*?)</tr>", s, re.S):
        q = re.findall(r"<td[^>]*>(.*?)</td>", r, re.S)
        if len(q) != 9 or "<sup>" in q[0]:
            continue
        f = re.sub(r"<sub>2</sub>", "2", q[0]).strip()
        m = re.fullmatch(r"([A-Z][a-z]?)2", f) or re.fullmatch(r"([A-Z][a-z]?)([A-Z][a-z]?)", f)
        if m:
            key = tuple(sorted((m[1], m[1] if f.endswith("2") else m[2])))
            v = np.array([number(q[i])[0] for i in (2, 3, 5, 7, 6)])
            again += [f] if key in out else []
            if np.isfinite(v[[0, 2, 3]]).all():
                out.setdefault(key, (v, q[8].strip()))
    return out, again


def main():
    T = pd.read_csv(CR / "predictions.csv", keep_default_na=False)
    X, again = table()
    rows, none = [], []
    for s, a, b in zip(T.set, T.a, T.b):
        v, source, note = None, "WebBook", ""
        f = (B.RAW if s == "new" else SR / "raw") / f"{a}-{b}.html"
        if s == "new":
            c = M.constants(f.read_text(encoding="utf-8", errors="replace"), a, b)
            v, note = (c[0], "uncertain: " + " ".join(n for n, u in zip(C5, c[1]) if u) if any(c[1]) else "") if c else (None, "")
        if v is None and (q := X.get(tuple(sorted((a, b))))):
            (v, ref), source = q, "CCCBDB"
            note = "reference: " + ref
        if v is None:
            none.append(f"{a}-{b}")
            continue
        w, wx, B0, al, D = v
        k = 4 * B0 ** 3 / w ** 2
        fill = [n for n, t in (("omega_x", not np.isfinite(wx)), ("D", not np.isfinite(D) or D > 100 * k)) if t]
        rows.append(dict(a=a, b=b, omega=w, omega_x=0. if "omega_x" in fill else wx, B=B0, alpha=al, D=k if "D" in fill else D, source=source, set=s, filled=" ".join(fill), note=note))
    pd.DataFrame(rows).to_csv(CR / "constants.csv", index=False)
    print(len(rows), "read;", len(none), "without constants:", " ".join(none), "\nseveral rows in the CCCBDB:", again)


if __name__ == "__main__":
    main()
