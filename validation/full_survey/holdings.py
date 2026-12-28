"""NIST ASD holdings (line counts only, no spectra): python holdings.py. Writes holdings.csv and holdings_meta.json."""
import html
import json
import re
import subprocess
import time
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

FS = Path(__file__).resolve().parent
EL = ("H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd "
      "Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og").split()
URL = "https://physics.nist.gov/cgi-bin/ASD/"


def get(q):
    for t in range(4):
        r = subprocess.run(["curl", "-s", "-m", "60", URL + q], capture_output=True)
        if r.returncode == 0 and len(r.stdout) > 500:
            return r.stdout.decode("utf-8", "replace")
        time.sleep(3 * (t + 1))
    raise RuntimeError(q)


def roman(s):
    v = dict(I=1, V=5, X=10, L=50, C=100)
    n = [v[c] for c in s]
    return sum(-a if a < b else a for a, b in zip(n, n[1:] + [0]))


def parse(page):
    t = html.unescape(re.sub(r"<[^>]*>", " ", page)).replace("\xa0", " ")
    return [(a, r, int(x), int(y), int(z)) for a, r, x, y, z in re.findall(r"((?:\d+)?[A-Z][a-z]?)\s+([IVXLC]+)\s+(\d+)\s+(\d+)\s+(\d+)", re.sub(r"\s+", " ", t))]


def main():
    head = re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]*>", " ", get("lines_pt.pl"))))
    total, tp = (int(re.search(p + r"\s*(\d+)", head)[1]) for p in ("total number of lines:", "with transition probabilities:"))
    rows, raw = [], {}
    for z, e in enumerate(EL, 1):
        page = get(f"lines_hold.pl?el={e}")
        raw[e] = len(page)
        rows += [dict(Z=z, element=e, label=a, stage=roman(r), spectrum=f"{a} {r}", lines=x, with_transition_probability=y, with_levels=w) for a, r, x, y, w in parse(page)]
        time.sleep(.25)
    H = pd.DataFrame(rows).drop_duplicates()
    H.sort_values(["lines", "Z", "stage"], ascending=[False, True, True]).to_csv(FS / "holdings.csv", index=False)
    m = dict(retrieved=datetime.now(timezone.utc).isoformat(timespec="seconds"), source=URL + "lines_hold.pl", headline_lines=total, headline_with_transition_probability=tp, summed_lines=int(H.lines.sum()), summed_with_transition_probability=int(H.with_transition_probability.sum()),
             elements=len(EL), elements_with_lines=int(H[H.lines > 0].element.nunique()), spectra=len(H), spectra_with_lines=int((H.lines > 0).sum()), at_least_200=int((H.lines >= 200).sum()), at_least_1000=int((H.lines >= 1000).sum()),
             isotope_rows=H[H.label != H.element][["spectrum", "lines"]].values.tolist())
    (FS / "holdings_meta.json").write_text(json.dumps(m, indent=1) + "\n")
    print(json.dumps(m)[:3000])


if __name__ == "__main__":
    main()
