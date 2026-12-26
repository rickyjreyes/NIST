"""Corrected reader of the constants: python sr_read.py -> constants.csv. Written after the pages were downloaded and before any k was calculated from them.

The frozen reader (sr_molecules.read) drops digits in small print. They belong to the number, and in KH, RbF and PbO the power of ten was lost with them.
For CaH, CsH and GeF the page itself gives D without its power of ten. A D more than 100 times 4 B^3 / omega^2 counts as not given, and the frozen rule for a missing D applies."""
import html
import re

import sr_molecules as M
from sr_atoms import SR, np, pd


def number(c):
    c = re.sub(r"<a .*?</a>", "", c, flags=re.S)
    c = html.unescape(re.sub(r"<.*?>", "", c)).replace("\xa0", " ").replace("−", "-").strip()
    m = re.match(r"^[\[(]*\s*([-+]?(?:\d+\.?\d*|\.\d+)(?:E[-+]?\d+)?)", c)
    return (float(m[1]), "[" in c or "(" in c) if m else (np.nan, False)


if __name__ == "__main__":
    M.number = number
    M.read()
    C = pd.read_csv(SR / "constants.csv", keep_default_na=False)
    k = 4 * C.B ** 3 / C.omega ** 2
    bad = C.D > 100 * k
    C.loc[bad, "D"] = k[bad]
    C["D_not_given"] = np.isclose(C.D, k, rtol=1e-9, atol=0)
    C.to_csv(SR / "constants.csv", index=False)
    print("D without its power of ten:", (C.a + C.b)[bad].tolist())
