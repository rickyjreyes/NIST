"""Potentials of the second set of molecules, with the frozen functions of ../scale_relations/sr_potential.py.
python cr_potential.py [workers]   -> cache/pes_<AB>.json, theory.csv
python cr_potential.py table       -> theory.csv from the cache
Input: nuclear charges, masses, the grid of distances. No spectroscopic number."""
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

CR = Path(__file__).resolve().parent
sys.path.insert(0, str(CR.parent / "scale_relations"))
import sr_potential as P

P.CACHE = CR / "cache"
P.SR = CR
E = P.ELEMENTS
LIGHT = "B C N Al Si P S Ge As Sb".split()


def molecules():
    """Every pair once; nothing that the first set holds (hydrides, oxides, fluorides, light equal atoms), no HCl"""
    out = []
    for b in ("Cl", "S", "Br", "I"):
        out += [(a, b) for a in E if a not in ("H", "O", "F", b) and (b, a) not in out]
    out += [(a, "N") for a in LIGHT if a not in ("N", "S")] + [("S", "N")] * (("N", "S") not in out) + [(a, "C") for a in LIGHT if a not in ("C", "N", "S")]
    out += [(a, a) for a in "K Ca Cu Zn Ga Ge As Se Br Rb Sr Ag Cd In Sn Sb Te I Cs Au Hg Tl Pb Bi".split()]
    return list(dict.fromkeys(out))


P.molecules = molecules


def one(a, b):
    try:
        P.curve(a, b)
    except Exception as x:
        (P.CACHE / f"pes_{a}{b}.json").write_text('{"error": %r}' % repr(x)[:80].replace('"', "'").replace("'", " "))


if __name__ == "__main__":
    M = molecules()
    if sys.argv[1:] != ["table"]:
        P.CACHE.mkdir(exist_ok=True)
        with ProcessPoolExecutor(int(sys.argv[1]) if len(sys.argv) > 1 else 3) as ex:
            f = {ex.submit(one, *m): m for m in M}
            for i, q in enumerate(as_completed(f)):
                print(i + 1, "of", len(M), f[q], flush=True)
    print(len(P.table()), "of", len(M), "molecules")
