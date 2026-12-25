"""Clumped-line null for every scanned list: python pc_null.py [workers]. Writes null.csv: strength s and range L of the log-Gaussian Cox process.

The 254 lists of the survey keep the settings frozen there (full_survey/results). All other lists go through the same tuning, unchanged
(fs_engine.Spectrum.tune): the settings that reproduce the clumping of the list with its own highest peak left out."""
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

from pc_lists import FS, PC, lines, np, pd, table

DIR = PC / "null"


def one(job):
    name, group = job
    f = DIR / f"{name}.json"
    if f.exists():
        return name
    if group == "survey":
        q = dict(cox=json.loads((FS / "results" / f"{name}.json").read_text())["cox"], frozen=True)
    else:
        import fs_engine as F
        t = time.time()
        S = F.Spectrum(name, lines(name, group)[0].wavenumber_cm.to_numpy(float))
        S.tune()
        q = dict(cox=S.cox, frozen=False, k=S.k, seconds=round(time.time() - t, 1))
    f.write_text(json.dumps(q) + "\n")
    return name


def main(workers=3):
    DIR.mkdir(exist_ok=True)
    T = table()
    T = T[T.scanned].sort_values("range")
    with ProcessPoolExecutor(workers) as ex:
        J = [ex.submit(one, j) for j in zip(T.spectrum, T.set)]
        for i, f in enumerate(as_completed(J)):
            if i % 50 == 0:
                print(i, f.result(), time.strftime("%H:%M"), flush=True)
    R = [dict(spectrum=n, **{k: v for k, v in zip(("s", "L"), q["cox"])}, frozen=q["frozen"]) for n in T.spectrum for q in [json.loads((DIR / f"{n}.json").read_text())]]
    pd.DataFrame(R).sort_values("spectrum").to_csv(PC / "null.csv", index=False)
    print("done", len(R))


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 3)
