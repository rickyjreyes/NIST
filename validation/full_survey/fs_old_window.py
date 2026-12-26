"""The headline spectra of the earlier studies in their own window (5,000 to 50,000 per cm), with the corrected Cox tuning: python fs_old_window.py

Writes checks/old_window.json. Earlier p-values are read from the files of those studies.
"""
import sys

import fs_run as R
from fs_run import *  # noqa: F403

NAMES = ("Fe_II", "Co_I", "Cu_II", "Ag_II", "Co_II", "Ti_I")


def job(name):
    S = Spectrum(name, lines(name, "old")[0]["wavenumber_cm"])
    S.tune()
    q = dict(trials=0, scan=0, own=0, star=0, invalid=0)
    simulate(S, "cox", 2000, q)
    if q["scan"] < 200:
        simulate(S, "cox", 20000, q)
    return dict(spectrum=name, lines=S.N, k=S.k, stable=stable(S.kb), cox=S.cox, adequacy=adequacy(S, "cox"), trials=q["trials"], exceed=q["scan"], p=(q["scan"] + 1) / (q["trials"] + 1), p_cautious=S.p_averaged)


if __name__ == "__main__":
    lib()  # noqa: F405
    (FS / "checks").mkdir(exist_ok=True)
    with ProcessPoolExecutor(3) as ex:
        r = list(ex.map(job, sys.argv[1:] or NAMES))
    (FS / "checks" / "old_window.json").write_text(json.dumps(r, indent=1) + "\n")
    for v in r:
        print(v)
