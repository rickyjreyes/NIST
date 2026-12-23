"""Freeze the note of every spectrum scanned before, from published results only: python fs_freeze.py. Writes predictions/own_notes.json."""
from fs_engine import *  # noqa: F403

if __name__ == "__main__":
    lib()  # noqa: F405
    o = {}
    for n in names():  # noqa: F405
        if n == "Fe_II":
            continue  # its prediction for the reserved lines is frozen elsewhere and stays untouched
        t = Target(n)  # noqa: F405
        c, s, *_ = fit(t.r.y, t.r.baseline, t.r.ell, t.k)
        o[n] = dict(k=t.k, A=float(np.hypot(c, s)[0]), phi=float(phi_of(c, s)[0]), lines=len(t.x))
    (FS / "predictions" / "own_notes.json").write_text(json.dumps(o, indent=1) + "\n")
    print(len(o))
