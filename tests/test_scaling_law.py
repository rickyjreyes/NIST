"""Regression tests for validation/scaling_law."""
import hashlib
import json
import re
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

SL = Path(__file__).resolve().parents[1] / "validation" / "scaling_law"
sys.path.insert(0, str(SL))
J = lambda f: json.loads((SL / f).read_text())  # noqa: E731
needs_compiler = pytest.mark.skipif(shutil.which("g++") is None, reason="g++ not available")


def test_hartree_fock_limits():
    """Published non-relativistic Hartree-Fock limits, hartree."""
    from terms import solve_all
    for Z, c, E in ((2, "1s2", -2.861679996), (4, "1s2.2s2", -14.573023168), (10, "1s2.2s2.2p6", -128.547098109), (18, "1s2.2s2.2p6.3s2.3p6", -526.817512803)):
        assert solve_all(Z, [c], rel=False)[c].E == pytest.approx(E, rel=2e-7)


@needs_compiler
def test_terms_and_line_strengths():
    from terms import CM, Parity, solve_all, spectrum
    c = "1s2.2s2.2p2"
    atoms = solve_all(6, [c])
    P = Parity(atoms, [c], [(2, 1)], scale=1.0, zeta_scale=0.0)
    v, n = np.unique(P.E.round(9), return_counts=True)
    assert len(v) == 3 and (v[2] - v[1]) / (v[1] - v[0]) == pytest.approx(1.5, abs=1e-6)  # p2: 3P, 1D, 1S after Slater
    P = Parity(atoms, [c], [(2, 1)])  # with spin-orbit coupling every level has a definite J
    assert P.asymmetry < 1e-12 and P.J_error < 1e-6 and sorted(P.J) == [0, 0, 1, 2, 2]
    A, B, L = spectrum(1, ["1s1"], ["2p1"], zeta_scale=0.0, atoms=solve_all(1, ["1s1", "2p1"], rel=False))
    assert L["S"].sum() == pytest.approx(2 * (2 ** 15 / 3 ** 9), rel=1e-5) and L["x"].mean() == pytest.approx(.375 * CM, rel=1e-6)


@needs_compiler
def test_scaling_theorem():
    """All energies times g: k and amplitude stay, the phase turns by k ln g."""
    from model import FS  # noqa: F401  (sets the paths)
    import fs_engine as F
    from fs_data import lines
    x = lines("Pt_VII")[0]["wavenumber_cm"].to_numpy()
    a, b = F.Spectrum("a", x), F.Spectrum("b", 3.7 * x)
    turn = (b.phi - a.phi - a.k * np.log(3.7) + np.pi) % (2 * np.pi) - np.pi
    other = (b.phi - a.phi + a.k * np.log(3.7) + np.pi) % (2 * np.pi) - np.pi
    assert b.k == a.k and b.A == pytest.approx(a.A, rel=.02) and min(abs(turn), abs(other)) < .1


@needs_compiler
def test_platinum_is_the_second_order_of_two_arrays():
    from platinum import PT, shape
    s = J("platinum/shape.json")
    for n in PT:
        m = s[n]["measured"]
        assert m["order"] == 2 and abs(m["off_maximum"]) < .05 and abs(np.log(m["k_rule"] / s[n]["k_two_arrays"])) < .02
    gaps = [s[n]["measured"]["distance"] for n in PT]
    assert gaps == sorted(gaps) and callable(shape)


def test_database_holds_all_spectra():
    D, R = pd.read_csv(SL / "atomic_scaling_database.csv"), pd.read_csv(SL.parent / "full_survey" / "ranking.csv")
    assert len(D) == 255 == D.spectrum.nunique() and (D.lines >= 200).sum() == 242
    q = D.set_index("spectrum").loc[R.spectrum]
    assert np.allclose(q.k, R.k, rtol=1e-4) and np.allclose(q.recurrence_ratio, np.exp(2 * np.pi / q.k), rtol=1e-4)
    for c in ("p_poisson", "p_cox", "p_cox_holm", "p_holdout"):
        assert c in D and (D[c].dropna().between(0, 1)).all()
    text = (SL / "DATABASE.md").read_text()
    assert set(re.findall(r"^\| `(\w+)`", text, re.M)) == set(D.columns)


def test_law_ranking():
    C = pd.read_csv(SL / "candidates.csv").set_index("law")
    assert C.total_element["lines, Hartree-Fock, counts per array"] > 5 * C.null_max.max()
    assert (C.total_element[C.kind == "WCT"] <= C.null_max[C.kind == "WCT"]).all()
    assert (C.draws.drop("power law in Z, charge, effective charge, radius") >= 300).all()


def test_neighbour_predictions_never_use_the_spectrum_itself():
    from model import ion
    n = 0
    for f in (SL / "transfer").glob("*.npz"):
        s = str(np.load(f)["source"])
        if s != "rule":
            a, b = ion(f.stem), ion(s)
            assert s != f.stem and a[1] == b[1] and 0 < abs(a[0] - b[0]) <= 3
            n += 1
    assert n > 250


def test_frozen_predictions():
    from prospective import strict
    from transfer import unseen
    A = J("predictions/tier_a.json")
    sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
    assert sha(SL / "predictions" / "tier_a.json") == TIER_A and sha(SL / "predictions" / "curves_a.npz") == A["curves_sha256"]
    for f, h in A["code_sha256"].items():
        assert sha(SL / f) == h or f == "prospective.py", f
    U = unseen()
    assert len(U) == 335 and len(A["predictions"]) == 118 and sum(p["strict"] for p in A["predictions"].values()) == 103 and "Fe_II" not in U
    assert not strict("Nb_II") and not strict("Cr_V") and strict("Ga_V")
    assert "Fe_II" not in J("prospective/manifest.json")


TIER_A = "f6c31665ed8bb66156c5ffc8632b047f8fef63dea51bfc1ea947b70b7923fefe"
