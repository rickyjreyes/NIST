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


def test_evaluation_of_the_frozen_predictions():
    """The single evaluation of 335 new lists. The failed endpoint A3 stays on record."""
    P = J("prospective.json")
    assert P["code_changed_after_freeze"] == [] and P["lists"] == dict(P["lists"], downloaded=335, scanned=331, never_held_scanned=236)
    a, b = P["tier_a"], P["tier_b"]
    assert (a["tested"], b["tested"]) == (102, 164)
    assert a["match"]["mean"] == pytest.approx(.2014, abs=1e-3) and b["match"]["mean"] == pytest.approx(.5752, abs=1e-3)
    assert a["match"]["p"] < 1e-4 and b["match"]["p"] < 1e-4
    assert a["best_k"]["gain"] < -1000 and a["best_k"]["p"] > .05  # A3 failed
    assert b["best_k"]["gain"] > 100 and b["best_k"]["p"] < .001
    Q = pd.read_csv(SL / "prospective.csv").set_index("spectrum")
    B = Q[Q.strict & Q.tier_b_match.notna()]
    assert len(B) == 164 and B.tier_b_match.mean() == pytest.approx(b["match"]["mean"], abs=1e-3)
    assert (np.abs(np.log(B.tier_b_k / B.k)) < np.log(1.03)).mean() == pytest.approx(b["best_k"]["within_3pct"]["share"], abs=.01)


def test_what_came_after_the_evaluation():
    m = J("posthoc/measured.json")["tier_b"]["measured lines only"]
    assert m["match"]["spectra"] == 97 and m["match"]["mean"] == pytest.approx(.436, abs=1e-3) and m["match"]["p"] < 1e-4
    n, o = J("posthoc/numerics.json"), J("posthoc/order.json")
    assert n["new"]["same_best_k"] == n["new"]["lists"] == 331 and n["survey"]["same_best_k"] == n["survey"]["lists"] == 241
    assert abs(o["shuffled_rows"]["mean"] - o["frozen"]["mean"]) < .01  # the order of the rows gives nothing away
    L = pd.read_csv(SL / "posthoc" / "laws.csv").set_index("law")
    assert len(L) == 21 and set(L.kind[L.supported]) == {"atomic structure"} and not L.supported[L.kind == "WCT"].any()
    h = J("posthoc/hydrogenic.json")["light"]
    assert h["energies_grow_by"] > 50 and h["match_lowest"] > .96
    assert all(abs(v) < .2 for k, q in h.items() if k.startswith("phase_at") for v in q.values())


def test_second_implementation_finds_the_same_match():
    import independent_check as I
    v = I.compare("b", limit=40, exchanges=500)
    assert v["lists"] == 40 and v["own"] > v["largest_exchanged"] + .2 and abs(v["own"] - v["own_in_report"]) < .05
    v = J("posthoc/independent.json")
    assert v["tier_b"]["lists"] == 164 and round(v["tier_b"]["own"], 2) == .56 and round(v["tier_b"]["exchanged"], 2) == .09


def test_open_predictions_are_unchanged():
    sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
    O, T = J("predictions/open.json"), pd.read_csv(SL / "predictions" / "open.csv")
    assert sha(SL / "predictions" / "open.csv") == O["table_sha256"] == OPEN and sha(SL / "predictions" / "curves_open.npz") == O["curves_sha256"]
    assert sha(SL / "predictions" / "curves_b.npz") == CURVES_B and sha(SL / "prospective" / "manifest.json") == MANIFEST
    assert len(T) == O["ions"] == 108 and (T.lines_in_database == 0).sum() == 101 and (T.lines_in_database < 60).all()
    for d, v in J("dshell_formula.json").items():
        if d != "against the lists":
            assert v["rms_error_ln_ratio"] < .01


def test_ordinary_theory_reaches_the_peaks():
    H = pd.read_csv(SL / "ordinary.csv").set_index("spectrum").p_height
    assert len(H.dropna()) == 198 and H["Pt_VIII"] > .9 and H["Fe_II"] > .9
    assert "Zr_I" not in H.dropna() and "Nb_I" not in H.dropna()


TIER_A = "f6c31665ed8bb66156c5ffc8632b047f8fef63dea51bfc1ea947b70b7923fefe"
CURVES_B = "c6b4bb7682f3d84ee01cd2daa9d53d167377633c7e34d80244348dfe6d62f3ec"
MANIFEST = "b8bc7d6138818d0e46e3ad05622428dec75a0134e9563dea49ca5f39113e3955"
OPEN = "f21ecf4d87ca4e88f63f46f30a251ca78454831213d7a4a681270737859b561e"
