"""Relations between scales: derived properties, frozen files, order of the prospective test, stored results."""
import hashlib
import json
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
SR = ROOT / "validation" / "scale_relations"
sys.path.insert(0, str(SR)) if str(SR) not in sys.path else None
J = lambda n: json.loads((SR / "results" / f"{n}.json").read_text())


def test_single_pair_reduces_to_scale_winding_relation():
    from sr_atoms import scale
    m, t = np.array([0., .5]), np.array([3., 3.8])
    assert scale(np.array([1., 7.]), m, t) == pytest.approx(.5 / .8)  # k_j / k_i = ln q_i / ln q_j


def test_common_factor_changes_nothing():
    import sr_molecules as M
    c = np.array([2000., 15., 2., .02, 1e-6])
    k, a = M.scan(M.levels(*c))
    K, b = M.scan(M.levels(*(c * 37.)))
    assert k == K and np.allclose(a, b, atol=2e-3, equal_nan=True)
    assert M.scan(M.levels(*(c * [2, 2, 1, 1, 1])))[0] != k


MASS = {"H": 1.00782503207, "D": 2.01410177812, "Cl": 35.}.__getitem__  # the study takes them from pyscf, which these tests do not need


def test_isotope_rule_is_the_mass_scaling_of_the_levels(monkeypatch):
    import sr_molecules as M
    import sr_potential
    monkeypatch.setattr(sr_potential, "mass", MASS)
    from sr_potential import reduced
    c, r = np.array([3000., 50., 10., .3, 5e-4]), np.sqrt(reduced("Cl", "H") / reduced("Cl", "D"))
    d = M.isotope(c, ("Cl", "H"), ("Cl", "D"))
    v, j = .7, 6.
    e = lambda c, v, j: c[0] * v - c[1] * v * v + c[2] * j - c[3] * v * j - c[4] * j * j
    assert e(d, v, j) == pytest.approx(e(c, r * v, r * r * j))


def test_first_order_shift_of_a_peak():
    from sr_peak import linear
    l, q = np.repeat([0., .9, 1.5], [30, 40, 20]), np.repeat([0, 1, 2], [30, 40, 20])
    P = lambda l, k: np.abs(np.exp(1j * np.multiply.outer(k, l)).sum(-1)) ** 2
    K = np.linspace(20, 22, 20001)
    k = K[P(l, K).argmax()]
    d = np.array([0., .001, -.001])
    assert linear(l, q, d, k) == pytest.approx(K[P(l + d[q], K).argmax()] - k, abs=2e-3)


def test_radial_equation_on_a_morse_potential(monkeypatch):
    import sr_potential
    monkeypatch.setattr(sr_potential, "mass", MASS)
    from sr_potential import FINE, constants, reduced, solve, CM, BOHR, ME
    De, a, R0, mu = .17, 1.0, 2.4, reduced("Cl", "H")
    R = R0 * FINE
    L = solve(R * BOHR, De * (1 - np.exp(-a * (R - R0))) ** 2, mu)
    w = a * np.sqrt(2 * De / (mu * ME)) * CM
    assert L[1, 0] - L[0, 0] == pytest.approx(w - 2 * w ** 2 / (4 * De * CM), rel=.01)
    assert constants(L)[2] == pytest.approx(CM / (2 * mu * ME * R0 ** 2), rel=.01)


def test_frozen_files_are_unchanged():
    rule = json.loads((SR / "rule.json").read_text())
    for f, h in rule["sha256"].items():
        assert hashlib.sha256((SR / f).read_bytes()).hexdigest() == h, f


def test_predictions_were_committed_before_the_constants():
    if subprocess.run(["git", "rev-parse", "--is-shallow-repository"], cwd=ROOT, capture_output=True, text=True).stdout.strip() != "false":
        pytest.skip("needs the full history")
    first = lambda f: int(subprocess.run(["git", "log", "--diff-filter=A", "--format=%ct", "--", str(SR / f)], cwd=ROOT, capture_output=True, text=True).stdout.split()[-1])
    assert first("PROTOCOL.md") <= first("predictions.npz") < first("constants.csv") <= first("molecules.csv")
    assert json.loads((SR / "rule.json").read_text())["frozen"] < json.loads((SR / "manifest.json").read_text())["finished"]


def test_development_molecules_are_not_evaluated():
    D = pd.read_csv(SR / "molecules.csv", keep_default_na=False)
    assert not {("C", "O"), ("Cl", "H"), ("Cl", "D")} & set(zip(D.a, D.b))


def test_stored_results_follow_from_the_tables():
    D, o = pd.read_csv(SR / "molecules.csv", keep_default_na=False), J("molecules")
    e = o["endpoints"]
    assert len(D) == o["molecules"]
    hit = lambda c: (np.abs(np.log(D[c].astype(float) / D.k.astype(float))) < np.log(1.03) + 1e-3).mean()
    assert hit("k_direct") == pytest.approx(e["M4 direct k within 3%"]["value"], abs=.02)
    assert D.match_one.astype(float).mean() == pytest.approx(e["M5 one number, curve"]["value"], abs=1e-3)
    P, a = pd.read_csv(SR / "pairs.csv"), J("atoms")
    P = P[(P.s_calculated > 0) & (P.s_measured > 0)]
    assert len(P) == a["pairs"]
    assert np.corrcoef(np.log(P.s_calculated), np.log(P.s_curve))[0, 1] == pytest.approx(a["calculated"]["correlation"], abs=1e-3)
    assert (P.match_transport - P.match_copy).mean() == pytest.approx(a["endpoints"]["A3 transported curve against unchanged curve"]["value"], abs=1e-3)


def test_constants_are_sane_and_flagged():
    C = pd.read_csv(SR / "constants.csv", keep_default_na=False)
    k = 4 * C.B ** 3 / C.omega ** 2
    assert ((C.D / k).between(.5, 2)).all() and len(C) == J("molecules")["molecules"]


def test_reader_keeps_small_digits_and_powers_of_ten():
    from sr_read import number
    assert number(" 15.<sub>3</sub>E-5")[0] == pytest.approx(15.3e-5)
    assert number(' (0.223E-<sub>6</sub>) <a href="#Dia5">5</a>') == (pytest.approx(.223e-6), True)
    assert np.isnan(number("&nbsp;")[0])


def test_equal_ratio_means_equal_curve():
    D, z = pd.read_csv(SR / "molecules.csv", keep_default_na=False), np.load(SR / "molecules.npz")
    key, c = list(z["molecule"]), z["curves"].astype(float)
    a, b = key.index("C-C"), key.index("Na-Na")
    w, r = D.omega.astype(float), D.ratio.astype(float)
    ok = np.isfinite(c[a]) & np.isfinite(c[b])
    assert w[a] / w[b] > 11 and abs(np.log(r[a] / r[b])) < .02 and np.corrcoef(c[a][ok], c[b][ok])[0, 1] > .95


def test_curves_repeat_from_the_constants():
    import sr_molecules as M
    D, z = pd.read_csv(SR / "molecules.csv", keep_default_na=False), np.load(SR / "molecules.npz")
    for i in (0, len(D) // 2, len(D) - 1):
        k, c = M.scan(M.levels(*D.loc[i, M.C5].astype(float)))
        assert k == pytest.approx(float(D.k[i]), rel=1e-3) and np.allclose(c, z["curves"][i], atol=5e-3, equal_nan=True)


def test_texts_follow_the_research_scope():
    for f in sorted(SR.glob("*.md")):
        t = f.read_text()
        for q in re.findall(r"\]\(([^)#]+)\)", t):
            assert q.startswith("http") or (f.parent / q).exists(), (f.name, q)
        if f.name != "DERIVATION.md":
            assert "RESEARCH_SCOPE.md" in t, f.name
