"""Regression tests for validation/physical_closure."""
import hashlib
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

PC = Path(__file__).resolve().parents[1] / "validation" / "physical_closure"
sys.path.insert(0, str(PC))
J = lambda f: json.loads((PC / f).read_text())  # noqa: E731
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()  # noqa: E731
needs_compiler = pytest.mark.skipif(shutil.which("g++") is None, reason="g++ not available")


# ----------------------------------------------------------------------- theory
def test_two_groups_are_the_relation_of_the_manuscript():
    """k = 2 pi n / |beta ln(l2 / l1)| with E ~ l^(1/2), independent of the energy scale; only the product with beta matters"""
    from pc_groups import pair_rule
    m, s, w = np.log([20000., 45000.]), np.array([.03, .04]), np.array([80., 60.])
    k, n, d, a, b, _ = pair_rule(m, s, w, 1.5)
    lam = np.exp(m) ** 2
    assert k == pytest.approx(2 * np.pi * n / abs(.5 * np.log(lam[1] / lam[0]))) and {a, b} == {0, 1}
    assert k == pytest.approx(2 * np.pi * n / abs(np.log(np.exp(m[1] - m[0]))))
    assert pair_rule(m + np.log(7.3), s, w, 1.5)[:3] == pytest.approx((k, n, d))
    # the integer comes from widths and length: narrower groups allow larger n, a shorter list demands them
    assert pair_rule(m, s / 5, w, 1.5)[1] > n
    assert pair_rule(m, s, w, .4)[1] > n


def test_all_groups_reduce_to_the_pair():
    from pc_groups import KG, group_curve, group_rule, pair_rule
    m, s, w = np.array([10., 10.9]), np.full(2, .012), np.array([50., 50.])
    k, n, d, *_ = pair_rule(m, s, w, 1.2)
    c = group_curve(m, s, w)
    top = KG[1:-1][(c[1:-1] > c[:-2]) & (c[1:-1] > c[2:])]
    for i in range(3, 9):  # every order is a peak
        assert np.abs(top - 2 * np.pi * i / d).min() < .35
    assert abs(group_rule(m, s, w, 1.2)[0] - k) < 2 * np.pi / d


def test_equal_steps_give_one_frequency():
    """A true progression: all groups in phase at 2 pi / ln q, and the test for regularity sees it"""
    from pc_inputs import regular
    from pc_groups import KG, group_rule
    q = 1.3
    m = 9 + np.log(q) * np.arange(7)
    s, w = np.full(7, .02), np.full(7, 30.)
    k = group_rule(m, s, w, 1.7)[0]
    turns = k * np.log(q) / (2 * np.pi)
    assert abs(turns - round(turns)) < .03 and k in KG
    phase = (k * m[0]) % (2 * np.pi)
    name, groups, p, crest, cycles, steps = regular(("made", m, s, w, 1.7, k, phase))
    assert groups == 7 and p < .01 and crest == 1 and cycles == 7
    g = np.random.default_rng(3)
    r = regular(("random", np.sort(g.uniform(9, 10.6, 7)), s, w, 1.7, k, phase))
    assert r[2] > p


def test_merging_removes_coincidences():
    from pc_inputs import merge
    m, s, w = merge(np.array([1., 1.001, 2., .9995]), np.zeros(4), np.array([1., 2., 5., 3.]))
    assert len(m) == 2 and w.tolist() == [6., 5.] and m[1] == 2 and s[0] < 1e-3


# ------------------------------------------------------------------ measurement
def test_scan_is_the_one_of_the_survey_and_blind_to_the_energy_scale():
    from pc_lists import lines
    from pc_measure import Scan, coefficients
    S = pd.read_csv(PC / "spectra.csv").set_index("spectrum")
    old = pd.read_csv(PC.parent / "curvature_torsion" / "spectra.csv").set_index("spectrum").k
    both = S.index.intersection(old.index)
    assert len(both) == 585 and np.abs(S.k[both] / old[both] - 1).max() < 1e-4
    x = lines("Pt_VIII")[0].wavenumber_cm.to_numpy(float)
    a, b = Scan(x), Scan(x * 3.7)
    assert a.k == pytest.approx(S.k["Pt_VIII"], rel=1e-5) and b.k == pytest.approx(a.k, rel=2e-3)
    c, d = coefficients(a.l, a.background(), 20.), coefficients(b.l, b.background(), 20.)
    psi = lambda c: np.angle(c * np.exp(-1j * np.angle(c[0]) * np.arange(1, 5)))  # noqa: E731
    assert np.abs(c) == pytest.approx(np.abs(d), rel=1e-6)
    assert np.abs(np.exp(1j * psi(c)) - np.exp(1j * psi(d))).max() < 1e-6


def test_harmonics_of_a_made_up_wave():
    """Known amplitudes and phases come back, less the share that the background takes; bins and no bins agree"""
    from pc_measure import QBG, Scan, binned, unbinned
    g = np.random.default_rng(1)
    k, u = 25., g.uniform(9, 11.5, 400000)
    f = 1 + .5 * np.cos(k * u - 1) + .2 * np.cos(2 * k * u - 2 * 1 - .7)
    x = u[g.random(len(u)) * 1.75 < f][:60000]
    S = Scan(np.exp(x))
    c = S.notes(k)
    a, b = .5 * (1 - np.exp(-(k * QBG) ** 2 / 2)), .2 * (1 - np.exp(-(2 * k * QBG) ** 2 / 2))
    assert S.k == pytest.approx(k, rel=.01) and 2 * abs(c[0]) == pytest.approx(a, abs=.02)
    assert abs(c[1]) / abs(c[0]) == pytest.approx(b / a, abs=.05)
    assert np.angle(c[1] * np.exp(-2j * np.angle(c[0]))) == pytest.approx(.7, abs=.15)
    assert S.K[unbinned(S.l, S.background(), S.K).argmax()] == pytest.approx(S.k, rel=.01)
    assert binned(S.l, 320, .25, S.K) == pytest.approx(S.k, rel=.01)


# -------------------------------------------------------------------- energies
def test_neighbour_correction_never_uses_the_element():
    from pc_groups import CM, neighbours
    T = pd.DataFrame(dict(electrons=26, array="a>b", Z=[27, 28, 29, 40], charge=[1, 2, 3, 14], found=[8, 8, 8, 8], **{"HF lines": 1 / CM}, ln_measured=[.30, .20, .15, 9.]))
    c = neighbours(T)
    assert c[1] == pytest.approx((.30 * 2 / 3 + .15 * 4 / 3) / 2)  # error times (charge + 1), nearest two
    T.loc[1, "ln_measured"] = 5.
    assert neighbours(T)[1] == pytest.approx(c[1]) and neighbours(T)[0] != pytest.approx(neighbours(T.assign(ln_measured=c))[0])
    assert np.isnan(c[3])  # too far away


def test_closure_table_follows_from_the_groups():
    from pc_closure import moments
    from pc_groups import group_rule, pair_rule
    A, C = pd.read_csv(PC / "groups.csv.gz"), pd.read_csv(PC / "closure.csv").set_index("spectrum")
    for n in ("Mo_XVI", "Pt_VI", "Fe_II", "C_IV"):
        m = moments(A[A.spectrum == n], "ln_measured")
        k, order, d, *_ = pair_rule(*m, C.R[n])
        assert (k, order, np.exp(d)) == pytest.approx((C.k_pair_measured[n], C.n_measured[n], C.q_measured[n]), rel=1e-4)
        assert group_rule(*m, C.R[n])[0] == pytest.approx(C.k_groups_measured[n], rel=1e-4)


# ------------------------------------------------------------------ level lists
def test_complete_list_of_a_small_atom():
    from pc_levels import observed, visible
    L = pd.DataFrame([("1s2.2s1", 1, 0.), ("1s2.2p1", 1, 100.), ("1s2.2p1", 3, 110.), ("1s2.3s1", 1, 500.), ("1s2.3d1", 3, 600.), ("1s2.3d1", 5, 601.)], columns=["conf", "J2", "e"])
    x, g, names = observed(L)
    want = {"1s2.2s1>1s2.2p1": [100, 110], "1s2.2p1>1s2.3s1": [390, 400], "1s2.2p1>1s2.3d1": [490, 491, 500]}
    assert {n: sorted(x[g == i]) for i, n in enumerate(names)} == want
    assert visible(np.array([100., 110., 2.]), np.zeros(3, int)).tolist() == [True, True, False]


@needs_compiler
def test_calculated_levels_use_no_energy():
    """Lithium-like carbon: right numbers per J, right energies, and the energies of the table never enter"""
    from pc_levels import observed, theory_levels
    L = pd.DataFrame([("1s2.2s1", 1), ("1s2.2p1", 1), ("1s2.2p1", 3), ("1s2.3p1", 1), ("1s2.3p1", 3)], columns=["conf", "J2"])
    T = theory_levels("C_IV", L)
    assert T.groupby(["conf", "J2"]).size().to_dict() == L.groupby(["conf", "J2"]).size().to_dict()
    x, g, names = observed(T)
    m = {n: x[g == i].mean() for i, n in enumerate(names)}
    assert m["1s2.2s1>1s2.2p1"] == pytest.approx(64555, rel=.03) and m["1s2.2s1>1s2.3p1"] == pytest.approx(320070, rel=.01)  # NIST


# ------------------------------------------------------------- frozen test, data
def test_the_blind_test_was_frozen_and_blind():
    R, P, M = J("levels/rule.json"), J("levels/predictions.json"), J("levels/manifest.json")
    ions = {q["ion"] for q in R["ions"]}
    old = set(pd.read_csv(PC / "spectra.csv").spectrum) | set(pd.read_csv(PC.parent / "curvature_torsion" / "spectra.csv").spectrum)
    closed = set(pd.read_csv(PC.parent / "scaling_law" / "predictions" / "open.csv").ion)
    assert not ions & (old | closed) and set(M) <= ions
    assert R["frozen"] < min(v["retrieved"] for v in M.values()) and max(v["retrieved"] for v in M.values()) < P["frozen"]
    assert P["rule_sha256"] == sha(PC / "levels" / "rule.json") and P["manifest_sha256"] == sha(PC / "levels" / "manifest.json") and P["predictions_sha256"] == sha(PC / "levels" / "predictions.npz")
    assert all(sha(PC / f) == h for f, h in R["code_sha256"].items()) and J("results/blind.json")["changed_after_freeze"] == []


def test_blind_result_follows_from_the_table():
    T, B = pd.read_csv(PC / "levels" / "blind.csv"), J("results/blind.json")
    T = T[T["calculated levels too"].astype(str) == "False"]
    o = B["measured levels"]
    assert len(T) == o["ions"]
    for r in ("lines mixed", "groups mixed", "pairs mixed"):
        assert (np.abs(np.log(T[f"k, {r}"] / T.k)) < .03).mean() == pytest.approx(o[r]["k within 3%"]["value"], abs=1e-6)
    assert T["match, lines mixed"].mean() == pytest.approx(o["lines mixed"]["curve"]["value"], abs=1e-4)


def test_independent_check_agrees():
    """Other code, same lines, same outcome"""
    C, B = J("results/check.json"), J("results/blind.json")["endpoints"]
    assert C["same number of lines"] == C["ions"] >= 70
    assert C["all calculated lines"]["p"] < .001 and B["T2 k of the calculated lines within 3%"]["passed"]
    assert C["one ratio, one integer"]["p"] > .05 and not B["T3 one ratio and one integer: k within 3%"]["passed"]


def test_frequency_ratios_and_correction():
    """alpha = ln q_j / ln q_i is the ratio of two fundamentals; Holm's correction by hand"""
    from pc_ratios import holm, within
    q = np.array([1.2, 1.5, 2.7])
    k = 2 * np.pi / np.log(q)
    assert k[0] / k[1] == pytest.approx(np.log(q[1]) / np.log(q[0]))
    s = np.arange(3)
    assert within(np.log(k), np.log(k * 1.7), s, .03) == 1 and within(np.log(k), np.log(k[::-1]), s, .03) == 0
    assert holm(np.array([.01, .04, .03])) == pytest.approx([.03, .06, .06])
    T = J("results/tests.json")
    p = np.array([v[0] for v in T["p"].values()])
    assert T["tests"] == len(p) and holm(p) == pytest.approx([v[1] for v in T["p"].values()])


def test_null_catalogues_and_exchanges():
    """The comparisons with catalogues without a wave count in the correction; more exchanges change p, not the values"""
    R, T, D, C = J("results/pairs.json"), J("results/tests.json"), J("results/draws.json"), J("results/closure.json")
    n = 0
    for kind in ("cox", "clusters"):
        assert R[kind]["catalogues"] == 20
        for o in R[kind]["compare"].values():
            for v in o.values():
                n += 1
                assert v["p"] >= 1 / 21 - 1e-12
    assert n == sum(a.startswith(("pairs / cox", "pairs / clusters")) for a in T["p"])
    assert R["cox"]["compare"]["harmonics"]["largest family at 0.5"]["p"] > .05
    for tag, o in D["rules"].items():
        for a, v in o.items():
            assert v["value"] == pytest.approx(C["rules"][tag][a]["value"]) and T["p"][f"closure / rules / {tag} / {a}"][0] == v["p"]


def test_closed_data_stay_closed():
    from pc_lists import lines, table, where
    W, T = where(), table()
    closed = set(pd.read_csv(PC.parent / "scaling_law" / "predictions" / "open.csv").ion)
    assert len(W) == len(T) == 1072 and not closed & set(W)
    assert lines("Fe_II")[0].wavenumber_cm.max() <= 50000
    for f, m in J("rest/manifest.json").items():
        import gzip
        assert hashlib.sha256(gzip.open(PC / "rest" / "raw" / f"{f}.csv.gz").read()).hexdigest() == m["sha256"]


def test_pairs_of_the_first_586():
    Q = np.load(PC / "pairs.npz")
    n = len(Q["spectrum"])
    assert n == 807 and all(len(Q[a]) == n * (n - 1) // 2 for a in ("harmonics", "scaled_curve", "scaled_density"))
    assert J("results/lists.json")["pairs_586"] == 171405 == 586 * 585 // 2
