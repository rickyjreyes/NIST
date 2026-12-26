"""Regression tests for validation/curvature_torsion."""
import gzip
import hashlib
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

CT = Path(__file__).resolve().parents[1] / "validation" / "curvature_torsion"
SL = CT.parent / "scaling_law"
J = lambda f: json.loads((CT / f).read_text())  # noqa: E731
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()  # noqa: E731
needs_compiler = pytest.mark.skipif(shutil.which("g++") is None, reason="g++ not available")


@pytest.fixture(scope="module", autouse=True)
def modules_of_this_study():
    """extreme_tail_20m has a compare.py too. Use the one of this study here, and leave the other one as it was."""
    path, other = sys.path[:], sys.modules.pop("compare", None)
    sys.path[:0] = [str(CT), str(SL)]
    import compare
    assert Path(compare.__file__).parent == CT
    yield
    sys.path[:] = path
    del sys.modules["compare"]
    if other is not None:
        sys.modules["compare"] = other


# ------------------------------------------------------------------- derivation
def test_hydrogen_orbits_are_exact():
    """Quantized orbits: energy -Z^2/2n^2, semi-axis n^2/Z, closed after one round, n de Broglie waves, <kappa^2> in closed form."""
    from geometry import Orbit, coulomb
    for Z, n, l in ((1, 1, 0), (1, 3, 1), (10, 4, 3), (26, 5, 2)):
        o = Orbit(coulomb(Z), n, l)
        e2, a = 1 - (l + .5) ** 2 / n ** 2, n * n / Z
        assert o.E == pytest.approx(-Z * Z / 2 / n ** 2, rel=1e-6) and o.a == pytest.approx(a, rel=1e-5)
        assert o.angle == pytest.approx(1, rel=1e-5) and o.turns == pytest.approx(n, rel=1e-5)
        assert o.mean(o.kappa ** 2) == pytest.approx((8 - 8 * e2 + 3 * e2 ** 2) / (8 * a * a * (1 - e2) ** 1.5), rel=1e-4)


def test_operator_bounds_dilation_and_closure():
    """min V <= lambda_0 <= mean V; lambda -> lambda/a^2; lambda_0 does not depend on the number of radial periods, lambda_1 does."""
    from exact import ellipse
    from geometry import Orbit, coulomb
    o = Orbit(coulomb(3), 3, 1)
    V = 2 / 3 * o.kappa ** 2
    assert V.min() < o.ground() < (V * o.ds).sum() / o.ds.sum()
    big = Orbit(coulomb(1.5), 3, 1)  # the same shape, twice the size
    assert o.ground() / big.ground() == pytest.approx(4, rel=1e-6) and o.second() / big.second() == pytest.approx(4, rel=1e-6)
    one, three = ellipse(.75, nodes=600, second=True), ellipse(.75, nodes=600, periods=3, second=True)
    assert three[0] == pytest.approx(one[0], rel=1e-9) and three[1] < .8 * one[1]
    c = ellipse(0, nodes=600, second=True)  # a circle: (m^2 + 2/3)/r^2
    assert c[0] == pytest.approx(2 / 3, rel=1e-6) and c[1] == pytest.approx(5 / 3, rel=1e-4)


def test_same_energy_different_gap():
    from exact import ellipse
    assert np.sqrt(ellipse(0)) == pytest.approx(np.sqrt(2 / 3), rel=1e-6)
    assert np.sqrt(ellipse(.99999, nodes=40000)) == pytest.approx(np.pi / 2, rel=2e-3)


def test_current_of_s_electrons_agrees_with_dirac():
    """<kappa^2> over the current of 1s: 4 Z^2 / (gamma (2 gamma - 1)) for a point nucleus; 4 Z^2 without relativity; circular states."""
    from atom import C, Atom
    from exact import loops
    from geometry import loop
    from terms import solve_all
    for Z, tol in ((1, 1e-4), (10, 2e-3), (30, 8e-3)):
        g = np.sqrt(1 - (Z / C) ** 2)
        assert loop(solve_all(Z, ["1s1"], strict=False)["1s1"], 0) == pytest.approx(4 * Z * Z / g / (2 * g - 1), rel=tol)
    assert loop(Atom(20, "1s1", rel=False), 0) == pytest.approx(1600, rel=1e-4)
    for q in loops():
        assert q["quadrature"] == pytest.approx(q["closed_form"], rel=1e-4)


def test_schroedinger_needs_a_whole_number_instead_of_two_thirds():
    from exact import coefficient
    q = coefficient()
    assert len(q) == 20
    for v in q:
        assert v["rho2"] == pytest.approx(v["closed_form"], rel=1e-5) and v["coefficient"] == pytest.approx(v["m_times_n_minus_m"], abs=1e-4)


def test_torsion_formula():
    q = J("results/exact.json")["torsion"]
    for v in q:
        assert v["formula"] == pytest.approx(v["integrated"], rel=5e-4) and v["tau2_over_kappa2"] < 1e-5
    from geometry import C, Orbit, coulomb
    o = Orbit(coulomb(10), 2, 1)
    assert o.mean(o.tau2()) == pytest.approx(q[0]["formula"], rel=1e-9)
    c = Orbit(coulomb(10), 30, 29)  # nearly a circle: tau = xi / v
    v2, r = 100 / 900, 90.0
    assert c.mean(c.tau2()) == pytest.approx((10 / r ** 3 / 2 / C ** 2) ** 2 / v2, rel=.05)


def test_spin():
    from exact import spin
    s = spin()
    assert s["triad_over_w2"] == pytest.approx([2 / 3, 2 / 3], abs=1e-5) and s["spinor_over_w2"] == pytest.approx([1 / 4, 1 / 4], abs=1e-4)


def test_density_version_is_the_virial_theorem():
    """<1/r> = Z/n^2: all ratios of hydrogen lines are exact, the scale is not."""
    h = J("results/exact.json")["hydrogen"]
    assert h["lines"]["density ground rest"]["beta_over_alpha"] == pytest.approx(32 / 27, rel=1e-12)
    assert h["split"]["density ground rest"]["eV_2s_2p"] == 0
    assert h["levels"]["density ground rest"]["1s"] / 13.605693 == pytest.approx(h["Z_where_circles_agree"], rel=1e-6)
    assert h["lines"]["orbit ground rest"]["beta_over_alpha"] == pytest.approx(1.1216, abs=1e-3)


def test_states_of_one_shell():
    s = J("results/exact.json")["shells"]
    assert s["p"]["random"] == pytest.approx([4 / 3] * 20, rel=.04) and s["d"]["m2"] == pytest.approx(8 / 9, rel=.01) and s["d"]["m1"] == pytest.approx(8 / 3, rel=.02)
    assert s["d"]["random_kappa_and_tau"]["95"] > 2 * s["d"]["random_kappa_and_tau"]["5"]


# ------------------------------------------------------------------- energies and statistics
def test_photon_is_a_difference():
    from arrays import photon
    A = np.array([[1, 0, 2, 10.0], [2, 0, 1, 4.0]])  # rows: n, l, occupation, value
    B = np.array([[1, 0, 2, 12.0], [2, 1, 1, 3.0]])
    f = lambda r: r[:, 3]  # noqa: E731
    assert photon(A, B, f) == 4 - 3
    assert photon(A, B, f, True) == (20 + 4) - (24 + 3)


def test_exchange_is_shared_along_a_sequence():
    from energies import exchange
    a = [["x", "y", "z", "u"], ["u", "z", "y", "x"], ["x", "y", "z", "u"]]
    p = exchange(a, [3, 3, 4], 200, 1)
    for q in p:
        assert (np.sort(q, 1) == np.arange(4)).all()
    x = np.array(a[0])[p[0]]  # partner of x, y, z, u in the first ion ...
    y = np.array(a[1])[p[1]][:, ::-1]  # ... and in the second, brought to the same order
    assert (x == y).all() and (np.array(a[2])[p[2]] != x).any()


def planted(rng, truth):
    """Ions with six arrays; the geometry knows the energies (truth = 1) or not (truth = 0)."""
    from energies import EVERY
    from arrays import PRIMARY
    rows = []
    for i in range(80):
        y = rng.normal(size=6)
        hf = y + .3 * rng.normal(size=6)
        g = truth * y + (1.2 - truth) * rng.normal(size=6)
        for j in range(6):
            r = dict.fromkeys(EVERY, np.nan) | {"HF total energy": np.exp(hf[j]), "size of the orbit": np.exp(rng.normal()), PRIMARY: np.exp(g[j])}
            rows.append(dict(spectrum=f"i{i}", set="survey", Z=i % 20 + 1, charge=1, electrons=i % 16 + 1, array=f"a{j}", lines=5, found=5, ln_measured=y[j]) | r)
    return pd.DataFrame(rows)


def test_statistics_find_a_planted_signal_and_only_that():
    from arrays import PRIMARY
    from energies import EVERY, beyond, ions, order
    c = EVERY.index(PRIMARY)
    g = np.random.default_rng(7)
    Q = ions(planted(g, 1.0))
    assert np.mean([order(q, q.P[:, c]) for q in Q]) > .9 and beyond(Q, ["HF total energy"], PRIMARY, 200)["p"] < .01
    Q = ions(planted(g, 0.0))
    assert abs(np.mean([order(q, q.P[:, c]) for q in Q]) - .5) < .06 and beyond(Q, ["HF total energy"], PRIMARY, 200)["p"] > .01


def test_curve_follows_the_interference_law():
    """Two narrow arrays: the first maximum above the background cut lies at 2 pi n / ln(E2/E1)."""
    from arrays import PRIMARY
    from compare import KG, Lists
    T = pd.DataFrame(dict(spectrum="t", set="survey", Z=5, charge=1, electrons=4, array=["a", "b"], lines=[50, 50], found=[50, 50], ln_measured=[0, .2], width_measured=[.005, .005], **{"HF width": [.005, .005], PRIMARY: [1.0, np.exp(.2)]}))
    L = Lists(T, {"t": dict(k=31.4, A=.5, phi=0, R=1.5, N=100, curve=np.ones(len(KG)))})
    assert KG[L.curve(PRIMARY)[0].argmax()] == pytest.approx(2 * np.pi / .2, rel=.02)


@needs_compiler
def test_table_can_be_recalculated():
    """Pt VIII from nuclear charge and configuration names: the same numbers as in arrays.csv.gz."""
    import arrays
    import gaps
    T = arrays.read()
    T = T[T.spectrum == "Pt_VIII"].head(3)
    G = gaps.geometry_of(78, 71, list(dict.fromkeys(c for a in T.array for c in a.split(">"))))
    for r in T.itertuples(index=False):
        lo, up = r.array.split(">")
        for v in ("orbit ground rest", "loop ground rest", "ring wave electron", "density ground rest"):
            assert arrays.photon(G[lo], G[up], arrays.VALUE[v]) == pytest.approx(T.loc[T.array == r.array, v].iloc[0], rel=1e-4, abs=1e-6)


@needs_compiler
def test_correlation_and_core_polarization():
    """Known local-density correlation energies of helium and neon (hartree), and the sign and size of the polarization of the sodium core."""
    from corrections import core, energies
    from terms import solve_all
    he, ne = solve_all(2, ["1s2"], strict=False)["1s2"], solve_all(10, ["1s2.2s2.2p6"], strict=False)["1s2.2s2.2p6"]
    assert energies(he, set())[0] == pytest.approx(-.112, abs=.001) and energies(ne, set())[0] == pytest.approx(-.743, abs=.005)
    A = solve_all(11, ["1s2.2s2.2p6.3s1", "1s2.2s2.2p6.3p1"], strict=False)
    inner = core(A)
    assert inner == {(1, 0), (2, 0), (2, 1)}
    s, p = (energies(a, inner)[1] * 27.2114 for a in A.values())
    assert -.45 < s < p < 0  # an s electron comes closer to the core


def test_level_tables():
    import levels
    from atom import shells
    assert [levels.states(j) for j in ("0", "2", "1/2,3/2", "7/2", "", "?")] == [1, 5, 6, 8, 0, 0]
    f = lambda a, b: levels.jump(shells(a), shells(b))  # noqa: E731
    assert f("1s2.2s1", "1s2.2p1") and f("1s2.2s2", "1s2.2s1.3p1") and not f("1s2.2s1", "1s2.3s1") and not f("1s2.2s2", "1s2.2p2") and not f("1s2.2s1", "1s2.3d1")


# ------------------------------------------------------------------- frozen tests
def test_frozen_rule_and_predictions_are_unchanged():
    R, P, M = J("unused/rule.json"), J("unused/predictions.json"), J("unused/manifest.json")
    assert [f for f, h in R["code_sha256"].items() if sha(CT / f) != h] == []
    assert [f for f, h in R["theory_sha256"].items() if sha(SL / f) != h] == []
    assert sha(CT / "arrays.csv.gz") == R["arrays_sha256"] and sha(CT / "ions.csv") == R["ions_sha256"] and sha(CT / "unused" / "lists.csv") == R["lists_sha256"]
    assert sha(CT / "unused" / "predictions.csv.gz") == P["predictions_sha256"] and sha(CT / "unused" / "manifest.json") == P["manifest_sha256"]
    assert R["frozen"] < min(q["retrieved"] for q in M.values()) and max(q["retrieved"] for q in M.values()) <= P["frozen"]
    for n, q in M.items():
        assert hashlib.sha256(gzip.open(CT / "unused" / "raw" / f"{n}.csv.gz").read()).hexdigest() == q["sha256"], n


def test_frozen_level_test_is_unchanged():
    import levels
    R, P, M = J("levels/rule.json"), J("levels/predictions.json"), J("levels/manifest.json")
    assert [f for f, h in {**R["code_sha256"], **R["tables_sha256"]}.items() if sha(CT / f) != h] == []
    assert sha(CT / "levels" / "predictions.csv.gz") == P["predictions_sha256"] and sha(CT / "levels" / "manifest.json") == P["manifest_sha256"]
    t = [q["retrieved"] for q in M.values() if "sha256" in q]
    assert R["frozen"] < min(t) and max(t) <= P["frozen"]
    for n, q in M.items():
        assert hashlib.sha256(gzip.open(CT / "levels" / "raw" / f"{n}.tsv.gz").read()).hexdigest() == q["sha256"], n
    old = levels.used()  # at least one configuration of every array occurs in no line list used before
    for r in pd.read_csv(CT / "levels" / "predictions.csv.gz").itertuples():
        a, b = r.array.split(">")
        assert not {a, b} <= old.get(r.spectrum, set()), (r.spectrum, r.array)


def test_results_follow_from_the_stored_data():
    """The values of both frozen tests (without the curves), calculated again from predictions and measured means."""
    import levels
    import energies as E
    from arrays import PRIMARY
    new = levels.judge(levels.measured(pd.read_csv(CT / "levels" / "predictions.csv.gz")), J("levels/rule.json"))
    for k, q in J("results/levels.json")["endpoints"].items():
        assert new["endpoints"][k]["value"] == pytest.approx(q["value"], abs=1e-6) and new["endpoints"][k]["passed"] == q["passed"], k
    T, m = pd.read_csv(CT / "unused" / "predictions.csv.gz"), pd.read_csv(CT / "results" / "unused.csv")
    Q = E.ions(T.merge(m[["spectrum", "array", "found", "ln_measured"]], on=["spectrum", "array"]), least=1, columns=[PRIMARY, "size of the orbit"])
    U = J("results/unused.json")
    assert len(Q) == U["lists"]["with_two_arrays"]
    for c, v in enumerate((PRIMARY, "size of the orbit")):
        assert np.mean([E.order(q, q.P[:, c]) for q in Q]) == pytest.approx(U["versions"][v]["order"], abs=2e-3)


def test_reserved_data_stay_closed():
    L = pd.read_csv(CT / "unused" / "lists.csv")
    held = set(pd.read_csv(SL / "predictions" / "open.csv").ion)
    assert not held & set(L.spectrum) and not L.spectrum.str.startswith("Fe_").any() and "Re_II" not in set(L.spectrum) and L.catalogued.max() < 60
    assert held <= set(pd.read_csv(CT / "ions.csv").ion)


def test_second_calculation_agrees():
    """check.py shares no code with the tests of the study: orbits from Newton's equations, order of the arrays from the tables alone."""
    import check
    from geometry import Orbit, coulomb
    o = Orbit(coulomb(10), 3, 1)
    a, g = check.orbit(coulomb(10), o.E, o.L, points=20000)
    assert a == pytest.approx(o.a, rel=2e-5) and g == pytest.approx(np.sqrt(o.ground()), rel=1e-4)
    S, T = J("results/check.json"), check.tables()
    assert all(q["gap_check"] == pytest.approx(q["gap"], rel=1e-4) for q in S["orbits"].values())
    old, new, lev = J("results/energies.json")["together"]["versions"], J("results/after.json")["unopened"]["by_charge"]["all"]["order"], J("results/levels.json")["endpoints"]
    want = {"earlier lists": lambda v: old[v]["order"], "unopened lists": lambda v: new[v]}
    for name, (t, least) in T.items():
        q = check.share(t, True, least)
        kept = S["order"][name]["as in the study"]
        assert q.pop("neutral") == pytest.approx(kept.pop("neutral")) and q == pytest.approx(kept)
        if name in want:
            assert {k: q[k] for k in check.VERSIONS} == pytest.approx({k: want[name](v) for k, v in check.VERSIONS.items()}, abs=2e-6)
    n1 = next(v for k, v in lev.items() if k.startswith("N1 "))
    assert (q["geometry"], q["size"]) == pytest.approx((n1["value"], n1["reference"]), abs=1e-4)
    for w in S["order"].values():  # the order of the theories does not depend on the weights
        assert all(x["geometry"] < x["HF"] for x in w.values())


def test_reported_numbers():
    """The main numbers of the report and the manuscript are those of the result files."""
    en, it, un, lv, ab, ex = (J(f"results/{f}.json") for f in ("energies", "ion_table", "unused", "levels", "absolute", "exact"))
    P, S, H = "orbit ground rest", "size of the orbit", "HF total energy"
    o = {v: q["order"] for v, q in en["together"]["versions"].items()}
    assert max(q for v, q in o.items() if v.split()[0] in ("orbit", "loop", "ring", "density") and v.split()[1] in ("ground", "wave")) < o[S] < o[H]
    assert [k.split()[0] for k, q in un["endpoints"].items() if q["passed"]] == ["E1"] and [k.split()[0] for k, q in lv["endpoints"].items() if q["passed"]] == ["N4"]
    want = [f"{o[v]:.3f}" for v in (P, S, H)]
    want += [f"{100 * it['together'][r]['within_10pct'][k]:.1f}%" for r in ("R1", "R2", "R4", "size", "HF") for k in ("share", "exchanged")]
    want += [f"{q[k]:.3f}" for name, q in un["endpoints"].items() if name.split()[0] in ("E1", "E2", "E5", "E6", "E11", "E12") for k in ("value", "reference")]
    want += [f"{q[k]:.4f}" for name, q in lv["endpoints"].items() if name.split()[0] != "N1" for k in ("value", "reference")]
    want += [f"{1 / ab['versions'][P]['neutral_factor']:.0f} times", f"{ex['hydrogen']['levels'][P]['1s']:,.0f} eV", f"{ex['hydrogen']['split'][P]['eV_2s_2p']:.0f} eV", "1 of 16", "1 of 4"]
    for f in ("REPORT.md", "MANUSCRIPT.md"):
        text = (CT / f).read_text()
        assert "«" not in text and "??" not in text
        missing = [s for s in want if s not in text and not (f == "MANUSCRIPT.md" and s in ("1 of 16", "1 of 4"))]
        assert missing == [], f
    # the README rounds to whole percent
    al = J("results/after.json")["unopened"]["all_lists_by_charge"]["all"]["order"]
    short = [f"{100 * al[v]:.0f}%" for v in (P, S, H)] + [f"{100 * it['together'][r]['within_10pct'][k]:.0f}%" for r, k in (("R4", "share"), ("R4", "exchanged"), ("HF", "share"))]
    short += [f"{1 / ab['versions'][P]['neutral_factor']:.0f} times", f"{ex['hydrogen']['split'][P]['eV_2s_2p']:.0f} eV", f"{len(pd.read_csv(CT / 'ions.csv', usecols=['Z'])):,} atoms and ions", "one of 16 endpoints", "one endpoint of four"]
    section = " ".join((CT.parents[1] / "README.md").read_text().split("## Curvature and torsion of electron orbits")[1].split("\n## ")[0].split())
    assert [q for q in short if q not in section] == []
    for f in {q for t in ("REPORT.md", "MANUSCRIPT.md") for q in __import__("re").findall(r"\((figures/[^)]+)\)", (CT / t).read_text())}:
        assert (CT / f).exists(), f
