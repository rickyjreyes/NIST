"""Regression tests for validation/atomic_signatures."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parents[1] / "validation" / "atomic_signatures"
sys.path.insert(0, str(HERE))
import core  # noqa: E402
import predict  # noqa: E402
import relations  # noqa: E402

needs_compiler = pytest.mark.skipif(shutil.which("g++") is None, reason="g++ not available")
RES = {p.stem: json.loads(p.read_text()) for p in (HERE / "results").glob("*.json")}


@pytest.fixture(autouse=True)
def own_kernel(tmp_path_factory, monkeypatch):
    monkeypatch.setattr(core.etv, "LIB", HERE / "build" / "libscan.so")


def test_phase_convention_and_change_of_reference():
    ell = np.linspace(8.6, 10.8, 160)
    k, p = 31.3, 0.7
    y = 200 * np.exp(0.3 * np.cos(k * ell + p))
    c, s, *_ = core.fit(y, np.full(160, 200.0), ell, k)
    assert core.phi_of(c, s)[0] == pytest.approx(p, abs=1e-3)
    assert np.hypot(c, s)[0] == pytest.approx(0.3, abs=1e-3)
    # the crest x0 exp(-phi/k) does not depend on x0, up to whole periods
    a, b = [np.log(x) - core.phase_at(p, k, x) / k for x in (20000.0, 109737.0)]
    assert (a - b) * k / (2 * np.pi) == pytest.approx(round((a - b) * k / (2 * np.pi)), abs=1e-9)


def test_frozen_score_rewards_the_right_phase_only():
    ell = np.linspace(8.6, 10.8, 160)
    k = np.array([31.3, 31.3])
    y = 200 * np.exp(0.3 * np.cos(31.3 * ell + 0.7))
    m0 = np.full((2, 160), y.mean())
    p = np.array([0.7, 0.7 + np.pi])
    t = core.frozen_score(np.stack([y, y]), m0, 0.3 * np.cos(p), -0.3 * np.sin(p), k, ell)
    assert t[0] > 100 and t[1] < -100


@needs_compiler
def test_holdout_recovers_an_injected_signature_and_ignores_poisson_noise():
    (HERE / "build").mkdir(exist_ok=True)
    S = core.setup(core.load("Cr_I"))
    bat = core.Battery(S)
    assert sorted(np.concatenate([h.b for h in bat.four]).tolist()) == list(range(160))
    assert all(not set(h.a) & set(h.b) for h in bat.four)
    g = np.random.default_rng(1)
    on, k, _ = bat.run(core.cox160(S, g, 20, 0.05, 0.05, (0.5, 40.0, 1.0)))
    off, *_ = bat.run(core.cox160(S, g, 20, 0.05, 0.05))
    assert np.median(np.abs(k - 40)) < 0.5
    assert on[0].min() > off[0].max()
    assert np.median(on[1]) > 0.9


@needs_compiler
def test_low_frequencies_are_scanned_in_double_precision():
    """W II: the single-precision kernel returns NaN near k = 0.6 and would select it."""
    (HERE / "build").mkdir(exist_ok=True)
    S = core.setup(core.load("W_II"))
    st, k, fk = core.Battery(S).run(S.res[1].y[None])
    assert np.isfinite(st).all()
    assert k[0] == pytest.approx(45.8, abs=0.1)


@needs_compiler
def test_committed_observed_values_reproduce():
    (HERE / "build").mkdir(exist_ok=True)
    for n in ("Fe_II", "Ti_I", "Ne_I"):
        S = core.setup(core.load(n))
        st, k, fk = core.Battery(S).run(S.res[1].y[None])
        assert k[0] == pytest.approx(RES[n]["k"])
        assert st[:, 0] == pytest.approx(list(RES[n]["observed"].values()), rel=1e-4, abs=1e-2)


def test_inventory_is_complete():
    n = core.spectra()
    assert set(n) == set(RES)
    assert all((RES[s]["tier"] == "A") == (v >= 1000) for s, v in n.items())
    assert set(core.FIRST17) <= {s for s in RES if RES[s]["tier"] == "A"}


def test_torus_family_is_the_frozen_one():
    assert [round(k, 2) for k in relations.torus_family()] == [18.13, 30.99, 43.68, 62.62]
    assert core.K_WCT == pytest.approx(30.99, abs=0.01)


def test_holm():
    assert relations.holm([0.01, 0.04, 0.03]) == pytest.approx([0.03, 0.06, 0.06])


def test_prediction_is_frozen_and_the_evaluator_works():
    P = json.loads(predict.OUT.read_text())
    assert P["k"] == pytest.approx(31.3265306, abs=1e-6)
    assert P["crests_per_cm"][0] == pytest.approx(51740, abs=30)
    _, mid = predict.region(P["bin_width_ln"])
    env = np.full(len(mid), 4000 / len(mid))
    P0 = {**P, "cox": [0.05, 0.05]}
    y = predict.simulate(np.random.default_rng(2), 1, env, P0, True)
    assert predict.evaluate(y[0], P0, 500)["supported"]
    flipped = {**P0, "phi_ln": P["phi_ln"] + np.pi}
    assert not predict.evaluate(y[0], flipped, 500)["supported"]


H = json.loads((HERE / "harmonics.json").read_text())
U = {p.stem: json.loads(p.read_text()) for p in (HERE / "audit").glob("*.json")}


def test_harmonic_score_prefers_the_true_family_and_penalizes_density():
    import harmonics
    sig = np.full(8, 0.4)
    k = 11.0 * np.array([1, 2, 3, 4, 5, 6, 2, 3])
    score = {f: harmonics.logscore(k, sig, harmonics.levels(h, 11.0)).sum() for f, h in harmonics.FAMILIES.items()}
    assert score["harmonics"] > 10
    assert score["harmonics"] > score["full map"] and score["harmonics"] > score["half-integer"]


def test_registered_rule_is_applied_as_frozen():
    c = H["cle8"]
    assert H["k_star"] == pytest.approx(30.99248336, abs=1e-8)
    assert c["new_spectra"] == 62 and c["threshold"] == pytest.approx(0.05 / 124)
    want = [n for n, r in c["rows"].items() if n not in core.FIRST17 and U[n]["stable"] and r["p_free"] < c["threshold"]]
    assert sorted(c["eligible"]) == sorted(want) == []


def test_classification_follows_from_the_numbers():
    h = H["harmonic"]
    assert h["p_global"] >= 0.01 and not H["cle8"]["supports"]
    assert json.loads((HERE / "summary.json").read_text())["supported"] == []
    assert h["power"]["full map"] < 0.8
    assert H["classification"] == "INSUFFICIENT_EVIDENCE"


def test_audit_covers_every_spectrum_in_double_precision():
    assert set(U) == set(RES)
    b = [x for u in U.values() for x in u["bins"]]
    assert all(x["finite"] for x in b)
    assert max(x["max_abs_difference"] for x in b) < 0.02
    assert sum(x["k"] != x["canonical_k"] for x in b) == 1


@needs_compiler
def test_singular_fits_are_never_selected():
    """Er I and Mo II have simulated subsets that no frequency can fit."""
    (HERE / "build").mkdir(exist_ok=True)
    S = core.setup(core.load("Mo_II"))
    st, k, _ = core.Battery(S).run(core.cox160(S, np.random.default_rng(5), 1000, *RES["Mo_II"]["cox_settings"][0][1:]))
    assert np.isfinite(st).all() and np.isfinite(k).all()
