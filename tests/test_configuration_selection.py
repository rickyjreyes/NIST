"""Regression tests for validation/configuration_selection."""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parents[1] / "validation" / "configuration_selection"
sys.path.insert(0, str(HERE))
import blind  # noqa: E402
import config  # noqa: E402
import laws  # noqa: E402
import ranks  # noqa: E402

J = lambda f: json.loads((HERE / f).read_text())  # noqa: E731


def test_configurations_and_terms_are_read_correctly():
    core, val = config.shells("Ar].3d6.4s")
    assert sum(core.values()) == 18 and val == {(3, 2): 6, (4, 0): 1}
    assert sum(config.shells("[Xe].4f14.5d6.6s2")[0].values()) == 54
    assert config.term("6D<9/2>") == (2.5, 2, 4.5)
    assert config.slater({**core, **val}, 3, 2) == pytest.approx(26 - 6.25)
    assert config.d_count("3d6.(5D).4p", 3) == 6 and np.isnan(config.d_count("", 3))


def test_electron_counts_of_every_ground_state():
    info = config.ionization()
    names = list(config.spectra()) + blind.BLIND
    for n in names:
        c, v = config.shells(info[n]["conf"])
        assert sum(c.values()) + sum(v.values()) == info[n]["Z"] - info[n]["charge"], n


def synthetic(ks, peak=12.0, sims=600, seed=0):
    """Noise curves with one sharp peak per spectrum."""
    g = np.random.default_rng(seed)
    n = len(ks)
    sim = [laws.pad(-2 * np.log(g.uniform(size=(sims, len(laws.K)))).astype(np.float32)) for _ in range(n)]
    obs = laws.pad(-2 * np.log(g.uniform(.2, 1, (n, len(laws.K)))).astype(np.float32))
    obs[np.arange(n), laws.cell(np.asarray(ks, float))] = peak
    return obs, sim


def test_law_test_finds_a_line_and_needs_the_right_labels():
    x = np.arange(12.0)
    obs, sim = synthetic(20 + 3 * x)
    idx, P = laws.index_linear(x), laws.perms_of(12, 200, 9)
    r = laws.test(obs, sim, idx, P, {"held": np.arange(12)})
    assert tuple(laws.LAWS[r["best"]]) == (20, 53)
    assert r["p_config"] < .01 and r["p_structure"] < .01 and r["held"]["p"] < .01
    # one shared frequency is structure without configuration dependence
    obs, sim = synthetic(np.full(12, 40.0), seed=1)
    r = laws.test(obs, sim, idx, P)
    assert r["p_structure"] < .01 and r["p_config"] > .05


def test_harmonic_index_is_neutral_outside_the_window():
    i = laws.index_harmonic(np.array([1.0, np.nan, 1000.0]))
    assert (i[:, 1] == len(laws.K)).all()
    assert (i[laws.K0 > 1, 2] == len(laws.K)).all()


def test_isoelectronic_ratio_statistic_is_zero_for_exact_ratios():
    r = ranks.isoelectronic([20, 40, 30, 45, 17, 51, 23, 77], [1, 1, 2, 2, 3, 3, 4, 5])
    assert r["pairs"] == 3 and r["mean_distance"] == pytest.approx(0, abs=1e-9)


def test_blind_predictions_are_the_frozen_ones():
    f = HERE / "predictions" / "blind_targets.json"
    R = J("blind_result.json")
    assert hashlib.sha256(f.read_bytes()).hexdigest() == R["predictions_sha256"]
    assert R["laws"]["L1"]["validated"] is False and R["laws"]["L1"]["hits"] == []
    assert len(R["eligible"]) == 15 and len(R["not_eligible"]) == 5


def test_reserved_iron_lines_were_not_downloaded():
    assert not list((HERE / "data").glob("Fe_II*"))
    assert {p.stem for p in (HERE / "data").glob("*.csv")} <= set(blind.BLIND)


def test_reported_outcome_follows_the_frozen_rules():
    L, P = J("laws.json"), J("power.json")
    assert L["primary"]["n"] == 32 and L["primary"]["p_config"] > .05
    assert min(r["p_config_holm"] for r in L["linear"] if "p_config_holm" in r) > .05
    assert min(h["p_config"] for h in L["harmonic"]) > .01
    assert P["0.26"]["both"] >= .8
    assert "`NO_CONFIGURATION_DEPENDENCE`" in (HERE / "REPORT.md").read_text()


def test_lean_file_has_no_gaps():
    s = (HERE / "lean" / "ConfigurationSelection.lean").read_text()
    assert "sorry" not in s and "axiom " not in s and s.count("theorem ") == 4
