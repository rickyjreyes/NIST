"""Regression tests for validation/high_precision."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

HP = Path(__file__).resolve().parents[1] / "validation" / "high_precision"
sys.path.insert(0, str(HP))
import hp_summary as H  # noqa: E402

J = lambda f: json.loads((HP / f).read_text())  # noqa: E731
needs_compiler = pytest.mark.skipif(shutil.which("g++") is None, reason="g++ not available")


def test_p_values_intervals_and_corrections():
    v = H.tail(0, 20_000_000)
    assert v["p"] == pytest.approx(5e-8, rel=1e-6) and v["sigma"] == pytest.approx(5.327, abs=1e-3)
    assert v["ci95"][0] == 0 and v["ci95"][1] == pytest.approx(1.844e-7, rel=1e-3)
    assert H.tail(5, 99, 2)["p_conservative"] == pytest.approx(8 / 102)
    assert H.corrected(.02, 94) == dict(factor=94, p=1.0, sigma=None)
    assert H.holm([.01, .04, .03]).tolist() == pytest.approx([.03, .06, .06])


def test_verdict_rules():
    assert H.verdict(5e-5, [5e-5], True, .01) == "SURVIVES"
    assert H.verdict(5e-5, [.5], True, .01) == "CANDIDATE"  # another adequate model explains it
    assert H.verdict(5e-3, [], True, .01) == "CANDIDATE"
    assert H.verdict(5e-5, [], False, .01) == "NOT_DISTINGUISHED_FROM_CLUMPING"


@needs_compiler
def test_engine_matches_full_scan_and_reproduces_histograms():
    import hp_engine as E
    for n in ("Ag_II", "Co_I"):
        t = E.Target(n)
        assert t.kbest == pytest.approx(t.k, abs=1e-9)
        assert np.array_equal(t.shifted(np.zeros((1, t.terms)))[0], t.r.y)
        for i, q in enumerate(E.NULLS):
            Y, b = t.draw(q, np.random.default_rng(i), 300)
            m, f, hit, _, bad = t.evaluate(Y, b)
            D = t.full.scan(Y, b, double=True, curves=True)[3]
            assert not bad.any() and np.array_equal(D.max(1) >= t.obs, hit)
            assert (m / D.max(1)).min() > .96 and np.abs(f - D[:, t.iref]).max() < 2e-3  # solver tolerance, see extreme_tail_20m


def test_runs_are_complete_and_consistent():
    S = J("significance.json")
    for n in H.TARGETS:
        for q in H.NULLS:
            r, z = J(f"runs/{n}_{q}.json"), np.load(HP / "runs" / f"{n}_{q}.npz")
            assert r["trials"] == 20_000_000 and len(z["exceed_scan"]) == 4000
            assert r["audited_trials"] == 200_000 and r["audit_mismatches"] == 0
            assert z["exceed_scan"].sum() == r["exceed_scan"] == S[n]["models"][q]["scan"]["exceedances"]
            assert z["exceed_fixed"].sum() == r["exceed_fixed"]
            assert z["hist_scan"].sum() + r["invalid"] == 20_000_000


def test_leaderboard_covers_all_94():
    L = pd.read_csv(HP / "leaderboard.csv")
    assert len(L) == 94 and L.spectrum.is_unique and set(H.TARGETS) <= set(L.spectrum)
    assert L.p_cox.is_monotonic_increasing and sorted(L.rank_priority) == list(range(1, 95))
    assert np.allclose(L.p_cox_holm, H.holm(L.p_cox), rtol=1e-4)


def test_verdicts_of_the_report():
    S = J("significance.json")
    assert not any(v["verdict"] == "SURVIVES" for v in S.values())
    assert {n for n, v in S.items() if v["verdict"] == "CANDIDATE"} == {"Co_I", "Ag_II", "Ti_I"}
    assert min(v["models"]["cox"]["global_94"]["p"] for v in S.values()) > .05


def test_comparisons_of_the_report():
    rank = {}
    for n in (300, 1000, 1871):
        q = sorted((v for v in J("compare/size.json")["all_at_common_sizes"] if v["n"] == n), key=lambda v: -v["median_peak"])
        rank[n] = ([v["species"] for v in q].index("Fe_II") + 1, len(q))
    assert rank == {300: (34, 77), 1000: (8, 25), 1871: (4, 16)}
    near = {v["species"]: v["sets"]["E1 allowed"]["share_best_within_1"] for v in J("compare/selection.json")}
    assert near.pop("Ti_I") > .75 and max(near.values()) < .06
    p = J("compare/pair.json")["all_pairs"]
    assert p["close"] == 13 and p["expected"] == pytest.approx(16.84, abs=.01) and p["p"] > .8
    w = {n: v["jumps"] for n, v in J("compare/widths.json").items()}
    assert max(v["f-g"]["median_width"] for v in w.values() if "f-g" in v) < min(v["s-p"]["median_width"] for v in w.values())


def test_reserved_iron_lines_were_not_used():
    r = J("runs/Fe_II_cox.json")
    assert r["lines"] == 9447
    assert "50,000 per cm is not accessed" in (HP / "PROTOCOL.md").read_text()
