"""Complete results: rule of two groups, null models, frozen files and their order, table of statements."""
import csv
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
CR = ROOT / "validation" / "complete_results"
sys.path.insert(0, str(CR)) if str(CR) not in sys.path else None
J = lambda n: json.loads((CR / "results" / f"{n}.json").read_text())
ROWS = list(csv.DictReader(open(CR / "results.csv")))


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def test_two_groups_have_their_first_crest_at_two_pi_over_ln_q():
    q, k = 1.35, np.linspace(8, 40, 200001)
    P = np.abs(3 + 2 * np.exp(1j * k * np.log(q))) ** 2
    inner = np.flatnonzero((P[1:-1] > P[:-2]) & (P[1:-1] > P[2:])) + 1
    assert k[inner[0]] == pytest.approx(2 * np.pi / np.log(q), abs=1e-3)


def test_exchange_stays_inside_a_class_and_finds_a_real_assignment():
    from cr_blind import exchange
    r = np.random.default_rng(0)
    kinds = ["a"] * 8 + ["b"] * 8 + ["c"] * 2
    X = np.eye(18)
    X[:8, 8:] = X[8:, :8] = 100  # would dominate if classes were mixed
    e = exchange(X, kinds, r, 20000)
    assert e["n"] == 16 and e["value"] == 1 and e["chance"] == pytest.approx(1 / 8, abs=.01) and e["p"] < 1e-3
    noise = [exchange(r.normal(size=(18, 18)), kinds, r, 5000)["p"] for _ in range(60)]
    assert .3 < np.mean(noise) < .7


def test_corrections():
    from cr_blind import holm
    from cr_results import stepdown
    p = [.01, .04, .03, .005]
    assert holm(np.array(p)) == pytest.approx([.03, .06, .06, .02]) and stepdown(p) == pytest.approx([.03, .06, .06, .02])
    assert (stepdown(p, True) >= np.array(p)).all()


def test_partial_match_ignores_what_the_other_prediction_explains():
    from cr_models import partial
    r = np.random.default_rng(1)
    q, x = r.random(400) + 1, r.random(400) * .2
    assert abs(partial((q + 0 * x) ** 2 + 1e-9 * r.random(400), (q + x) ** 2, q ** 2)) < .2
    assert partial((q + x) ** 2, (q + 2 * x) ** 2, q ** 2) > .99


def test_ladder_is_the_loop_without_curvature():
    from cr_models import KG, loop
    a, b = loop(12.), loop(12., 0.)
    ok = np.isfinite(a) & np.isfinite(b)
    assert ok.any() and not np.allclose(a[ok], b[ok]) and np.array_equal(np.isfinite(a), np.isfinite(b)) and len(a) == len(KG)


def test_author_protocols_are_unchanged():
    d = CR / "author_protocols"
    blob = lambda p: subprocess.run(["git", "hash-object", str(d / p)], capture_output=True, text=True).stdout.strip()
    assert {p: blob(p) for p in BLOBS} == BLOBS
    a, b = (json.loads((d / n).read_text()) for n in ("independent_atomic_replication_v1.json", "independent_atomic_replication_v1.pinned.json"))
    assert a["primary_test"]["target_k"] == pytest.approx(b["primary_test"]["target_k"], abs=1e-4) and b["source"]["raw_sha256"] == J("kurucz_clumped")["source_sha256"]


BLOBS = {
    "INDEPENDENT_ATOMIC_REPLICATION_V1.md": "9c492c0829e45e6e20323e920fb2dd8368e218af",
    "RESOLUTION_INVARIANT_PROTOCOL_V1.md": "3c4451674448c349a6dc3390921780a6c93ab088",
    "independent_atomic_replication_v1.json": "6269d128f256d66292e10ab5d268608cc1edd135",
    "resolution_invariant_protocol_v1.json": "1ef762bafd9337e3a9f62125df6cec800c852e7a",
    "run_independent_atomic_replication_v1.R": "66c7c0c08dec4e38fdb00ab7ce7d1d3e0ae10e54",
    "run_resolution_invariant_protocol_v1.R": "f4fbba30b85a72c6e0ccf8941db930e58a5789e3",
}  # git hashes on the author's branch


def test_fe_statements():
    K = J("kurucz_clumped")
    assert K["K2 all lines"]["p"] > .05 and K["K3 lines that NIST does not list"]["p"] > .05
    r = [x for x in ROWS if x["group"] == "Fe II" and x["null"] == "lines in independent positions"]
    assert r and all(x["null_adequate"] == "False" and not x["p_global"] for x in r)
    assert J("power_fe")["Kurucz"]["power"]["0.2"] > .9


def test_every_source_exists_and_every_p_is_a_probability():
    for r in ROWS:
        f = r["source"].split(":")[0]
        assert f.startswith("branch") or (ROOT / f).exists(), f
        assert 0 < float(r["p_local"]) <= 1 and float(r["p_local"]) <= float(r["p_search"]) + 1e-12
        assert not r["p_global"] or float(r["p_global"]) >= float(r["p_search"]) - 1e-12


def test_table_is_what_the_script_writes(tmp_path):
    import cr_results as R
    before = (CR / "results.csv").read_bytes(), (CR / "results" / "summary.json").read_bytes()
    try:
        subprocess.run([sys.executable, str(CR / "cr_results.py")], check=True, capture_output=True)
        assert ((CR / "results.csv").read_bytes(), (CR / "results" / "summary.json").read_bytes()) == before
    finally:
        (CR / "results.csv").write_bytes(before[0]), (CR / "results" / "summary.json").write_bytes(before[1])
    assert R.DRAWS


def test_frozen_files_are_unchanged_and_older_than_the_constants():
    F = json.loads((CR / "rule.json").read_text())["sha256"]
    assert {f: sha(CR / f) for f in F} == F
    t = lambda f: subprocess.run(["git", "log", "--reverse", "--format=%ct", "--", str(CR / f)], capture_output=True, text=True, cwd=ROOT).stdout.split()
    p, c, b = t("predictions.npz"), t("constants.csv"), t("results/blind.json")
    if len(p) and len(c) and p[0] != c[0]:  # a shallow clone has no order
        assert int(p[0]) < int(c[0]) < int(b[0]) and len(p) == 1


def test_blind_result_belongs_to_frozen_molecules_and_none_was_seen_before():
    C = list(csv.DictReader(open(CR / "constants.csv")))
    P = {(r["a"], r["b"]): r["set"] for r in csv.DictReader(open(CR / "predictions.csv"))}
    old = {(r["a"], r["b"]) for r in csv.DictReader(open(ROOT / "validation" / "scale_relations" / "constants.csv"))}
    N = [(r["a"], r["b"]) for r in C]
    assert len(set(N)) == 86 and set(N) <= set(P) and not set(N) & old and sum(P[n] == "new" for n in N) == 84


def test_blind_verdicts_follow_the_registered_correction():
    from cr_blind import holm
    B = J("blind")
    p = {n: e["p"] for n, e in (B["endpoints"] | B["kurucz"]).items() if "p" in e}
    q = dict(zip(p, holm(np.array(list(p.values())))))
    assert len(p) == 11
    for n, e in B["endpoints"].items():
        if "p" in e:
            assert e["p_corrected"] == pytest.approx(q[n]) and e["passed"] == (q[n] <= .05)
    assert {n[:2] for n, e in B["endpoints"].items() if e.get("passed")} == {"V1", "V2", "V4"}


def test_second_program_agrees():
    V, W = J("verify"), J("verify_rest")
    assert V["molecules"] == 86 and V["same_k"] == 1 and V["largest_difference_of_a_match"] < 1e-4
    for e in V["endpoints"].values():
        assert e["value"] == pytest.approx(e["first_value"], abs=1e-4)
        s = np.sqrt(2 * max(e["p"], 1e-5) * (1 - min(e["p"], 1 - 1e-5)) / 200000)
        assert abs(e["p"] - e["first_p"]) < 5 * s + 1e-5
    for n in ("K2 all lines", "K3 lines that NIST does not list"):
        assert abs(W[n]["p"] - W[n]["first_p"]) < .02 and W[n]["statistic"] == pytest.approx(W[n]["first_statistic"], abs=1e-3)
    assert W["corrections"]["largest_relative_difference"] < 1e-4 and not W["frozen files"]["changed"]


def test_second_program_finds_a_planted_wave_and_nothing_in_equal_spacing():
    import cr_verify as V
    r = np.random.default_rng(3)
    u = np.linspace(0, 1, 6000)
    l = 9 + 3 * u + .3 / 25 * np.sin(25 * 3 * u) + r.normal(0, 1e-4, 6000)
    c, R, k = V.curve(np.exp(l))
    assert abs(k - 25) < .3 and np.nanmax(c) > 100
    assert np.nanmax(V.curve(np.exp(9 + 3 * u))[0]) < 30


def test_registry_is_complete():
    R = json.loads((CR / "registry.json").read_text())
    S = R["statements"]
    assert [s["id"] for s in S] == [r["id"] for r in ROWS]
    assert all(s[c] for s in S for c in ("prediction", "acceptance", "status", "dataset", "independent_units", "null_reason", "power", "shares_data_with"))
    assert not [s for s in S if s["wct_specific"] and s["tests_what"] == "WCT against conventional" and s["null_adequate"] and s["p_corrected"] <= .05]
    assert not [s for s in S if s["family"] in ("F1", "F2", "F3", "F4", "F6", "F12", "F13", "F14") and s["null_adequate"] and s["p_corrected"] <= .05]


def test_simulation_counts():
    from cr_registry import simulation
    assert simulation(1 / 500001)[:3] == (500000, 0, 0.) and simulation(1 / 500001)[3] == pytest.approx(3 / 500000, rel=.01)
    n, r, lo, hi = simulation(43 / 20001)
    assert (n, r) == (20000, 42) and lo < 42 / 20000 < hi


def test_bin_stability_follows_the_frozen_rule():
    O = CR / "author_protocols" / "output"
    T = {n: list(csv.DictReader(open(O / f"resolution_invariant_v1_{n}.csv"))) for n in ("observed", "null_summary", "injection_summary", "verdict", "top_peaks")}
    d = json.loads((CR / "author_protocols" / "resolution_invariant_protocol_v1.json").read_text())
    r, k = d["decision_rules"], d["target_k"]
    assert [int(x["bins"]) for x in T["observed"]] == d["bin_grid"] and all(int(x["null_n"]) == 5000 for x in T["null_summary"]) and len(T["injection_summary"]) == 30
    win = np.mean([abs(float(x["k_best"]) / k - 1) <= .02 for x in T["observed"]])
    top = np.mean([any(abs(float(p["k"]) / k - 1) <= .02 for p in T["top_peaks"] if p["bins"] == x["bins"]) for x in T["observed"]])
    I = lambda a: [float(x["sig_correct_prob"]) for x in T["injection_summary"] if float(x["amplitude_ratio"]) == a]
    ok = win >= r["winner_target_retention_min"] and top >= r["target_top5_retention_min"] and max(I(0)) <= .05 and min(I(1)) >= .8 and max(float(x["significant_target_lock_rate"]) for x in T["null_summary"]) <= .05
    assert T["verdict"][0]["classification"] == ("PASS" if ok else "FAIL")
