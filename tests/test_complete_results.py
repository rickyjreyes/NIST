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
