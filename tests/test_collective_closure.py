"""Collective closure: formulas, frozen files, order of the prospective test and the stored results."""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
CC = ROOT / "validation" / "collective_closure"
for p in (CC, ROOT / "validation" / "physical_closure", ROOT / "validation" / "scaling_law"):
    sys.path.insert(0, str(p)) if str(p) not in sys.path else None
J = lambda n: json.loads((CC / "results" / f"{n}.json").read_text())
sha = lambda f: hashlib.sha256(Path(f).read_bytes()).hexdigest()


def test_shift_formula_of_two_groups():
    from cc_derive import peak, power, shift
    for D, s, Q, n in ((1.2, .02, .0863, 5), (1.8, .03, .0863, 9)):
        k = 2 * np.pi * n / D
        found = peak(power(np.array([0, D]), np.array([s, s]), np.ones(2), Q), k, 1.5)
        assert abs(found - k - shift(k, D, s, Q)) < .1 * abs(shift(k, D, s, Q)) + 1e-3


def test_unit_change_leaves_the_power():
    from cc_derive import power
    m, s, w = np.array([0., .4, 1.1]), np.array([.01, .03, .02]), np.array([1., .5, .7])
    k = np.linspace(1, 80, 500)
    assert np.allclose(power(m, s, w, .0863, k), power(m + np.log(29.9792458), s, w, .0863, k), rtol=1e-9, atol=1e-12)


def test_mixed_mergers_sit_half_a_turn_off():
    chirp = lambda a, b: (a * b) ** .6 / (a + b) ** .2
    for r in (1.001, 1.5, 1.90324, 2.):
        x = np.log(chirp(1, r) / chirp(1, 1)) / np.log(r)
        assert .48 < x < .5005
    assert abs(2 * np.pi / np.log(2 * .95162) - 9.7632) < 1e-3
    assert abs(J("ladder")["k"] - 9.7632) < 1e-3


def test_loop_size_only_turns_the_phase():
    import cc_loops as O
    E = O.modes(O.KNOTS["circle"])
    e = E if np.ndim(E) == 1 else np.asarray(E)
    k = np.linspace(8, 60, 80)
    f = lambda x: np.abs((np.exp(1j * k[:, None] * np.log(x)) / x).sum(1)) * x[0]
    x = np.sqrt(np.arange(200) ** 2 + 2 / 3)
    assert np.allclose(f(x), f(5.3 * x))
    assert len(e) > 10


def test_group_names_do_not_depend_on_the_style_of_the_label():
    from cc_shares import full
    assert full("3d6.(5D).4s", 25) == full("3d6.4s", 25) != ""
    assert full("5d8.(3F<4>).6p<3/2>", 77) == full("5d8.6p", 77)
    assert full("nan", 25) == full("", 25) == ""


def test_shares_compare_like_with_like():
    s, d = J("shares"), pd.read_csv(CC / "shares.csv")
    assert len(d) == s["lists"] == 807
    n = d[(d.groups >= 3) & (d.unnamed < .5) & d.pair_share.notna()]
    assert len(n) == s["with_groups"]
    assert .4 < s["rank_mean"] < .6 and s["pair_hit_same"] < s["pair_hit_null"]


def test_frozen_files_are_unchanged():
    r = json.loads((CC / "blind" / "rule.json").read_text())
    base = {"code_sha256": CC, "earlier_code_sha256": ROOT / "validation" / "physical_closure", "theory_sha256": ROOT / "validation" / "scaling_law", "earlier_predictions_sha256": ROOT / "validation"}
    for part, folder in base.items():
        for f, h in r[part].items():
            assert sha(folder / f) == h, f
    p = json.loads((CC / "blind" / "predictions.json").read_text())
    assert sha(CC / "blind" / "predictions.npz") == p["predictions_sha256"] and sha(CC / "blind" / "rule.json") == p["rule_sha256"]
    assert sha(CC / "blind" / "iron.npz") == json.loads((CC / "blind" / "iron.json").read_text())["curves_sha256"]
    g = json.loads((CC / "predictions" / "gwtc7.json").read_text())
    assert sha(CC / "predictions" / "gwtc7.csv.gz") == g["table_sha256"]


def test_order_of_the_prospective_test():
    rule, pred, iron = (json.loads((CC / "blind" / f).read_text())["frozen"] for f in ("rule.json", "predictions.json", "iron.json"))
    m = json.loads((CC / "blind" / "manifest.json").read_text())
    opened = m["Fe_II beyond 50,000 per cm"]["retrieved"]
    assert rule < pred < opened < J("blind")["evaluated"] and iron < opened
    assert J("blind")["changed_after_freeze"] == []


def test_verdicts_follow_from_the_table():
    b, t = J("blind"), pd.read_csv(CC / "blind" / "blind.csv")
    hit = (np.abs(np.log(t["k, lines mixed"] / t.k)) < .03).mean()
    e = {k[:2]: v for k, v in b["endpoints"].items()}
    assert e["N2"]["value"] == pytest.approx(hit) and len(t) == 14
    assert [k for k, v in e.items() if v["passed"]] == ["N1", "N2", "N3", "N4"]
    assert not b["iron"]["frozen wave (its own test)"]["supported"] and b["iron"]["frozen wave (its own test)"]["eligible"]


def test_separate_scan_gives_the_same_frequencies():
    a = J("after")
    assert a["separate code"]["same_k"] == 1. and a["separate code"]["hits"] == pytest.approx(9 / 14)
    from cc_after import direct
    x = np.exp(np.random.default_rng(4).normal(np.repeat(np.arange(6) * .45, 60), .03)) * 2e4
    k = np.arange(8., 40., .02)
    assert abs(k[direct(x, k).argmax()] / (2 * np.pi / .45) - 1) < .02


def test_black_hole_scores_can_be_repeated():
    import cc_gw as G
    import cc_population as P
    E = pd.read_csv(G.DATA / "events.csv")
    assert E["set"].value_counts().to_dict() == {"training": 173, "GWTC-5": 104, "GWTC-6": 67}
    l = np.log(E.M_chirp[E["set"] != "training"].to_numpy())
    l = l[l > P.CUT]
    z = np.load(CC / "models.npz")
    m = J("models")["models"]
    for t in ("frozen wave", "two peaks and broken power law", "Gaussian mixture"):
        T = 2 * np.log(np.interp(l, P.LG, z[t]) / np.interp(l, P.LG, z["smooth density"])).sum()
        assert T == pytest.approx(m[t]["later"], abs=.3), t


def test_tables_are_complete():
    s, e = pd.read_csv(CC / "spectra.csv"), pd.read_csv(CC / "elements.csv")
    assert len(s) == 807 and e.lists.sum() == 807 and np.allclose(s.ratio_to_GWTC, s.k / 9.7, rtol=1e-3)


def test_all_frequencies_survive_a_separate_scan():
    r = J("recheck")
    assert r["lists"] == r["same_k"] == 807 and r["other_k"] == [] and r["with_divergence"] == 21


def test_texts_exist_and_name_only_existing_files():
    import re
    for f in ("REPORT.md", "MANUSCRIPT.md", "DERIVATION.md", "NEGATIVE_RESULTS.md", "PROTOCOL.md"):
        for p in re.findall(r"\]\(([^)#]+)\)", (CC / f).read_text()):
            assert p.startswith("http") or (CC / p).exists(), (f, p)
