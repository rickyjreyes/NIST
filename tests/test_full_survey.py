"""Regression tests for validation/full_survey."""
import gzip
import hashlib
import json
import re
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

FS = Path(__file__).resolve().parents[1] / "validation" / "full_survey"
sys.path.insert(0, str(FS))
J = lambda f: json.loads((FS / f).read_text())  # noqa: E731
needs_compiler = pytest.mark.skipif(shutil.which("g++") is None, reason="g++ not available")


def test_inventory_reconciles_with_nist():
    H = pd.read_csv(FS / "holdings.csv", keep_default_na=False)
    iso = H[H.label != H.element]
    assert H.lines.sum() == J("holdings_meta.json")["headline_lines"] == 300833
    assert (len(iso), iso.lines.sum()) == (14, 3835) and H.lines.sum() - iso.lines.sum() == 296998
    n = H[H.label == H.element]
    assert len(n) == 1079 and (n.lines >= 200).sum() == 255 and (n.lines >= 1000).sum() == 57
    assert len(pd.read_csv(FS / "inventory.csv")) == 255 and len(pd.read_csv(FS / "inventory_small.csv")) == 824 + 14


def test_reserved_iron_lines_are_absent():
    t = gzip.open(FS / "data" / "raw" / "Fe_II.csv.gz", "rt").read().splitlines()
    c = t[0].split(",").index("wn(cm-1)")
    x = [float(m[0]) for r in t if not r.startswith("obs_wl") for m in [re.findall(r"\d+\.?\d*", r.split(",")[c])] if m]
    assert len(x) > 11000 and max(x) < 50000


def test_raw_files_and_predictions_are_unchanged():
    M = J("data/manifest.json")
    assert len(M) == 255
    for n in ("Fe_II", "Th_I", "Be_II", "Ne_VIII"):
        assert hashlib.sha256(gzip.open(FS / "data" / "raw" / f"{n}.csv.gz").read()).hexdigest() == M[n]["sha256"]
    assert hashlib.sha256((FS / "predictions" / "own_notes.json").read_bytes()).hexdigest() == "5c42819df1b9d3f66434d3d5fadced3c5eccdf6298f7571991cd768940ca1e27"


@needs_compiler
def test_repeated_headers_are_not_lines():
    from fs_data import lines
    L, n = lines("Fe_I", "none")
    assert n["rows"] == 10031 and L.wavenumber_cm.min() > 80


@needs_compiler
def test_engine_and_interference_rule():
    import fs_engine as E
    from fs_data import lines
    L, _ = lines("Co_I")
    S = E.Spectrum("Co_I", L["wavenumber_cm"])
    S.cox = (.5, .02)
    for i, q in enumerate(("cox", "poisson")):
        Y, b = S.draw(q, np.random.default_rng(i), 300)
        top, own, star, hit, bad = S.evaluate(Y, b)
        D = S.curve(E.MAIN, Y, b)
        assert not bad.any() and np.array_equal(D.max(1) >= S.obs, hit) and (top / D.max(1)).min() > .96
    x = np.exp(np.random.default_rng(0).uniform(9, 11, 400))
    a = E.interference(x, np.arange(400), 2)
    assert a == pytest.approx(2 / 20 * np.sqrt(np.log(75 / np.pi / np.log(2))), rel=1e-6)  # single lines: every sum has size 1
    assert E.interference(3.7 * x, np.arange(400) // 20, 2) == pytest.approx(E.interference(x, np.arange(400) // 20, 2), rel=1e-6)  # one common factor changes nothing


def test_survey_is_complete():
    R = pd.read_csv(FS / "ranking.csv")
    P = J("progress.json")
    assert len(R) == 255 == P["spectra_done"] and R.spectrum.is_unique and P["audit_mismatches"] == 0
    for f in ("results", "twins"):
        assert len(list((FS / f).glob("*.json"))) == 255
    assert len(list((FS / "curves").glob("*.npz"))) == 255
    d = J("results/Fe_II.json")
    c = np.load(FS / "curves" / "Fe_II.npz")
    assert c["d160"].max() == pytest.approx(d["peak"], rel=1e-5) and d["window"][1] < 50000


def test_frozen_predictions_were_evaluated_once_as_written():
    P = J("prospective.json")
    assert P["P1_universal_frequency"]["passes"] == (P["P1_universal_frequency"]["p"] < .01 and P["P1_universal_frequency"]["share_of_other_frequencies_below"] >= .95)
    for k in ("P2_own_note_continues", "P3_more_than_clumping", "P4_isoelectronic_curves"):
        assert P[k]["passes"] == (P[k]["p"] < .01)
    q = P["P5_interference_amplitude"]
    assert q["passes"] == (q["p"] < .01 and q["partial_rank_correlation"] > 0 and .8 <= q["median_ratio"] <= 1.25)


def test_platinum_check_and_deep_runs_are_consistent():
    B = {r["spectrum"]: r for r in J("bumps.json")}
    assert min(B[n]["double"]["same_k"] for n in ("Pt_IV", "Pt_V", "Pt_VI", "Pt_VII", "Pt_VIII")) > .85
    R = pd.read_csv(FS / "ranking.csv").set_index("spectrum")
    for n, q in J("deep.json").items():
        if "cox" in q:
            assert R.exceed_cox[n] == q["cox"]["scan"] >= J(f"results/{n}.json")["nulls"]["cox"]["scan"] and R.trials_cox[n] == q["cox"]["trials"]


@needs_compiler
def test_deep_chunks_repeat_the_survey_counts():
    import fs_deep
    q = J("results/Pt_VIII.json")["nulls"]["cox"]
    assert q["trials"] == 20000 and fs_deep.chunk("Pt_VIII", "cox", 0) == {k: q[k] for k in ("scan", "own", "star", "invalid")}


def test_documents_quote_the_stored_numbers():
    text = (FS / "REPORT.md").read_text()
    R = pd.read_csv(FS / "ranking.csv")
    R = R[R.lines >= 200]
    assert len(R) == 242 and (R.verdict == "VALIDATED").sum() == 0 and (R.verdict == "CANDIDATE").sum() == 8
    assert ((R.p_cox < .05).sum(), (R.p_cox < .01).sum()) == (21, 9) and "21 of 242 spectra are below p = 0.05 and 9 below 0.01" in text
    O = {r["spectrum"]: r["p"] for r in J("checks/old_window.json")}
    assert [round(O[n], 3 if O[n] < .1 else 2) for n in ("Fe_II", "Co_I", "Cu_II", "Ag_II", "Co_II", "Ti_I")] == [.23, .066, .047, .041, .36, .21]
    for f in ("REPORT.md", "MANUSCRIPT.md"):
        t = (FS / f).read_text()
        assert not re.search(r"@[A-Z]+@", t)
        for g in re.findall(r"\]\(([^)#:]+)\)", t):
            assert (FS / g).exists(), g
