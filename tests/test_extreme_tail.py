"""Regression tests for validation/extreme_tail_20m."""

import shutil
import sys
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parents[1] / "validation" / "extreme_tail_20m"
sys.path.insert(0, str(HERE))
import etv  # noqa: E402
from analyze import cp_upper, sigma, summarize  # noqa: E402

needs_compiler = pytest.mark.skipif(shutil.which("g++") is None, reason="g++ not available")
DATA_SHA256 = "2303acc19fcfa13b611de521a316321db9f935e69a91bba52e7f1d047f997330"


@pytest.fixture(scope="module")
def res():
    lines = etv.load_lines()
    assert len(lines) == 9447
    return [etv.Resolution(lines, b) for b in etv.BINS]


def test_dataset_is_frozen():
    assert etv.sha256(etv.DATA) == DATA_SHA256
    assert etv.K_GRID[etv.K_REF_INDEX] == pytest.approx(31.3265306122449, abs=1e-12)


def test_acceptance_arithmetic_for_zero_exceedances():
    out = summarize(0, 20_000_000)
    assert out["p_add_one"] == pytest.approx(5.0e-8, rel=1e-6)
    assert out["sigma_add_one"] == pytest.approx(5.327, abs=5e-4)
    assert cp_upper(0, 20_000_000, 0.95) == pytest.approx(1 - 0.05 ** (1 / 20_000_000), rel=1e-9)
    assert out["cp95_sigma_one_sided"] == pytest.approx(5.12372, abs=5e-5)  # quoted as 5.123 (truncated)
    assert out["cp99_upper_one_sided"] > out["cp95_upper_one_sided"]
    assert sigma(0.5) == 0.0


def test_joint_null_keeps_canonical_marginals(res):
    joint = etv.JointPoisson(res)
    assert joint.atoms == 400
    for r, lam, starts in zip(res, joint.lam, joint.starts):
        assert np.allclose(np.add.reduceat(lam, starts), r.mu0, rtol=1e-12)
    for b in range(3):  # nested layers rebuild each resolution's intensity exactly
        cum = np.cumsum(joint.layers, axis=0)
        assert np.allclose(cum[joint.rank[b], np.arange(joint.atoms)], joint.lam[b], rtol=1e-12)


def test_joint_null_is_dependent_and_reproducible(res):
    joint = etv.JointPoisson(res)
    a = joint.draw(etv.rng_for(1, 3), 400)
    b = joint.draw(etv.rng_for(1, 3), 400)
    assert all(np.array_equal(x, y) for x, y in zip(a, b))
    totals = [x.sum(1) for x in a]
    assert np.corrcoef(totals[0], totals[2])[0, 1] > 0.9
    other = joint.draw(etv.rng_for(1, 4), 400)
    assert not np.array_equal(a[0], other[0])


@needs_compiler
def test_kernel_matches_canonical_scan(res):
    r = res[etv.BINS.index(etv.PRIMARY_BINS)]
    k_grid = etv.K_GRID[::25]
    scanner = etv.Scanner(r.ell, k_grid)
    rng = etv.rng_for(7, 999)
    Y = np.vstack([r.y, rng.poisson(r.mu0, size=(4, r.bins)), rng.poisson(rng.gamma(r.mu0 / 6, 6.0))])
    for double, tol in ((True, 2e-3), (False, 3e-3)):
        _, _, _, curves = scanner.scan(Y, r.baseline, double=double, curves=True)
        for y, got in zip(Y, curves):
            want = etv.canon.scan_k(r.ell, y, r.baseline, k_grid, etv.DEGREE)[0]["deltaD"].to_numpy()
            assert np.abs(got - want).max() < tol


@needs_compiler
def test_kernel_reproduces_observed_values(res):
    expected = {120: 355.7443010501305, 160: 315.7276606037285, 200: 259.17875676052677}
    for r in res:
        mx, arg, fixed = etv.Scanner(r.ell).scan(r.y, r.baseline, double=True)
        assert mx[0] == pytest.approx(expected[r.bins], abs=1e-6)
        assert arg[0] == etv.K_REF_INDEX
        assert fixed[0] == mx[0]


@needs_compiler
def test_interrupted_run_equals_uninterrupted(tmp_path):
    import json
    import subprocess

    def run(state, *extra):
        subprocess.run([sys.executable, str(HERE / "run_primary.py"), "--n", "12000", "--state", str(state),
                        *extra], check=True, capture_output=True, timeout=300)

    run(tmp_path / "a.npz", "--workers", "2")
    run(tmp_path / "b.npz", "--workers", "1", "--max-batches", "1")
    run(tmp_path / "b.npz", "--workers", "1")
    a, b = np.load(tmp_path / "a.npz"), np.load(tmp_path / "b.npz")
    assert json.loads(str(a["ledger"])) == json.loads(str(b["ledger"]))
    for key in ("exceed", "hist_max", "hist_argk"):
        assert np.array_equal(a[key], b[key])
