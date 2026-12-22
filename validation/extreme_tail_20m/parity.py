"""Numerical parity: accelerated kernel vs the unchanged canonical float64 scanner,
and the preserved CuPy (GPU) artifacts vs the canonical CPU code.

No GPU is used or required by this script. The GPU evidence comes from the scan
curves committed under outputs/, which were produced by the CuPy script.
"""

from __future__ import annotations

import json
import platform
import subprocess
from multiprocessing import get_context

import numpy as np
import pandas as pd

import etv

OUT = etv.HERE / "artifacts"
STREAM = 7


def canon_curve(args):
    ell, y, baseline = args
    scan, best, _ = etv.canon.scan_k(ell, y, baseline, etv.K_GRID, etv.DEGREE)
    return scan.deltaD.to_numpy(), best["deltaD"], best["k_best"]


def main(n_null: int = 200, n_over: int = 40):
    OUT.mkdir(exist_ok=True)
    lines = etv.load_lines()
    res = [etv.Resolution(lines, b) for b in etv.BINS]
    joint = etv.JointPoisson(res)
    nulls = joint.draw(etv.rng_for(STREAM, 0), n_null)
    rows, report = [], {"kernel_vs_canonical": {}, "cupy_artifacts_vs_cpu": {}}

    with get_context("fork").Pool(4) as pool:
        for r, y_null in zip(res, nulls):
            # high-amplitude cases: overdispersed draws plus the observed data
            rng = etv.rng_for(STREAM, r.bins)
            y_over = rng.poisson(rng.gamma(r.mu0 / 6.0, 6.0, size=(n_over, r.bins))).astype(float)
            sets = {"poisson_null": y_null, "overdispersed": y_over, "observed": r.y[None, :]}
            scanner = etv.Scanner(r.ell)
            for name, Y in sets.items():
                ref = pool.map(canon_curve, [(r.ell, y, r.baseline) for y in Y])
                ref_curve = np.array([x[0] for x in ref])
                ref_max = np.array([x[1] for x in ref])
                ref_k = np.array([x[2] for x in ref])
                for precision, double in (("float32", False), ("float64", True)):
                    mx, arg, fx, cv = scanner.scan(Y, r.baseline, double=double, curves=True)
                    rows.append({
                        "bins": r.bins, "set": name, "precision": precision, "trials": len(Y),
                        "max_abs_diff_scan_max": float(np.abs(mx - ref_max).max()),
                        "max_abs_diff_full_curve": float(np.abs(cv - ref_curve).max()),
                        "max_abs_diff_at_k_ref": float(np.abs(fx - ref_curve[:, etv.K_REF_INDEX]).max()),
                        "argmax_k_mismatches": int(np.sum(np.abs(etv.K_GRID[arg] - ref_k) > 1e-9)),
                        # canonical value lost by picking the other k: ~0 means a tie
                        "largest_canonical_argmax_gap": float(np.max(ref_max - ref_curve[np.arange(len(Y)), arg])),
                        "largest_scan_max": float(ref_max.max()),
                    })
                    print(rows[-1], flush=True)

    for r in res:
        d = etv.ROOT / "outputs" / f"fe_ion2_{r.bins}"
        committed = pd.read_csv(d / "nist_scan_curve.csv")
        cpu, best = etv.observed_canonical(r)
        summary = json.loads((d / "nist_summary.json").read_text())
        report["cupy_artifacts_vs_cpu"][str(r.bins)] = {
            "engine_recorded": summary.get("engine"),
            "max_abs_diff_deltaD_over_2500_k": float(np.abs(committed.deltaD - cpu.deltaD).max()),
            "abs_diff_best_deltaD": float(abs(summary["best"]["deltaD"] - best["deltaD"])),
            "k_best_equal": bool(abs(summary["best"]["k_best"] - best["k_best"]) < 1e-12),
        }

    pd.DataFrame(rows).to_csv(OUT / "parity_kernel.csv", index=False)
    worst32 = max(x["max_abs_diff_scan_max"] for x in rows if x["precision"] == "float32")
    report["kernel_vs_canonical"] = {
        "trials_per_resolution": {"poisson_null": n_null, "overdispersed": n_over, "observed": 1},
        "worst_float32_scan_max_abs_diff": worst32,
        "worst_float32_curve_abs_diff": max(x["max_abs_diff_full_curve"] for x in rows if x["precision"] == "float32"),
        "total_argmax_mismatches": sum(x["argmax_k_mismatches"] for x in rows),
        "largest_canonical_argmax_gap": max(x["largest_canonical_argmax_gap"] for x in rows),
        # a different argmax counts as a failure only if it is not a tie (gap above 1e-3)
        "pass": bool(worst32 < 0.01 and max(x["largest_canonical_argmax_gap"] for x in rows) < 1e-3),
    }
    report["environment"] = {
        "python": platform.python_version(), "numpy": np.__version__,
        "compiler": subprocess.run(["g++", "--version"], capture_output=True, text=True).stdout.splitlines()[0],
        "gpu": "none available in this environment",
    }
    (OUT / "parity.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
