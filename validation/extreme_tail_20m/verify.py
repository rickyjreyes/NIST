"""Independently re-run selected primary batches and compare with the ledger.

    python verify.py                 # 12 batches spread over the run
    python verify.py --batches 0 17  # specific batches
    python verify.py --canonical 30  # also re-scan 30 of the largest nulls with the canonical code

Byte-identical checksums need the same NumPy version, compiler and CPU family.
On other hardware compare the per-batch maxima (agreement to about 1e-3).
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json

import numpy as np

import etv
import run_primary as rp


def integrity():
    """Internal consistency of the final checkpoint, and agreement with every
    checkpoint snapshot that was committed while the run was still going."""
    import io
    import subprocess

    path = "validation/extreme_tail_20m/checkpoints/primary_state.npz"
    z = np.load(etv.ROOT / path, allow_pickle=False)
    ledger, fp = json.loads(str(z["ledger"])), json.loads(str(z["fingerprint"]))
    n = etv.N_PRIMARY
    checks = {
        "batch_ids_are_exactly_0_to_3999": sorted(map(int, ledger)) == list(range((n + rp.BATCH - 1) // rp.BATCH)),
        "trial_count_is_20000000": sum(v["size"] for v in ledger.values()) == n,
        "every_histogram_holds_all_trials": all(
            bool((z[k].sum(-1) == n).all()) for k in ("hist_max", "hist_fix", "hist_argk", "hist_union")),
        "exceedances_equal_ledger_sum": z["exceed"].tolist() == np.sum(
            [v["exceed"] for v in ledger.values()], axis=0).tolist(),
        "any_equals_ledger_sum": int(z["any"]) == sum(v["any"] for v in ledger.values()),
        "batch_checksums_all_distinct": len({v["sha256"] for v in ledger.values()}) == len(ledger),
        "data_checksum_matches": fp["data_sha256"] == etv.sha256(etv.DATA),
    }
    snapshots = []
    log = subprocess.run(["git", "log", "--format=%h", "--", path], cwd=etv.ROOT, capture_output=True,
                         text=True).stdout.split()
    for commit in reversed(log):
        blob = subprocess.run(["git", "show", f"{commit}:{path}"], cwd=etv.ROOT, capture_output=True).stdout
        old = json.loads(str(np.load(io.BytesIO(blob), allow_pickle=False)["ledger"]))
        snapshots.append({"commit": commit, "batches": len(old),
                          "all_entries_identical_in_final": all(ledger.get(k) == v for k, v in old.items())})
    checks["committed_snapshots_are_prefixes_of_final"] = all(
        x["all_entries_identical_in_final"] for x in snapshots)
    return {"checks": checks, "snapshots": snapshots, "run_kernel_sha256": fp["kernel_sha256"]}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--batches", type=int, nargs="*")
    ap.add_argument("--canonical", type=int, default=12)
    args = ap.parse_args()
    with gzip.open(etv.HERE / "artifacts" / "primary_batch_ledger.csv.gz", "rt") as f:
        ledger = {int(r["batch"]): r for r in csv.DictReader(f)}
    batches = args.batches or np.linspace(0, len(ledger) - 1, 12).astype(int).tolist()

    res, obs = rp.setup()
    rp.init_worker(res, obs)
    report = {"integrity": integrity(), "batches": [], "canonical": []}
    print(report["integrity"]["checks"], flush=True)
    for i in batches:
        out = rp.run_batch((i, int(ledger[i]["size"])))
        same = out["sha"] == ledger[i]["sha256_float32_maxima"]
        diff = max(abs(float(ledger[i][f"max_{b}"]) - out["batch_max"][j]) for j, b in enumerate(etv.BINS))
        report["batches"].append({"batch": i, "checksum_match": same, "max_abs_diff_of_maxima": float(diff)})
        print(report["batches"][-1], flush=True)

    # the largest null maxima, regenerated from seed and scanned by the unchanged canonical code
    import pandas as pd
    top = pd.read_csv(etv.HERE / "artifacts" / "primary_largest_maxima.csv")
    per_res = max(1, args.canonical // 3)
    joint = etv.JointPoisson(res)
    for b, (bins, r) in enumerate(zip(etv.BINS, res)):
        for row in top[top.bins == bins].head(per_res).itertuples():
            size = int(ledger[row.batch]["size"])
            y = joint.draw(etv.rng_for(rp.STREAM, row.batch), size)[b][row.trial]
            _, best, _ = etv.canon.scan_k(r.ell, y, r.baseline, etv.K_GRID, etv.DEGREE)
            report["canonical"].append({"bins": bins, "batch": row.batch, "trial": row.trial,
                                        "accelerated": row.scan_max, "canonical": best["deltaD"],
                                        "abs_diff": abs(row.scan_max - best["deltaD"])})
            print(report["canonical"][-1], flush=True)

    report["all_checksums_match"] = all(x["checksum_match"] for x in report["batches"])
    report["worst_canonical_abs_diff"] = max(x["abs_diff"] for x in report["canonical"])
    report["kernel_sha256"] = etv.sha256(etv.HERE / "kernel" / "scan_kernel.cpp")
    (etv.HERE / "artifacts" / "verify.json").write_text(json.dumps(report, indent=2) + "\n")
    print("all checksums match:", report["all_checksums_match"],
          "worst canonical diff:", report["worst_canonical_abs_diff"])


if __name__ == "__main__":
    main()
