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
    report = {"batches": [], "canonical": []}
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
