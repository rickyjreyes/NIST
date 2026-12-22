"""Regenerate all 20,000,000 primary null trials and keep (best k, max ΔD) jointly.

The validation run stored only one-dimensional histograms. Every batch is fully
determined by its seed, so this script draws the same trials again and accepts a
batch only if the SHA-256 of its 15,000 scan maxima equals the hash committed in
validation/extreme_tail_20m/artifacts/primary_batch_ledger.csv.gz. It produces no
new random trials. About 80 minutes on 4 cores; resumable (run it again).

Output: derived/null_plane.npz, counts[resolution, k index, ΔD bin of 1/8].
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import os
import signal
import time
from multiprocessing import get_context
from pathlib import Path

import numpy as np

from fe2 import DERIVED, VALIDATION, etv

EDGES = np.arange(0.0, 60.0 + 1 / 8, 1 / 8)
STREAM, BATCH, N_BATCH = 1, 5000, 4000
_W = {}


def init(res):
    signal.signal(signal.SIGINT, signal.SIG_IGN)
    os.nice(5)
    _W.update(res=res, joint=etv.JointPoisson(res), scan=[etv.Scanner(r.ell) for r in res])


def one(batch):
    ys = _W["joint"].draw(etv.rng_for(STREAM, batch), BATCH)
    M, A = np.empty((3, BATCH)), np.empty((3, BATCH), np.int32)
    for b, (r, sc, y) in enumerate(zip(_W["res"], _W["scan"], ys)):
        M[b], A[b], _ = sc.scan(y, r.baseline)
    sha = hashlib.sha256(np.ascontiguousarray(M, np.float32).tobytes()).hexdigest()
    cell = A.astype(np.int64) * (len(EDGES) - 1) + np.minimum((M * 8).astype(np.int64), len(EDGES) - 2)
    return batch, sha, [np.unique(c, return_counts=True) for c in cell]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=os.cpu_count())
    ap.add_argument("--state", type=Path, default=DERIVED / "null_plane_partial.npz")
    args = ap.parse_args()
    with gzip.open(VALIDATION / "artifacts" / "primary_batch_ledger.csv.gz", "rt") as fh:
        ledger = {int(r["batch"]): r["sha256_float32_maxima"] for r in csv.DictReader(fh)}
    counts = np.zeros((3, len(etv.K_GRID) * (len(EDGES) - 1)), np.int64)
    done = np.zeros(N_BATCH, bool)
    if args.state.exists():
        z = np.load(args.state)
        counts, done = z["counts"], z["done"]
    lines = etv.load_lines()
    res = [etv.Resolution(lines, b) for b in etv.BINS]
    todo, t0, last = np.flatnonzero(~done), time.time(), time.time()

    def save():
        tmp = args.state.with_suffix(".tmp.npz")
        np.savez_compressed(tmp, counts=counts, done=done)
        os.replace(tmp, args.state)

    with get_context("fork").Pool(args.workers, initializer=init, initargs=(res,)) as pool:
        for i, (batch, sha, cells) in enumerate(pool.imap_unordered(one, todo.tolist()), 1):
            if sha != ledger[batch]:
                raise SystemExit(f"batch {batch}: maxima differ from the validated run")
            for b, (c, n) in enumerate(cells):
                counts[b, c] += n
            done[batch] = True
            if time.time() - last > 60:
                save()
                last = time.time()
                print(f"{done.sum()}/{N_BATCH} batches, {(len(todo) - i) * (last - t0) / i / 60:.0f} min left", flush=True)
        pool.close()
        pool.join()
    save()

    # marginals must equal the committed one-dimensional histograms
    C = counts.reshape(3, len(etv.K_GRID), len(EDGES) - 1)
    with open(VALIDATION / "artifacts" / "primary_argmax_k_histogram.csv") as fh:
        argk = np.array([[int(r[f"count_{b}"]) for b in etv.BINS] for r in csv.DictReader(fh)]).T
    assert np.array_equal(C.sum(2), argk), "best-k marginal differs"
    quarter = C.sum(1).reshape(3, -1, 2).sum(2)
    with open(VALIDATION / "artifacts" / "primary_null_histogram.csv") as fh:
        for r in csv.DictReader(fh):
            j = int(round(float(r["deltaD_lo"]) * 4))
            assert [int(r[f"count_{b}"]) for b in etv.BINS] == quarter[:, j].tolist(), "ΔD marginal differs"
    assert (C.sum((1, 2)) == 20_000_000).all()
    np.savez_compressed(DERIVED / "null_plane.npz", counts=C.astype(np.int32), edges=EDGES, k=etv.K_GRID, bins=etv.BINS)
    args.state.unlink()
    print("ok: 4000/4000 batch hashes and both marginals match the validated run")


if __name__ == "__main__":
    main()
