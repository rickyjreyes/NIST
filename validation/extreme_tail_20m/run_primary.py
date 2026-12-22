"""Primary 20,000,000-trial Poisson null: checkpointed, resumable, parallel.

Batch i is fully determined by (ENTROPY, stream=1, i), so the result does not
depend on the number of workers or on how often the run was interrupted.

Resume: run the same command again. Finished batches are read from the state file.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import signal
import sys
import time
from multiprocessing import get_context

import numpy as np

import etv

STREAM = 1
BATCH = 5000
TOP = 50
MAX_EDGES = np.arange(0.0, 401.0, 0.25)   # histogram of the scan maximum
FIX_EDGES = np.arange(0.0, 100.05, 0.05)  # histogram of the value at k_ref
NEAR = 1.0                                # float64 recheck window below threshold

_W = {}


def setup():
    lines = etv.load_lines()
    res = [etv.Resolution(lines, b) for b in etv.BINS]
    obs = []
    for r in res:
        scan, best = etv.observed_canonical(r)
        assert abs(best["k_best"] - etv.K_REF) < 1e-9, "observed peak moved: frozen baseline violated"
        obs.append(best["deltaD"])
    return res, np.array(obs)


def init_worker(res, obs):
    signal.signal(signal.SIGINT, signal.SIG_IGN)
    signal.signal(signal.SIGTERM, signal.SIG_DFL)  # do not inherit the parent's handler
    _W.update(res=res, obs=obs, joint=etv.JointPoisson(res), scan=[etv.Scanner(r.ell) for r in res])


def canonical_value(r, y):
    scan, best, _ = etv.canon.scan_k(r.ell, y, r.baseline, etv.K_GRID, etv.DEGREE)
    return best["deltaD"], float(scan.deltaD.iloc[etv.K_REF_INDEX])


def run_batch(job):
    batch, size = job
    res, obs = _W["res"], _W["obs"]
    ys = _W["joint"].draw(etv.rng_for(STREAM, batch), size)
    M, A, F = np.empty((3, size)), np.empty((3, size), np.int32), np.empty((3, size))
    rechecked = 0
    for b, (r, sc, y) in enumerate(zip(res, _W["scan"], ys)):
        M[b], A[b], F[b] = sc.scan(y, r.baseline)
        # anything near or above the observed value (or non-finite) goes to canonical float64
        for t in np.flatnonzero(~(M[b] < obs.min() - NEAR)):
            M[b, t], F[b, t] = canonical_value(r, y[t])
            rechecked += 1
    assert np.isfinite(M).all() and np.isfinite(F).all()
    exceed = M >= obs[:, None]
    out = {
        "batch": batch, "size": size, "rechecked": rechecked,
        "exceed": exceed.sum(1), "exceed_fixed": (F >= obs[:, None]).sum(1),
        "any": int(exceed.any(0).sum()), "all": int(exceed.all(0).sum()),
        "any_min_obs": int((M >= obs.min()).any(0).sum()),
        "any_fixed": int((F >= obs[:, None]).any(0).sum()),
        "hist_max": np.stack([np.histogram(m, MAX_EDGES)[0] for m in M]),
        "hist_fix": np.stack([np.histogram(np.clip(f, 0, 99.999), FIX_EDGES)[0] for f in F]),
        "hist_argk": np.stack([np.bincount(a, minlength=len(etv.K_GRID)) for a in A]),
        "hist_union": np.histogram(M.max(0), MAX_EDGES)[0],
        "s1": M.sum(1), "s2": M @ M.T,
        "batch_max": M.max(1),
        "sha": hashlib.sha256(np.ascontiguousarray(M, np.float32).tobytes()).hexdigest(),
    }
    top = []
    for b in range(3):
        idx = np.argpartition(M[b], -TOP)[-TOP:] if size > TOP else np.arange(size)
        top.append([(float(M[b, t]), batch, int(t), int(A[b, t])) for t in idx])
    out["top"] = top
    return out


SUM_KEYS = ["exceed", "exceed_fixed", "any", "all", "any_min_obs", "any_fixed", "hist_max", "hist_fix",
            "hist_argk", "hist_union", "s1", "s2", "rechecked"]


def empty_state():
    nm, nf = len(MAX_EDGES) - 1, len(FIX_EDGES) - 1
    z = lambda *s: np.zeros(s, np.int64)
    return {"exceed": z(3), "exceed_fixed": z(3), "any": z(), "all": z(), "any_min_obs": z(), "any_fixed": z(),
            "hist_max": z(3, nm), "hist_fix": z(3, nf), "hist_argk": z(3, len(etv.K_GRID)), "hist_union": z(nm),
            "s1": np.zeros(3), "s2": np.zeros((3, 3)), "rechecked": z()}


def fingerprint(obs, n_total):
    return json.dumps({
        "data_sha256": etv.sha256(etv.DATA), "kernel_sha256": etv.sha256(etv.HERE / "kernel" / "scan_kernel.cpp"),
        "entropy": etv.ENTROPY, "stream": STREAM, "batch": BATCH, "n_total": n_total,
        "observed": [round(float(x), 9) for x in obs], "numpy": np.__version__,
    }, sort_keys=True)


def save(path, state, ledger, top, fp, seconds):
    tmp = path.with_suffix(".tmp.npz")
    np.savez_compressed(tmp, fingerprint=fp, seconds=seconds, ledger=json.dumps(ledger), top=json.dumps(top),
                        **state)
    os.replace(tmp, path)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=etv.N_PRIMARY)
    ap.add_argument("--workers", type=int, default=os.cpu_count())
    ap.add_argument("--state", default=str(etv.HERE / "checkpoints" / "primary_state.npz"))
    ap.add_argument("--max-batches", type=int, default=None, help="stop after this many new batches")
    ap.add_argument("--save-every", type=float, default=30.0, help="seconds between checkpoints")
    args = ap.parse_args()

    etv.build_kernel()
    res, obs = setup()
    path = etv.Path(args.state)
    path.parent.mkdir(parents=True, exist_ok=True)
    fp = fingerprint(obs, args.n)
    state, ledger, top, seconds = empty_state(), {}, [[], [], []], 0.0
    if path.exists():
        z = np.load(path, allow_pickle=False)
        if str(z["fingerprint"]) != fp:
            sys.exit(f"checkpoint {path} belongs to a different configuration; refusing to mix")
        state = {k: z[k] for k in SUM_KEYS}
        ledger, top, seconds = json.loads(str(z["ledger"])), json.loads(str(z["top"])), float(z["seconds"])

    jobs = [(i, min(BATCH, args.n - i * BATCH)) for i in range((args.n + BATCH - 1) // BATCH)]
    todo = [j for j in jobs if str(j[0]) not in ledger]
    if args.max_batches is not None:
        todo = todo[: args.max_batches]
    done = sum(v["size"] for v in ledger.values())
    print(f"[start] observed={obs.tolist()} done={done}/{args.n} batches_to_run={len(todo)}", flush=True)

    stop = []
    signal.signal(signal.SIGTERM, lambda *_: stop.append(1))
    signal.signal(signal.SIGINT, lambda *_: stop.append(1))
    t0 = last = time.time()
    new = 0
    with get_context("fork").Pool(args.workers, initializer=init_worker, initargs=(res, obs)) as pool:
        for out in pool.imap_unordered(run_batch, todo):
            for k in SUM_KEYS:
                state[k] = state[k] + out[k]
            ledger[str(out["batch"])] = {
                "size": out["size"], "sha256": out["sha"], "max": [round(float(v), 4) for v in out["batch_max"]],
                "exceed": out["exceed"].tolist(), "any": out["any"]}
            for b in range(3):
                top[b] = sorted(top[b] + [list(x) for x in out["top"][b]], key=lambda r: (-r[0], r[1], r[2]))[:TOP]
            new += out["size"]
            now = time.time()
            if now - last >= args.save_every or stop:
                save(path, state, ledger, top, fp, seconds + now - t0)
                last = now
                rate = new / (now - t0)
                print(f"[progress] {done + new}/{args.n} rate={rate:.0f}/s "
                      f"eta_min={(args.n - done - new) / rate / 60:.1f} exceed={state['exceed'].tolist()} "
                      f"any={int(state['any'])}", flush=True)
            if stop:
                break
        if not stop:
            pool.close()
            pool.join()
        save(path, state, ledger, top, fp, seconds + time.time() - t0)
    total = sum(v["size"] for v in ledger.values())
    status = "COMPLETE" if total == args.n else "INCOMPLETE (rerun the same command to resume)"
    print(f"[{status}] {total}/{args.n} exceed={state['exceed'].tolist()} any={int(state['any'])} "
          f"wall_seconds={seconds + time.time() - t0:.0f}", flush=True)


if __name__ == "__main__":
    main()
