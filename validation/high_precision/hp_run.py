"""20,000,000 trials per species and null model: python hp_run.py [species ...] [--null cox levels poisson] [--n N]

Checkpointed and resumable. Batch b of species i and null j depends only on (ENTROPY, i, j, b).
Writes runs/<species>_<null>.json and .npz (raw exceedance counts of every batch, histograms).
"""
import argparse
import hashlib
import os
import time
from multiprocessing import get_context

from hp_engine import *  # noqa: F403

N = 20_000_000
SAVE = float(os.environ.get("HP_SAVE", 60))
AUDIT = 100  # every 100th batch is scanned at all frequencies
EDGES = np.append(np.arange(0, 2000, .5), np.inf)
_W = {}


def init(name, null):
    _W.update(t=Target(name), null=null, key=(TARGETS.index(name), NULLS.index(null)))


def batch(b):
    t, null = _W["t"], _W["null"]
    Y, base = t.draw(null, rng(*_W["key"], b), BATCH)
    m, f, hit, again, invalid = t.evaluate(Y, base)
    miss = -1
    if b % AUDIT == 0:
        D = t.full.scan(Y, base, double=True, curves=True)[3]
        D[~np.isfinite(D)] = -np.inf
        miss = int(((D.max(1) >= t.obs) != hit).sum())
    ok = ~invalid
    h = lambda v: np.histogram(np.clip(v[ok], 0, None), EDGES)[0]
    return b, [int(hit[ok].sum()), int((f[ok] >= t.obs_fixed).sum()), int(invalid.sum()), again, miss], h(m), h(f), float(m[ok].max()), hashlib.sha256(m.tobytes()).hexdigest()


def run(name, null, n, workers):
    out = HP / ("runs" if n == N else "state/short") / f"{name}_{null}.json"
    if out.exists():
        return
    st = HP / "state" / f"{name}_{null}_{n}.npz"
    out.parent.mkdir(parents=True, exist_ok=True), st.parent.mkdir(exist_ok=True)
    nb = n // BATCH
    assert nb * BATCH == n
    s = dict(raw=np.full((nb, 5), -9, np.int64), hm=np.zeros(len(EDGES) - 1, np.int64), hf=np.zeros(len(EDGES) - 1, np.int64), mx=np.zeros(()), sha=np.full(nb, "", "U64"), sec=np.zeros(()))
    if st.exists():
        s = dict(np.load(st))
    t = Target(name)
    todo = np.flatnonzero(s["raw"][:, 0] == -9).tolist()
    t0 = last = time.time()
    sec0 = float(s["sec"])

    def save():
        s["sec"] = np.array(sec0 + time.time() - t0)
        np.savez(st.with_suffix(".tmp.npz"), **s)
        os.replace(st.with_suffix(".tmp.npz"), st)

    with get_context("fork").Pool(workers, init, (name, null)) as pool:
        for b, c, hm, hf, mx, sha in pool.imap_unordered(batch, todo):
            s["raw"][b], s["sha"][b] = c, sha
            s["hm"] += hm
            s["hf"] += hf
            s["mx"] = np.maximum(s["mx"], mx)
            if time.time() - last > SAVE:
                save()
                last = time.time()
    save()
    raw = s["raw"]
    assert (raw[:, 0] >= 0).all()
    aud = raw[::AUDIT, 4]
    res = dict(species=name, null=null, k_reference=float(KG[t.iref]), k_best=t.kbest, observed_scan=t.obs, observed_fixed=t.obs_fixed, lines=len(t.x), cox=list(t.cox), level_shift_sd=SD,
               labelled_share=t.labelled, terms=t.terms - 1, trials=n, invalid=int(raw[:, 2].sum()), exceed_scan=int(raw[:, 0].sum()), exceed_fixed=int(raw[:, 1].sum()), rescanned=int(raw[:, 3].sum()),
               audited_trials=int(len(aud) * BATCH), audit_mismatches=int(aud.sum()), largest_null=float(s["mx"]), entropy=ENTROPY, key=[TARGETS.index(name), NULLS.index(null)], batch=BATCH,
               checksum=hashlib.sha256("".join(s["sha"]).encode()).hexdigest(), seconds=float(s["sec"]))
    np.savez_compressed(out.with_suffix(".npz"), exceed_scan=raw[:, 0].astype(np.int32), exceed_fixed=raw[:, 1].astype(np.int32), invalid=raw[:, 2].astype(np.int32), hist_scan=s["hm"], hist_fixed=s["hf"], edges=EDGES)
    out.write_text(json.dumps(res, indent=1) + "\n")
    print(name, null, {q: res[q] for q in ("exceed_scan", "exceed_fixed", "invalid", "audit_mismatches", "largest_null", "seconds")}, flush=True)


if __name__ == "__main__":
    a = argparse.ArgumentParser()
    a.add_argument("species", nargs="*", default=TARGETS)
    a.add_argument("--null", nargs="*", default=NULLS)
    a.add_argument("--n", type=int, default=N)
    a.add_argument("--workers", type=int, default=os.cpu_count())
    a = a.parse_args()
    lib()
    for q in a.null:
        for x in a.species or TARGETS:
            run(x, q, a.n, a.workers)
