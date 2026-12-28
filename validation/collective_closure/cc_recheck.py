"""The frequencies of all 807 lists with separate code and a safeguarded fit: python cc_recheck.py [workers] -> recheck.csv, results/recheck.json

The scan of the earlier studies takes full Newton steps. For very short lists it can diverge at low k and then returns large negative values."""
import json
import sys
from concurrent.futures import ProcessPoolExecutor

from cc_after import direct
from cc_law import CC, KG, NEAR, RES, np, pd
from pc_closure import scans
from pc_lists import lines


def one(job):
    name, group, ends = job
    x = lines(name, group)[0].wavenumber_cm.to_numpy(float)
    z = direct(x, KG, 0.)
    return float(KG[z.argmax()]), float(z.max()), z.astype(np.float32)


def main(workers=4):
    T, D = scans()
    D = D.astype(float)
    with ProcessPoolExecutor(workers) as ex:
        q = list(ex.map(one, zip(T.spectrum, T.set, T.R), chunksize=4))
    Z = np.array([v[2] for v in q], float)
    ok = np.isfinite(D)
    top = np.nanmax(D, 1)
    A = pd.DataFrame(dict(spectrum=T.spectrum, lines=T.N, k=T.k, k_separate=[v[0] for v in q], top=top, top_separate=[v[1] for v in q], diverged=((D < -1e-3 * top[:, None]) & ok).sum(1)))
    A["same"] = np.abs(np.log(A.k_separate / A.k)) < NEAR
    d = np.where(ok & (D > -1e-3 * top[:, None]), np.abs(Z - D), 0) / top[:, None]
    A["largest_difference"] = d.max(1)
    A.to_csv(CC / "recheck.csv", index=False, float_format="%.6g")
    o = dict(lists=len(A), same_k=int(A.same.sum()), with_divergence=int((A.diverged > 0).sum()), diverged_points=int(A.diverged.sum()), points=int(ok.sum()), diverged_and_other_k=A.spectrum[(A.diverged > 0) & ~A.same].tolist(), other_k=A.spectrum[~A.same].tolist(), median_largest_difference=float(A.largest_difference.median()))
    (RES / "recheck.json").write_text(json.dumps(o, indent=1) + "\n")
    print(json.dumps(o, indent=1))
    print(A[~A.same | (A.diverged > 0)].round(3).to_string())


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 4)
