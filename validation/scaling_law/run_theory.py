"""python run_theory.py [workers]: theory for every spectrum with labels. Finished ones are kept, so it can be stopped and restarted."""
import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"  # before numpy is loaded: several workers
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

import pandas as pd

from model import FS, TH, theory


def job(n):
    t = time.time()
    try:
        d = theory(n)
        return n, None if d is None else (len(d["x"]), len(d["table"]), float(d["share"]), float(d["covered"])), time.time() - t
    except Exception as e:  # reported, never hidden
        return n, f"{type(e).__name__}: {e}"[:150], time.time() - t


if __name__ == "__main__":
    N = pd.read_csv(FS / "inventory.csv").sort_values("usable").spectrum
    todo = [n for n in N if not (TH / f"{n}.npz").exists()]
    with ProcessPoolExecutor(int(sys.argv[1]) if len(sys.argv) > 1 else 3) as ex:
        for f in as_completed([ex.submit(job, n) for n in todo]):
            n, r, s = f.result()
            print(n, r, f"{s:.0f}s", flush=True)
    print("done", len(list(TH.glob("*.npz"))))
