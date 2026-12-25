"""The NIST line lists that no earlier study opened: python rest.py. Saves rest/raw/<ion>.csv.gz unchanged, with a manifest.

They complete the survey and are not part of any test: for 29 of them some lines were in this repository from the start, and 33 are ions beyond
uranium. The seven ions of the open predictions (scaling_law/predictions/open.csv) and Fe II beyond 50,000 per cm stay closed."""
import gzip
import hashlib
import json
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

PC = Path(__file__).resolve().parent
FS, SL, CT = (PC.parent / d for d in ("full_survey", "scaling_law", "curvature_torsion"))
RAW, MANIFEST = PC / "rest" / "raw", PC / "rest" / "manifest.json"


def wanted():
    H = pd.read_csv(FS / "holdings.csv", keep_default_na=False)
    H = H[H.label == H.element]
    n = H.spectrum.str.replace(" ", "_")
    done = set(pd.read_csv(FS / "inventory.csv").spectrum) | set(pd.read_csv(SL / "prospective.csv").spectrum) | set(pd.read_csv(CT / "unused" / "lists.csv").spectrum)
    closed = set(pd.read_csv(SL / "predictions" / "open.csv").ion)
    return dict(zip(n[~n.isin(done | closed)], H.lines[~n.isin(done | closed)]))


def main():
    sys.path.insert(0, str(FS))
    from fetch import URL
    RAW.mkdir(parents=True, exist_ok=True)
    M = json.loads(MANIFEST.read_text()) if MANIFEST.exists() else {}
    W = wanted()
    for n, c in W.items():
        if n in M:
            continue
        for t in range(4):
            r = subprocess.run(["curl", "-s", "-m", "100", URL.format(s=n.replace("_", "+"), lo="")], capture_output=True)
            if r.returncode == 0 and b"wn(cm-1)" in r.stdout[:600]:
                break
            time.sleep(4 * (t + 1))
        else:
            print("failed", n, r.returncode, len(r.stdout), flush=True)
            continue
        with open(RAW / f"{n}.csv.gz", "wb") as g, gzip.GzipFile(fileobj=g, mode="wb", mtime=0, filename="") as z:
            z.write(r.stdout)
        M[n] = dict(catalogued=int(c), bytes=len(r.stdout), sha256=hashlib.sha256(r.stdout).hexdigest(), retrieved=datetime.now(timezone.utc).isoformat(timespec="seconds"))
        MANIFEST.write_text(json.dumps(M, indent=1) + "\n")
        time.sleep(.5)
    print("have", len(M), "of", len(W))


if __name__ == "__main__":
    main()
