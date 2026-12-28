"""Download NIST line lists: python fetch.py [--all]. Saves data/raw/<ion>.csv.gz unchanged, with a manifest.

Without --all only the list of ions is printed. Fe II is asked for from 200 nm upwards only, so its reserved lines beyond 50,000 per cm are never requested.
"""
import csv
import gzip
import hashlib
import io
import json
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

FS = Path(__file__).resolve().parent
RAW = FS / "data" / "raw"
URL = ("https://physics.nist.gov/cgi-bin/ASD/lines1.pl?spectra={s}&limits_type=0&low_w={lo}&upp_w=&unit=1&submit=Retrieve+Data&de=0&format=2&line_out=0&remove_js=on&en_unit=0&output=0&bibrefs=1&page_size=15"
       "&show_obs_wl=1&show_calc_wl=1&show_wn=1&unc_out=1&order_out=0&max_low_enrg=&show_av=2&max_upp_enrg=&tsb_value=0&min_str=&A_out=0&intens_out=on&max_str=&allowed_out=1&forbid_out=1&min_accur=&min_intens=&conf_out=on&term_out=on&enrg_out=on&J_out=on")


def eligible():
    H = pd.read_csv(FS / "holdings.csv", keep_default_na=False)
    return H[(H.label == H.element) & (H.lines >= 200)].reset_index(drop=True)


def main():
    E = eligible()
    if "--all" not in sys.argv:
        return print(len(E), "ions:", ", ".join(E.spectrum))
    RAW.mkdir(parents=True, exist_ok=True)
    mf = FS / "data" / "manifest.json"
    M = json.loads(mf.read_text()) if mf.exists() else {}
    for i, v in E.iterrows():
        n = v.spectrum.replace(" ", "_")
        if n in M:
            continue
        u = URL.format(s=v.spectrum.replace(" ", "+"), lo=200 if n == "Fe_II" else "")
        for t in range(5):
            r = subprocess.run(["curl", "-s", "-m", "170", u], capture_output=True)
            if r.returncode == 0 and b"wl_" in r.stdout[:300]:
                break
            time.sleep(4 * (t + 1))
        else:
            print("failed", n, r.returncode, r.stdout[:200], flush=True)
            continue
        with open(RAW / f"{n}.csv.gz", "wb") as f, gzip.GzipFile(fileobj=f, mode="wb", mtime=0, filename="") as z:
            z.write(r.stdout)
        rows = sum(1 for q in csv.reader(io.StringIO(r.stdout.decode("utf-8", "replace"))) if q and not q[0].startswith(("obs_wl", "ritz_wl")))
        M[n] = dict(spectrum=v.spectrum, catalogued=int(v.lines), rows=rows, bytes=len(r.stdout), sha256=hashlib.sha256(r.stdout).hexdigest(), retrieved=datetime.now(timezone.utc).isoformat(timespec="seconds"), url=u)
        mf.write_text(json.dumps(M, indent=1) + "\n")
        if i % 20 == 0:
            print(i, n, v.lines, rows, flush=True)
        time.sleep(.5)
    print("done", len(M), "of", len(E))


if __name__ == "__main__":
    main()
