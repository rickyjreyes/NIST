"""Every p-value in the result files of all studies: python cr_harvest.py -> all_pvalues.csv.gz, results/harvest.json

A key counts as a p-value if it is "p" or starts with "p_", "p " or ends with "_p" or " p" and holds a number from 0 to 1. Nothing is selected or judged here."""
import csv
import gzip
import json
import re
from pathlib import Path

import pandas as pd
from scipy.stats import norm

CR = Path(__file__).resolve().parent
ROOT = CR.parents[1]
SKIP = {"node_modules", "raw", "cache", "__pycache__", "output"}
IS_P = re.compile(r"^(p|p[_ ].*|.*[_ ]p|.*p_add_one|.*p_value|pval.*|holm.*|empirical_p.*|p_\d+)$", re.I)
NOT = re.compile(r"power|predict|pair|period|param|p_bg|pearson_r|points|phase|peak$|per_", re.I)


def walk(d, path):
    if isinstance(d, dict):
        for k, v in d.items():
            yield from walk(v, path + [str(k)])
    elif isinstance(d, list):
        if len(d) <= 3000:
            for i, v in enumerate(d):
                yield from walk(v, path + [str(i)])
    elif isinstance(d, (int, float)) and not isinstance(d, bool) and path and IS_P.match(path[-1]) and not NOT.search(path[-1]) and 0 <= d <= 1:
        yield "/".join(path), d


def files():
    for top in (ROOT / "validation", ROOT / "tables_r", ROOT / "results", ROOT / "validation_r"):
        for f in sorted(top.rglob("*")) if top.exists() else []:
            if f.suffix in (".json", ".csv") and not SKIP & set(f.relative_to(ROOT).parts) and f.stat().st_size < 3e7 and (CR not in f.parents or f.parent.name == "results"):
                yield f


def main():
    n, count = 0, {}
    with gzip.GzipFile(CR / "all_pvalues.csv.gz", "wb", mtime=0) as raw:
        import io
        out = io.TextIOWrapper(raw, newline="")
        w = csv.writer(out)
        w.writerow(["file", "entry", "p", "sigma_one_sided"])
        for f in files():
            r = str(f.relative_to(ROOT))
            try:
                if f.suffix == ".json":
                    found = list(walk(json.loads(f.read_text()), []))
                else:
                    d = pd.read_csv(f, keep_default_na=False, low_memory=False)
                    cols = [c for c in d.columns if IS_P.match(str(c)) and not NOT.search(str(c))]
                    lab = d.columns[0] if len(d.columns) else None
                    found = [(f"{l}/{c}", v) for c in cols for l, v in zip(d[lab], pd.to_numeric(d[c], errors="coerce")) if 0 <= v <= 1]
            except (ValueError, pd.errors.ParserError):
                continue
            for e, p in found:
                w.writerow([r, e, f"{p:.6g}", f"{norm.isf(p):.3f}" if 0 < p < 1 else ""])
            if found:
                count[r] = len(found)
                n += len(found)
        out.flush()
    (CR / "results" / "harvest.json").write_text(json.dumps(dict(p_values=n, files=len(count), per_file=count), indent=1) + "\n")
    print(n, "values in", len(count), "files")


if __name__ == "__main__":
    main()
