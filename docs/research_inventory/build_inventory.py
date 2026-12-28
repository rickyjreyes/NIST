"""Read-only reconciliation of archived datasets; generates documentation only."""
import argparse
import csv
import json
import gzip
import hashlib
import math
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent
V = ROOT / "validation"

def read(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))

def load(path):
    return json.loads(path.read_text())

def write_csv(rows):
    import io
    buf = io.StringIO(newline="")
    writer = csv.DictWriter(buf, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return buf.getvalue()

def key(s):
    return s.replace(" ", "_")

def molecule_key(r):
    return "-".join(sorted((r["a"], r["b"])))

def main(check=False):
    outputs = {}
    def save(name, data):
        outputs[name] = data
    lists = read(V / "physical_closure/lists.csv")
    holdings = read(V / "full_survey/holdings.csv")
    spectra = read(V / "physical_closure/spectra.csv")
    seen = {r["spectrum"]: r for r in lists}
    assert len(seen) == len(lists)
    line_hashes = {}
    for source in ("full_survey/data", "scaling_law/prospective", "curvature_torsion/unused", "physical_closure/rest"):
        for s, meta in load(V / source / "manifest.json").items():
            assert s not in line_hashes
            file = V / source / "raw" / (s + ".csv.gz")
            assert hashlib.sha256(gzip.decompress(file.read_bytes())).hexdigest() == meta["sha256"], file
            line_hashes[s] = (source, meta["sha256"])
    assert set(line_hashes) == set(seen)
    levels = {}
    for source in ("curvature_torsion/levels", "physical_closure/levels", "collective_closure/blind"):
        for s, meta in load(V / source / "manifest.json").items():
            if " " in s:  # separate line-window receipt, not a level table
                continue
            assert s not in levels
            file = V / source / "raw" / (s + ".tsv.gz")
            assert hashlib.sha256(gzip.decompress(file.read_bytes())).hexdigest() == meta["sha256"], file
            levels[s] = (meta.get("rows", meta.get("levels")), source, meta["sha256"])
    atomic = []
    for r in holdings:
        s = key(r["spectrum"])
        l = seen.get(s, {})
        lev = levels.get(s, ("", "", ""))
        atomic.append(dict(spectrum=s, element=r["element"], Z=r["Z"], stage=r["stage"],
                           label=r["label"], catalogue_lines=r["lines"], cohort=l.get("set", ""),
                           archived_rows=l.get("rows", ""), usable_lines=l.get("usable", ""),
                           scanned=l.get("scanned", ""), archived_levels=lev[0], level_source=lev[1],
                           level_sha256=lev[2], line_source=line_hashes.get(s, ("",""))[0],
                           line_sha256=line_hashes.get(s, ("",""))[1]))
    existing = {r["spectrum"] for r in atomic}
    for s, lev in sorted(levels.items()):
        if s not in existing:
            atomic.append(dict(spectrum=s, element=s.split("_")[0], Z="", stage="", label="level-only",
                               catalogue_lines="", cohort="", archived_rows="", usable_lines="", scanned="",
                               archived_levels=lev[0], level_source=lev[1], level_sha256=lev[2], line_source=line_hashes.get(s, ("",""))[0],
                           line_sha256=line_hashes.get(s, ("",""))[1]))
    save("atomic_datasets.csv", write_csv(atomic))
    mol = defaultdict(lambda: dict(first_prediction=False, later_prediction=False,
                                  first_constants=False, later_constants=False, later_set=""))
    for folder, field in (("scale_relations", "first"), ("complete_results", "later")):
        for r in read(V / folder / "predictions.csv"):
            m = mol[molecule_key(r)]
            m[field + "_prediction"] = True
            if field == "later":
                m["later_set"] = r["set"]
        for r in read(V / folder / "molecules.csv"):
            mol[molecule_key(r)][field + "_constants"] = True
    molecules = [dict(molecule=k, **v) for k, v in sorted(mol.items())]
    save("molecular_datasets.csv", write_csv(molecules))
    registry = read(V / "complete_results/registry.csv")
    with gzip.open(V / "complete_results/all_pvalues_roles.csv.gz", "rt") as f:
        pvals = list(csv.DictReader(f))
    groups = {}
    for cohort in sorted({r["set"] for r in lists}):
        rs = [r for r in lists if r["set"] == cohort]
        groups[cohort] = dict(lists=len(rs), rows=sum(int(r["rows"]) for r in rs),
                              usable=sum(int(r["usable"]) for r in rs),
                              scanned=sum(r["scanned"] == "True" for r in rs))
    high = [load(p) for p in sorted((V / "high_precision/runs").glob("*.json"))]
    summary = dict(catalogue_entries=len(holdings), catalogue_lines=sum(int(r["lines"]) for r in holdings),
                   natural_catalogue_lines=sum(int(r["lines"]) for r in holdings if r["label"] == r["element"]),
                   natural_catalogue_entries=sum(r["label"] == r["element"] for r in holdings),
                   archived_line_lists=len(lists), archived_rows=sum(int(r["rows"]) for r in lists),
                   usable_lines=sum(int(r["usable"]) for r in lists), elements=len({r["element"] for r in lists}),
                   stage_values=len({r["charge"] for r in lists}), scanned=len(spectra),
                   stable=sum(r["steady"] == "True" for r in spectra),
                   scanned_elements=len({r["element"] for r in spectra}),
                   scanned_usable=sum(int(r["lines"]) for r in spectra),
                   pairs=math.comb(len(spectra), 2), level_tables=len(levels),
                   level_records=sum(v[0] for v in levels.values()),
                   union_natural_species=len(set(seen) | set(levels)),
                   catalogue_level_holdings=len(read(V / "physical_closure/levels/holdings.csv")),
                   catalogue_level_records=sum(int(r["levels"]) for r in read(V / "physical_closure/levels/holdings.csv")),
                   cohorts=groups, molecules_predicted=sum(r["first_prediction"] or r["later_prediction"] for r in molecules),
                   molecules_with_constants=sum(r["first_constants"] or r["later_constants"] for r in molecules),
                   molecules_missing_constants=sum(not(r["first_constants"] or r["later_constants"]) for r in molecules),
                   historical_p_entries=len(pvals), registry_statements=len(registry),
                   registry_families=len({r["family"] for r in registry}),
                   adequate_nulls=sum(r["null_adequate"] == "True" for r in registry),
                   high_precision_receipts=len(high), high_precision_draws=sum(r["trials"] for r in high),
                   full_survey_simulated_spectra=load(V / "full_survey/progress.json")["simulated_spectra"])
    save("coverage.json", json.dumps(summary, indent=2, sort_keys=True) + "\n")
    # Small deterministic SVGs, no additional dependency, no measured data invented.
    def svg(name, title, subtitle, labels, vals, color="#27678c"):
        w, h = 960, 120 + 22 * len(vals)
        maxv = max(vals)
        parts = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" role="img" aria-label="{title}">',
                 f'<rect width="{w}" height="{h}" fill="#ffffff"/>',
                 f'<text x="24" y="31" font-family="sans-serif" font-size="22" font-weight="bold" fill="#162a3b">{title}</text>',
                 f'<text x="24" y="55" font-family="sans-serif" font-size="13" fill="#334155">{subtitle}</text>']
        for i,(lab, val) in enumerate(zip(labels, vals)):
            y = 78 + 22*i
            parts += [f'<text x="24" y="{y+13}" font-family="sans-serif" font-size="12" fill="#162a3b">{lab}</text>',
                      f'<rect x="190" y="{y}" width="{600*val/maxv:.2f}" height="15" rx="2" fill="{color}"/>',
                      f'<text x="{200+600*val/maxv:.2f}" y="{y+13}" font-family="sans-serif" font-size="12" fill="#162a3b">{val:,}</text>']
        save(name, "\n".join(parts+["</svg>"])+"\n")
    totals=Counter()
    for r in holdings:
        totals[r["element"]] += int(r["lines"])
    tops=totals.most_common(25)
    svg("line_counts.svg", "Catalogue line records by element", "Top 25 of 110 elements; includes isotope catalogue entries.", [x[0] for x in tops], [x[1] for x in tops])
    bins=Counter(math.floor(float(r["k"])/10)*10 for r in spectra)
    b=sorted(bins)
    svg("frequency_counts.svg", "Detected log-frequency peaks", "807 scanned lists; maxima include unstable peaks and are not discoveries.", [f"{x} to {x+10}" for x in b], [bins[x] for x in b])
    bycharge=defaultdict(list)
    lookup={r["spectrum"]:r for r in spectra}
    for r in read(V / "complete_results/controls_ions.csv"):
        roman=r["spectrum"].split("_")[1]; d={"I":1,"V":5,"X":10,"L":50,"C":100,"D":500,"M":1000}; z=sum((-d[c] if i+1<len(roman) and d[c]<d[roman[i+1]] else d[c]) for i,c in enumerate(roman))-1
        a,b=float(r["k"]),float(r["k, all calculated lines"])
        bycharge[z].append(abs(b/a-1)<=0.03)
    charges=sorted(bycharge)
    svg("blind_charge.svg", "Blind ion predictions by charge", "Hits within 3%; labels show hits / number of ions; bars show percent rounded.", [f"+{q}: {sum(bycharge[q])}/{len(bycharge[q])}" for q in charges], [round(100*sum(bycharge[q])/len(bycharge[q])) for q in charges])
    for name,data in outputs.items():
        p=OUT/name
        if check:
            assert p.read_text()==data, f"Mismatch: {p}"
        else:
            p.write_text(data)
    print(json.dumps(summary,indent=2))
    print(f"{len(outputs)} generated documentation artifacts; {len(levels)} level and {len(line_hashes)} line hashes verified.")

if __name__ == "__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--check",action="store_true")
    main(ap.parse_args().check)
