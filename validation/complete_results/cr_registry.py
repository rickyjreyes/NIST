"""Registry of hypotheses: python cr_registry.py -> registry.csv, registry.json, all_pvalues_roles.csv.gz, results/roles.json

Every statement of cr_results.py with acceptance condition, status, data, number of independent units, null and its reason, statistic, local p with the uncertainty of the simulation, correction inside
its family and over all statements, sigma, power, and what it shares data with. Then every stored p-value of the repository gets a role, so that repeats are not counted as discoveries."""
import contextlib
import csv
import gzip
import io
import json
import re

import cr_results as T
from cr_results import CR, DRAWS, VAL, np, norm, stepdown
from scipy.stats import beta

# family: (question, acceptance, same data as)
FAMILY = {
    "F1": ("Does the Fe II line list carry a recurrence beyond clumped lines?", "p <= 0.05 with clumped lines, corrected for the spectra searched", "Fe II list"),
    "F2": ("Does the Fe II recurrence repeat in the Kurucz list?", "author's V1: p <= 0.05, positive excess, 500 lines; K2, K3: Holm <= 0.05 with clumped lines", "Fe II list (26% of the Kurucz lines are NIST lines, 86% join levels that NIST lists)"),
    "F3": ("Does any other single spectrum carry a recurrence beyond clumped lines?", "p <= 0.05 after correction for 255 spectra", "255 lists"),
    "F4": ("Do many spectra together share a frequency, or a rule for it?", "registered endpoint, p <= 0.05", "255 lists"),
    "F5": ("Do calculated or neighbouring conventional energies give the curve and k of line lists?", "registered endpoint, Holm <= 0.05", "255 lists, 420 lists, 88 ions"),
    "F6": ("Does one ratio of two energies and a whole number give k?", "within 3% more often than with exchanged energies, Holm <= 0.05", "88 ions, 556 ions"),
    "F7": ("Does the curvature-torsion quantity order energies or give k better than chance?", "registered endpoint, Holm <= 0.05", "420 lists, 88 ions"),
    "F8": ("Does the curvature-torsion quantity improve on conventional quantities?", "registered endpoint, Holm <= 0.05, conventional quantities given the same freedom", "420 lists, 52 neutral atoms"),
    "F9": ("Are k and curve carried from one system to another by the ratio of their energies?", "registered endpoint, Holm <= 0.05", "154 neighbouring ion pairs, 102 molecules"),
    "F10": ("Do calculated molecular constants give the curve and k of molecules?", "registered endpoint, Holm <= 0.05", "102 molecules"),
    "F11": ("The same on molecules opened after the freeze (V1 to V5)", "Holm over all new endpoints, K2 and K3 <= 0.05", "new molecules"),
    "F12": ("One pair of groups, and the WCT loop, on the new molecules (W1 to W5)", "Holm over all new endpoints, K2 and K3 <= 0.05; WCT-specific only if W3, W4 and W5 all pass", "new molecules"),
    "F13": ("Do constants or multiples of 9.7 connect the frequencies of the lists?", "Holm over the 15 constants <= 0.05", "807 lists, 88 ions, 255 lists"),
    "F14": ("Do atoms and other domains (GWTC, CMS, LHCb) have spectra of one shape?", "beats clumped lines, Holm <= 0.05", "one list for each domain"),
}
NULLS = [  # (start of the null's name, what it keeps and why)
    ("lines in independent positions", "smooth density only; real levels cluster, so this null is too narrow"), ("moved terms", "moves terms as blocks; breaks the clumps of multiplets"), ("baseline refitted", "independent lines, background fitted again"),
    ("extra scatter", "more scatter in each bin, no correlation between bins"), ("multiplets", "moves multiplets as blocks; their mutual order is lost"), ("levels moved", "moves levels by 1,000 per cm; keeps larger structure"), ("completeness", "a detection limit that varies with energy; strength assumed"),
    ("clumped lines, corrected", "keeps density and measured clumping, fitted without the peak; 5 to 8% false alarms at 5%"), ("clumped lines (first", "keeps density and clumping, but 12 to 23% false alarms at 5%"), ("clumped lines", "keeps density and measured clumping"),
    ("Poisson", "independent lines and shuffled blocks"), ("exchanged within a class", "gives a molecule the prediction of another of its class; keeps everything the class shares"), ("exchanged between sequences", "gives an ion the prediction of another isoelectronic sequence; whole sequences move together"),
    ("exchanged, same shell", "as before, only ions with the same open shell"), ("exchanged, neighbour", "as before, only ions with one or two electrons more or less"), ("exchanged configurations", "exchanges configurations between spectra"), ("exchanged energies", "keeps the arrays and exchanges their energies"),
    ("exchanged between lists", "gives a list the prediction of another"), ("exchanged", "gives a unit the prediction of another"), ("signs", "without an effect the difference is as often positive as negative; units of one group keep one sign"), ("control", "exchanged energies or signs, as in the tests it accompanies"), ("shifted curves", "stretches the k axis at random"),
]
POWER = {
    "F1": "95% for an amplitude of 0.41, 80% for 0.33 (fixed k)", "F2": "all lines: 80% for 0.125, 95% for 0.163; lines missing in NIST: 80% for 0.067", "F3": "not calculated for each spectrum", "F4": "P2: 90% if the frozen waves go on at half strength (full_survey); others not calculated",
    "F5": "not limiting: passed", "F6": "88 ions: about 7% hits needed to reach p = 0.05 alone; chance 3.4%", "F7": "not calculated", "F8": "not calculated", "F9": "not calculated", "F10": "not limiting: passed", "F11": "not limiting if as in the 102 molecules",
    "F12": "40 molecules: sees a loop that makes up 10% (W5), 20% (W3), 50% (W4) of the curve", "F13": "14 ions: mean cosine above about 0.45 needed (collective_closure); lists not calculated", "F14": "low: one list for each domain",
}


def family(r):
    g, k, s = r["group"], r["kind"], r["statement"]
    if g == "Fe II, Kurucz":
        return "F2"
    if g == "Fe II":
        return "F9" if k == "relation" else "F1"
    if g == "single spectra":
        return "F3"
    if g == "other domains":
        return "F14"
    if g == "molecules, second set":
        return "F12" if s[0] == "W" else "F11"
    if k == "constant":
        return "F4" if "for all" in s or "for one" in s or "base frequency" in s or s.startswith(("one k", "all have")) else "F13"
    if k == "WCT against chance" or s.startswith("NC2"):
        return "F7"
    if k == "WCT against conventional" or s.startswith("C7"):
        return "F8"
    if k == "one pair" or "ln q" in s:
        return "F6"
    if g == "molecules, first set":
        return "F9" if k == "relation" or s[:2] in ("M1", "M2") else "F10"
    if s[:2] in ("A1", "A2", "A3", "A4", "A5"):
        return "F9"
    if k == "conventional":
        return "F5"
    return "F4"


def units(r):
    g, s = r["group"], r["statement"]
    if m := re.match(r"(\d+) (ions|lists|spectra)", s):
        return f"{m[1]} {m[2]}" + (" in isoelectronic sequences" if m[2] == "ions" else "")
    if g in ("Fe II", "single spectra"):
        return "1 list"
    if g == "Fe II, Kurucz":
        return "1 list, not independent of NIST"
    if g == "blind ions":
        return "28 ions in isoelectronic sequences" if s.startswith("N") else "74 ions in isoelectronic sequences"
    if g == "examined ions":
        return "154 pairs of neighbouring ions"
    if g == "molecules, second set":
        return f"{T.get('complete_results/results/blind.json', 'endpoints', s)['n']} molecules"
    return {"neutral atoms": "52 atoms, grouped by electrons", "420 lists": "87 lists, grouped by electrons", "molecules, first set": "10 isotope pairs" if s[:2] in ("M1", "M2") else "102 molecules", "constants in 807 lists": "807 lists",
            "other domains": "1 list for each domain", "many spectra, pattern": "255 lists, fewer independent", "survey against theory": "lists of the survey, by sequence", "lists unseen, first": "161 lists"}.get(g, "")


def status(r):
    d = r["data"]
    if d == "blind predictions, new control":
        return "holdout; control chosen afterwards"
    if d == "examined":
        return "development"
    if d == "other catalogue":
        return "holdout, not independent"
    return "holdout, prediction frozen first" if r["group"] in ("blind ions", "molecules, second set") or "blind" in d or "unseen" in d else "development"


def simulation(p):
    """number of simulations and of exceedances from p = (r + 1) / (n + 1), 95% limits of the exceedance probability"""
    for n in DRAWS:
        r = p * (n + 1) - 1
        rounded = p == float(f"{p:.6g}")  # tables keep six digits
        t = max(1e-6, .51 * 10 ** (np.floor(np.log10(p)) - 5) * (n + 1)) if rounded else 1e-6
        if t < .05 and abs(r - round(r)) < t and round(r) >= 0:
            r = int(round(r))
            return n, r, float(beta.ppf(.025, r, n - r + 1)) if r else 0., float(beta.ppf(.975 if r else .95, r + 1, n - r)) if r < n else 1.
    return None, None, None, None


def main():
    with contextlib.redirect_stdout(io.StringIO()):
        T.main()
    R = T.ROWS
    for r in R:
        r["family"] = family(r)
        r["draws"], r["exceedances"], r["p_low"], r["p_high"] = simulation(r["p_local"])
    for f in FAMILY:
        q = [r for r in R if r["family"] == f and r["null_adequate"]]
        for r, p in zip(q, stepdown([r["p_search"] for r in q]) if q else []):
            r["p_family"] = float(p)
    out = []
    for r in R:
        f = r["family"]
        g, l = r.get("p_global"), r.get("p_family")
        out.append(dict(id=r["id"], family=f, prediction=r["statement"], acceptance=FAMILY[f][1], status=status(r), dataset=r["group"], study=r["study"], independent_units=units(r), null=r["null"], null_reason=next((t for n, t in NULLS if r["null"].startswith(n)), ""), null_adequate=r["null_adequate"],
                        value=r["value"], value_by_chance=r["chance"], p_local=r["p_local"], draws=r["draws"], exceedances=r["exceedances"], p_true_low=r["p_low"], p_true_high=r["p_high"], sigma_local=r["sigma_local"], sigma_is_lower_limit=r["exceedances"] == 0,
                        correction="Holm in the family; Holm over all statements" if r["null_adequate"] else "none: null inadequate", p_after_inner_search=r["p_search"], p_family=l, p_corrected=g, sigma_corrected=float(norm.isf(g)) if g is not None and 0 < g < 1 else None,
                        power=POWER[f], shares_data_with=FAMILY[f][2], wct_specific=r["kind"].startswith("WCT"), tests_what=r["kind"], verdict=r["verdict"], source=r["source"], note=r["note"]))
    with open(CR / "registry.csv", "w", newline="") as h:
        w = csv.DictWriter(h, list(out[0]), lineterminator="\n")
        w.writeheader()
        w.writerows({k: f"{v:.6g}" if isinstance(v, float) else v for k, v in o.items()} for o in out)
    F = {}
    for f, (q, a, d) in FAMILY.items():
        x = [o for o in out if o["family"] == f]
        ok = [o for o in x if o["null_adequate"]]
        F[f] = dict(question=q, acceptance=a, shares_data_with=d, statements=len(x), with_adequate_null=len(ok), smallest_p_family=min((o["p_family"] for o in ok), default=None), pass_in_family=[o["id"] for o in ok if o["p_family"] <= .05], pass_over_all=[o["id"] for o in ok if o["p_corrected"] <= .05])
    (CR / "registry.json").write_text(json.dumps(dict(families=F, statements=out), indent=1, ensure_ascii=False, default=lambda v: v.item()) + "\n")
    for f, v in F.items():
        print(f, v["statements"], v["with_adequate_null"], v["smallest_p_family"], v["pass_in_family"], v["pass_over_all"])
    roles(len(R))


def roles(used):
    """one role for every stored p-value. Order of the rules matters: the first that fits counts.
    A simulated p-value takes few values, so equal numbers alone prove nothing: a copy has the same number for the same spectrum, or in the csv and json file of one table."""
    with gzip.open(CR / "all_pvalues.csv.gz", "rt") as f:
        A = list(csv.DictReader(f))
    names = re.compile(r"(?:^|/|_)([A-Z][a-z]?)[_ ]([IVXL]+)(?=/|$|\.json)")
    rows, count, seen, floor = {}, {}, set(), {f"{1 / (n + 1):.4g}" for n in DRAWS} | {"1"}
    for a in A:
        p, e = float(a["p"]), a["entry"]
        v, m = f"{p:.4g}", names.search(e) or names.search(a["file"])
        spectrum = f"{m[1]} {m[2]}" if m else None
        if not m and a["file"].endswith(".csv") and (m := re.match(r"^(\d+)/", e)):
            if a["file"] not in rows:
                with open(VAL.parent / a["file"], newline="") as f:
                    rows[a["file"]] = [r.get("spectrum", "").replace("_", " ") for r in csv.DictReader(f)]
            q = rows[a["file"]]
            spectrum = next((q[i] for i in (int(m[1]) - 1,) if 0 <= i < len(q)), None) or None
        key = (spectrum or re.sub(r"\.\w+$", "", a["file"]), v)
        if re.search(r"holm|_by\b|fdr|corrected|adjust|bonf", e, re.I):
            role = "corrected copy of another p-value"
        elif v not in floor and key in seen and (spectrum or a["file"].endswith(".json")):
            role = "same number stored again"
        elif spectrum:
            role = "one spectrum of a survey"
        elif v in floor:
            role = "at the limit of the simulation, or 1"
        else:
            role = "endpoint, control, setting or part of a statement"
        v = key
        seen.add(v)
        a["role"] = role
        count[role] = count.get(role, 0) + 1
    with gzip.GzipFile(CR / "all_pvalues_roles.csv.gz", "wb", mtime=0) as g:
        h = io.TextIOWrapper(g, newline="")
        w = csv.DictWriter(h, list(A[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(A)
        h.flush()
    P = np.array([float(a["p"]) for a in A])
    o = dict(stored=len(A), roles=dict(sorted(count.items(), key=lambda q: -q[1])), below_0_05=int((P <= .05).sum()), registry=used)
    (CR / "results" / "roles.json").write_text(json.dumps(o, indent=1) + "\n")
    print(json.dumps(o, indent=1))


if __name__ == "__main__":
    main()
