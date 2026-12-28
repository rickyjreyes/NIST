"""The hand-made list of all statements with their p-values read from the result files: python cr_results.py -> results.csv, results/summary.json

p_local    the statement alone
p_search   after the searches inside the statement (frequencies, binnings, spectra), before other statements
p_global   Holm over all statements of this table whose null is adequate; p_global_by: Benjamini-Yekutieli, false discovery rate
sigma      one-sided normal, sigma = isf(p); a p at the limit of the simulation (no exceedance) is an upper limit, sigma a lower limit"""
import csv
import json
from pathlib import Path

import numpy as np
from scipy.stats import norm

CR = Path(__file__).resolve().parent
VAL = CR.parent
AUDIT = "branch agent/final-adversarial-stat-audit: FINAL_ADVERSARIAL_AUDIT.md"
_c = {}


def get(f, *path):
    f = str(f)
    d = _c.setdefault(f, json.loads((VAL / f).read_text()))
    for p in path:
        d = d[p] if isinstance(d, list) or p in d else next(v for k, v in d.items() if k.startswith(p + " "))
    return d


ROWS = []
DRAWS = (2000, 4000, 5000, 10000, 20000, 40000, 200000, 500000, 10 ** 6, 2 * 10 ** 7)  # numbers of simulations used anywhere: p = 1 / (n + 1) is a limit
AGAINST = {"E1 ", "E5 ", "E6 ", "E11", "E12", "E14", "E15", "E16", "N5 ", "W3 "}  # WCT quantity against chance; all other WCT statements are against conventional quantities


def add(group, study, kind, data, text, value, chance, p, search=1, null="", adequate=True, source="", floor=None, note=""):
    """kind: identity-free class of the statement. pattern: a recurrence exists; conventional; one pair; WCT; constant; relation"""
    floor = floor if floor is not None else any(abs(p * (n + 1) - 1) < 1e-6 for n in DRAWS)
    if text.startswith(("NC2 ", "C7 ")):  # controls of study 13 that test the geometry
        kind = "WCT against chance" if text[0] == "N" else "WCT against conventional"
    if kind == "WCT":
        kind = "WCT against chance" if text[:3] in AGAINST else "WCT against conventional"
    ROWS.append(dict(id=f"S{len(ROWS) + 1:03d}", group=group, study=study, kind=kind, data=data, statement=text, value=value, chance=chance, p_local=p, p_search=min(1., p * search) if not isinstance(search, tuple) else search[0], null=null, null_adequate=adequate, p_is_limit=bool(floor), source=source, note=note))


def e(group, study, kind, data, text, f, path, value="value", chance="chance", null="", **k):
    d = get(f, *path)
    add(group, study, kind, data, text, d.get(value), d.get(chance), d["p"], null=null, source=f"validation/{f}: {'/'.join(path)}", **k)


def fe():
    S = "extreme_tail_20m/artifacts/primary_results.json"
    P = "lines in independent positions"
    add("Fe II", "2025 result, 5,000 lists", "pattern", "examined", "peak at k = 31.33, 160 bins", 315.73, None, 1 / 5001, 1, P, False, "RESULTS.md", True)
    for b in (120, 160, 200):
        add("Fe II", "20 million lists", "pattern", "examined", f"peak at k = 31.33, {b} bins", None, None, get(S, "rows", f"scan_adjusted_bins{b}", "p_add_one"), 1, P, False, f"validation/{S}", True, "the null fails four checks of clumping")
    H = "high_precision/significance.json"
    add("Fe II", "20 million lists", "pattern", "examined", "the same, terms of the atom moved", None, None, get(H, "Fe_II", "models", "levels", "scan", "p"), 1, "moved terms", False, f"validation/{H}", True)
    T = VAL / "extreme_tail_20m" / "artifacts" / "significance_by_null.csv"
    N = {(r["null"], r["bins"], r["quantity"]): float(r["p_add_one"]) for r in csv.DictReader(open(T))}
    for k, t in dict(resmooth="baseline refitted", nb_h0="extra scatter per bin", nb_h1="extra scatter per bin, wave removed", multiplet="multiplets moved together", level_1000="levels moved by 1,000 per cm").items():
        add("Fe II", "other nulls, 1 million lists", "pattern", "examined", "peak at any k, any of 3 binnings", None, None, N[k, "any_of_3", "scan"], 1, t, False, "validation/extreme_tail_20m/artifacts/significance_by_null.csv", None)
    add("Fe II", "other nulls, 1 million lists", "pattern", "examined", "peak at any k, any of 3 binnings", None, None, N["complete_L0.05_s0.3", "any_of_3", "scan"], 1, "completeness varies by 30% over 0.05 in ln E", False, "validation/extreme_tail_20m/artifacts/significance_by_null.csv", False, "assumed size of the variation")
    add("Fe II", "clumped lines", "pattern", "examined", "excess at the fixed k = 31.33", None, None, get(H, "Fe_II", "models", "cox", "fixed", "p"), (min(1, 94 * get(H, "Fe_II", "models", "cox", "scan", "p")),), "clumped lines (first tuning: false alarms 12 to 23% at 5%)", False, f"validation/{H}", False, "k was chosen from the same list; search = all k and 94 spectra")
    add("Fe II", "clumped lines", "pattern", "examined", "peak at any k", None, None, get(H, "Fe_II", "models", "cox", "scan", "p"), 94, "clumped lines (first tuning: false alarms 12 to 23% at 5%)", False, f"validation/{H}", False)
    C = {r["spectrum"]: r for r in csv.DictReader(open(VAL / "full_survey" / "ranking.csv"))}
    add("Fe II", "survey, full list", "pattern", "examined", "peak at any k, clumps fitted without the peak", None, None, float(C["Fe_II"]["p_cox"]), 255, "clumped lines, corrected", True, "validation/full_survey/ranking.csv", False)
    add("Fe II", "survey, full list", "pattern", "examined", "excess at the k of its own peak", None, None, float(C["Fe_II"]["p_local"]), (min(1., 255 * float(C["Fe_II"]["p_cox"])),), "clumped lines, corrected", True, "validation/full_survey/ranking.csv", False, "k was chosen from the same list; search = all k and 255 spectra")
    e("Fe II", "Collective closure", "relation", "blind", "k continues beyond 50,000 per cm (N7)", "collective_closure/results/blind.json", ("endpoints", "N7"), null="exchanged")
    a = json.loads((CR / "author_protocols" / "output" / "independent_atomic_replication_v1_result.json").read_text())
    pr = next(csv.DictReader(open(CR / "author_protocols" / "output" / "independent_atomic_replication_v1_primary.csv")))
    add("Fe II, Kurucz", "Author's protocol V1", "pattern", "other catalogue", "excess at the frozen k = 31.33", float(pr["observed_deltaD"]), float(pr["null_mean"]), float(pr["empirical_p"]), 1, P, False, "validation/complete_results/author_protocols/output", True, f"passes by its own rule ({a.get('classification', 'PASS')}); the atom is the same")
    for q, t in (("K2 all lines", "the same with clumped lines"), ("K3 lines that NIST does not list", "the same, only lines missing in NIST")):
        d = get("complete_results/results/kurucz_clumped.json", q)
        add("Fe II, Kurucz", "This study", "pattern", "other catalogue", t, d["statistic"], None, d["p"], 1, "clumped lines, corrected", True, f"validation/complete_results/results/kurucz_clumped.json: {q}", False)
    q = CR / "author_protocols" / "output" / "resolution_invariant_v1_null_summary.csv"
    if q.exists():
        w = max(csv.DictReader(open(q)), key=lambda r: float(r["global_p"]))
        v = next(csv.DictReader(open(q.with_name("resolution_invariant_v1_verdict.csv"))))
        add("Fe II", "Author's protocol V2", "pattern", "examined", "highest peak at each of 10 bin numbers, largest p", float(w["observed_max_deltaD"]), None, float(w["global_p"]), 1, P, False, "validation/complete_results/author_protocols/output", None, f"verdict of the protocol: {v['classification']}")
    for t, p, s in (("Fe II, scan of all k, blocks of residuals", .0006, .0118), ("Co II, k = 30.2, scan of all k", .0002, .0118)):
        add("Fe II" if t[0] == "F" else "single spectra", "Author's final audit", "pattern", "examined", t, None, None, p, (s,), "Poisson-like and residual blocks", False, AUDIT, None, "author's verdict: conditional; held-out likelihood and 70% binning stability fail")
    return C


def single(C):
    H = "high_precision/significance.json"
    for s in ("Co_I", "Cu_II", "Ag_II", "Co_II", "Ti_I"):
        add("single spectra", "20 million lists", "pattern", "examined", f"{s.replace('_', ' ')}: peak at any k", None, None, get(H, s, "models", "cox", "scan", "p"), 94, "clumped lines (first tuning: false alarms 12 to 23% at 5%)", False, f"validation/{H}", False)
        add("single spectra", "survey", "pattern", "examined", f"{s.replace('_', ' ')}: peak at any k", None, None, float(C[s]["p_cox"]), 255, "clumped lines, corrected", True, "validation/full_survey/ranking.csv", False)
    add("single spectra", "survey", "pattern", "unseen list", "Pt VIII: peak at any k (smallest p of 255)", None, None, max(float(C["Pt_VIII"]["p_cox"]), 5e-8), 255, "clumped lines, corrected", False, "validation/full_survey/ranking.csv", True, "ordinary configuration groups explain it")
    add("single spectra", "survey", "pattern", "examined", "Zr I: peak at any k (second smallest)", None, None, float(C["Zr_I"]["p_cox"]), 255, "clumped lines, corrected", True, "validation/full_survey/ranking.csv", False, "cautious version of the null: p = 0.052 before any correction")
    d = get("atomic_signatures/controls.json", "new")
    add("many spectra, pattern", "Atomic signatures", "constant", "62 new spectra", "all have an excess at Fe II's k", None, None, d["fisher_p_at_kstar"], 1, "clumped lines (first tuning)", False, "validation/atomic_signatures/controls.json", False)
    add("many spectra, pattern", "Atomic signatures", "pattern", "25 best spectra", "at least one has a frequency of its own (Fisher)", None, None, get("atomic_signatures/summary.json", "fisher_T4"), 1, "clumped lines (first tuning)", False, "validation/atomic_signatures/summary.json", False)
    P = "full_survey/prospective.json"
    for k, t, kind in (("P1_universal_frequency", "one k for all spectra (P1)", "constant"), ("P2_own_note_continues", "own k seen again in unused lines (P2)", "pattern"), ("P3_more_than_clumping", "peaks stronger than clumps (P3)", "pattern"), ("P4_isoelectronic_curves", "ions with equal electrons have similar curves (P4)", "conventional"), ("P5_interference_amplitude", "calculated groups give the strength (P5)", "conventional"), ("P5b_which_spectra_are_coherent", "calculated groups tell which lists are coherent (P5b)", "conventional")):
        d = get(P, k)
        add("many spectra, pattern" if k < "P4" else "survey against theory", "survey", kind, "161 unseen lists", t, d.get("mean", d.get("mean_correlation", d.get("partial_rank_correlation"))), d.get("shuffled"), d["p"], 1, "clumped lines, corrected" if k < "P4" else "exchanged", True, f"validation/{P}: {k}")
    L = "configuration_selection/laws.json"
    add("many spectra, pattern", "Configuration", "relation", "32 spectra", "k follows the number of d electrons", None, None, get(L, "primary", "p_config"), 1, "exchanged configurations", True, f"validation/{L}", False)
    d = get("configuration_selection/blind_result.json", "laws")
    for k in ("L1", "L2"):
        add("many spectra, pattern", "Configuration", "relation", "blind", f"frozen law {k} for 15 spectra", d[k]["score"], d[k]["expected"], d[k]["p"], 1, "clumped lines (first tuning)", False, "validation/configuration_selection/blind_result.json", False)


def again(k, d):
    """p with more simulations, where 2,000 were too few to correct for all statements (cr_draws.py)"""
    q = get("complete_results/results/draws.json")
    return q[k]["p"] if k in q else d["p"]


def theory():
    A, B, X = "scaling_law/agreement.json", "scaling_law/prospective.json", "exchanged between lists"
    d = get(A, "obs vs labels")
    add("survey against theory", "Scaling law", "conventional", "examined", "198 lists: curve of the calculated groups", d["mean"], d["shuffled"], d["p"], 1, X, True, f"validation/{A}")
    for t, n in (("tier_a", "102 lists without lines of similar ions"), ("tier_b", "164 lists")):
        d = get(B, t, "match")
        add("lists unseen, first", "Scaling law", "conventional", "blind", f"{n}: curve of the calculated groups", d["mean"], d["shuffled"], d["p"], 1, X, True, f"validation/{B}: {t}")
    for k, t in (("WCT: 4 pi / ln(3/2) for all", "k = 4π/ln(3/2) = 31.0 for all"), ("scale invariance: one free k for all", "one free k for all"), ("harmonics of one free base frequency", "multiples of one base frequency"), ("coverage: k = c / range", "k follows the length of the list"), ("power law in Z", "power of Z"), ("power law in charge + 1", "power of the charge")):
        d = get(B, "laws", k)
        add("lists unseen, first", "Scaling law", {"WCT": "constant", "scale invariance": "constant"}.get(d["kind"], "relation"), "blind", t, d["gain"], 0., d["p"], 1, "clumped lines, corrected", True, f"validation/{B}: laws/{k}", False)
    U, G = "curvature_torsion/results/unused.json", "curvature_torsion/results/levels.json"
    for k, d in get(U, "endpoints").items():
        add("420 lists", "Curvature and torsion", "WCT", "blind", k, d["value"], d["reference"], again(k.split()[0], d), 1, "exchanged energies" if "chance" in k or "exchanged" in k else "signs, by number of electrons", True, f"validation/{U}")
    for k, d in get(U, "controls").items():
        add("420 lists", "Curvature and torsion", "conventional", "blind", k, d["value"], d["reference"], again(k.split()[0], d), 1, "control", True, f"validation/{U}")
    for k, d in get(G, "endpoints").items():
        add("neutral atoms", "Curvature and torsion", "WCT", "blind", k, d["value"], d["reference"], d["p"], 1, "signs, by number of electrons", True, f"validation/{G}")
    for k, d in get(G, "controls").items():
        add("neutral atoms", "Curvature and torsion", "conventional", "blind", k, d["value"], d["reference"], again(k.split()[0], d), 1, "control", True, f"validation/{G}")
    N = "complete_results/results/neutral.json"
    d = get(N, "dropped", "N4", "without Co, Ni, Pt")
    add("neutral atoms", "This study", "WCT", "examined", "N4 without Co, Ni and Pt", d["gain"], 0., d["p"], 1, "signs, by number of electrons", True, f"validation/{N}", False)
    d = get(N, "flexible", "linear and squared")
    add("neutral atoms", "This study", "WCT", "examined", "N4 when conventional quantities may enter squared", d["R2_with_geometry"], d["R2_conventional"], d["p"], 1, "signs, by number of electrons", True, f"validation/{N}", False)


def ions():
    F, H = "physical_closure/results/blind.json", "collective_closure/results/blind.json"
    kind = {"T3": "one pair", "T7": "conventional", "N5": "WCT", "N6": "constant"}
    for f, s, g in ((F, "Physical closure", "blind ions"), (H, "Collective closure", "blind ions")):
        for k, d in get(f, "endpoints").items():
            if not k.startswith("N7"):
                add(g, s, kind.get(k[:2], "conventional"), "blind", k, d.get("value"), d.get("chance"), d["p"], 1, "exchanged between sequences", True, f"validation/{f}")
    for r in ("calculated", "measured"):
        for q, t in (("correlation", "ln k follows ln(2π/ln q)"), ("within_3_percent", "k = 2π/ln q within 3%"), ("some_pair_and_n_up_to_5", "some pair with n up to 5 within 3%")):
            d = get("complete_results/results/ratio.json", r, q)
            add("examined ions", "This study", "one pair", "examined", f"556 ions, two largest groups, {r} energies: {t}" if q[0] != "s" else f"556 ions, {r} energies: {t}", d["value"], d["chance"], d["p"], 1, "exchanged between sequences", True, f"validation/complete_results/results/ratio.json: {r}/{q}", False)
    C, J = "physical_closure/results/closure.json", "complete_results/results/controls.json"
    for r, k in (("measured", "one pair"), ("Hartree-Fock", "one pair")):
        d = get(C, "rules", r, "pair rule, k within 3%")
        add("examined ions", "Physical closure", k, "examined", f"556 ions: one pair, {r} energies, k within 3%", d["value"], d["chance"], d["p"], 1, "exchanged between sequences", True, f"validation/{C}", False)
    for r in ("all calculated lines", "all groups", "one ratio, one whole number", "k = 2 pi / ln q"):
        for q in ("curve", "k within 3%"):
            for h in ("same shell", "neighbour"):
                if q in get(J, r):
                    d = get(J, r, q, h)
                    add("blind ions", "This study", "conventional" if "calculated" in r or "groups" in r else "one pair", "blind predictions, new control", f"88 ions, {r}: {q}, against ions of {'the same shell' if h[0] == 's' else 'one or two electrons more or less'}", d["value"], d["chance"], d["p"], 1, f"exchanged, {h}", True, f"validation/{J}", d["exceedances"] == 0)


def others():
    M, T, D = "scale_relations/results/molecules.json", "scale_relations/results/atoms.json", "collective_closure/results/domains.json"
    for k, d in get(M, "endpoints").items():
        add("molecules, first set", "Scale relations", "relation" if k[:2] in ("M7", "M8") else "conventional", "blind", k, d["value"], d.get("chance", 0.), d["p"], 1, "exchanged" if "chance" in d else "signs", True, f"validation/{M}")
    for k, d in get(T, "endpoints").items():
        if "p" in d:
            add("examined ions", "Scale relations", "relation", "examined", k, d["value"], d.get("chance"), d["p"], 1, "exchanged", True, f"validation/{T}")
    for k, d in get(D, "constants").items():
        add("constants in 807 lists", "Collective closure", "constant", "examined", k, d["value"], None, d["p"], 1, "shifted curves", True, f"validation/{D}", False)
    for k in ("GWTC", "CMS", "LHCb"):
        for n in ("cox", "clusters"):
            d = get(D, "likeness", k, n)
            add("other domains", "Collective closure", "relation", "examined", f"shape of the spectrum of {k} resembles atoms ({n})", None, d["mean"], d["p"], 1, "clumped lines", True, f"validation/{D}", False)


def new():
    f = "complete_results/results/blind.json"
    if (VAL / f).exists():
        for k, d in get(f, "endpoints").items():
            if "p" in d:
                kind = {"V4": "relation", "W1": "one pair", "W2": "one pair", "W3": "WCT", "W4": "WCT", "W5": "WCT"}.get(k[:2], "conventional")
                add("molecules, second set", "This study", kind, "blind", k, d["value"], d.get("chance", 0.), d["p"], 1, "exchanged within a class" if "chance" in d else "signs", True, f"validation/{f}")


def stepdown(p, by=False):
    p = np.asarray(p, float)
    m, o = len(p), np.argsort(p)
    q = np.empty(m)
    if by:
        c = np.sum(1 / np.arange(1, m + 1))
        q[o] = np.minimum(1, np.minimum.accumulate((p[o] * m * c / np.arange(1, m + 1))[::-1])[::-1])
    else:
        q[o] = np.minimum(1, np.maximum.accumulate(p[o] * np.arange(m, 0, -1)))
    return q


def main():
    C = fe()
    single(C), theory(), ions(), others(), new()
    ok = [r for r in ROWS if r["null_adequate"]]
    for r, g, b in zip(ok, stepdown([r["p_search"] for r in ok]), stepdown([r["p_search"] for r in ok], True)):
        r["p_global"], r["p_global_by"] = g, b
    sig = lambda p: round(float(norm.isf(p)), 2) if p is not None and 0 < p < 1 else None
    for r in ROWS:
        g = r.get("p_global")
        r["sigma_local"], r["sigma_global"] = sig(r["p_local"]), sig(g)
        r["verdict"] = "no valid p: null inadequate" if not r["null_adequate"] else "survives all corrections" if g <= .05 else "lost by correction" if r["p_local"] <= .05 else "not significant"
    cols = "id group study kind data statement value chance p_local sigma_local p_is_limit p_search p_global sigma_global p_global_by null null_adequate verdict note source".split()
    with open(CR / "results.csv", "w", newline="") as f:
        w = csv.DictWriter(f, cols, lineterminator="\n")
        w.writeheader()
        for r in ROWS:
            w.writerow({c: (f"{r[c]:.6g}" if isinstance(r.get(c), float) else r.get(c)) for c in cols})
    S = dict(statements=len(ROWS), adequate=len(ok), by_kind={})
    for k in sorted({r["kind"] for r in ROWS}):
        q = [r for r in ROWS if r["kind"] == k]
        S["by_kind"][k] = {v: sum(r["verdict"] == v for r in q) for v in ("survives all corrections", "lost by correction", "not significant", "no valid p: null inadequate")}
    S["survivors"] = [dict(id=r["id"], kind=r["kind"], statement=r["statement"], group=r["group"], p_global=r["p_global"]) for r in ok if r["p_global"] <= .05]
    (CR / "results" / "summary.json").write_text(json.dumps(S, indent=1, ensure_ascii=False) + "\n")
    print(json.dumps(S["by_kind"], indent=1), S["statements"], S["adequate"])
    for r in ok:
        if r["p_local"] <= .05:
            print(r["id"], r["kind"], "|", r["group"], "|", r["statement"][:90], "|", "%.2g %.2g" % (r["p_local"], r["p_global"]), r["verdict"])


if __name__ == "__main__":
    main()
