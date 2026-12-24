"""Comparative tests of PROTOCOL.md sections 2, 5, 6 and 7: python hp_compare.py <section ...>  (writes compare/<section>.json)

Sections: adequacy settings size topology selection completeness proxies pair leaderboard across
"""
import os
import re
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

import pandas as pd

from hp_engine import *  # noqa: F403
from config import SHELL, bare, d_count, describe, mult, num
from core import EV, Battery, cox160, fit, phase_at, phi_of, tune_cox
from followup import outer
from relations import holm
from run import ionization

OUT = HP / "compare"
WORKERS = int(os.environ.get("HP_WORKERS", os.cpu_count()))
INFO = ionization()
SECTIONS = "adequacy settings size topology selection completeness proxies pair leaderboard across".split()
stream = lambda sec, name, *k: rng(100 + SECTIONS.index(sec), int.from_bytes(name.encode(), "big"), *k)
p_of = lambda r, n: (r + 1) / (n + 1)


def write(sec, x):
    OUT.mkdir(exist_ok=True)
    (OUT / f"{sec}.json").write_text(json.dumps(x, indent=1) + "\n")


def pmap(f, jobs, keep=None):
    """keep: file name in state/ for finished jobs, so that a long section goes on where it was stopped. Every job has its own random stream."""
    if keep is None:
        with ProcessPoolExecutor(WORKERS) as ex:
            return list(ex.map(f, jobs))
    p, done = HP / "state" / f"{keep}.jsonl", {}
    if p.exists():
        done = {json.dumps(j): x for j, x in (json.loads(q) for q in p.read_text().splitlines() if q.endswith("]"))}
    with ProcessPoolExecutor(WORKERS) as ex, p.open("a") as h:
        for q in as_completed([ex.submit(kept, f, j) for j in jobs if json.dumps(j) not in done]):
            j, x = q.result()
            done[json.dumps(j)] = x
            h.write(json.dumps([j, x]) + "\n")
            h.flush()
    return [done[json.dumps(j)] for j in jobs]


def kept(f, j):
    return j, f(j)


def full(t, Y, B_=None):
    D = t.full.scan(Y, etv.baseline_of(Y) if B_ is None else B_, double=True, curves=True)[3]
    D[~np.isfinite(D)] = -np.inf
    return D


def count(t, draw, n, size=2000):
    """Exceedances of n trials of draw(T, i)."""
    s = f = 0
    for i in range(n // size):
        Y, base = draw(size, i)
        _, at, hit, _, bad = t.evaluate(Y, base)
        s += int((hit | bad).sum())
        f += int(((at >= t.obs_fixed) | bad).sum())
    return s, f


# ------------------------------------------------------------------- adequacy
def summary_stats(Y, base, t, D):
    _, _, m0, m1, _ = fit(Y, base, t.r.ell, t.k)
    m0, m1 = np.maximum(m0, 1e-9), np.maximum(m1, 1e-9)
    e = (Y - m1) / np.sqrt(m1)
    e = e - e.mean(1, keepdims=True)
    far = np.abs(KG - t.k) >= 2.9
    out = dict(dispersion_base=((Y - m0) ** 2 / m0).sum(1) / (B - 2), dispersion_harmonic=((Y - m1) ** 2 / m1).sum(1) / (B - 4))
    for q in (1, 2, 3):
        out[f"acf_lag{q}"] = (e[:, q:] * e[:, :-q]).sum(1) / (e ** 2).sum(1)
    for a, b in ((.5, 8), (8, 20), (20, 45), (45, 80.01)):
        out[f"median_dD_{a:g}_{min(b, 80):g}"] = np.median(D[:, far & (KG >= a) & (KG < b)], 1)
    out["largest_other_dD"] = D[:, far].max(1)
    return out


def adequacy_job(a):
    name, null = a
    t, S = Target(name), []
    for i in range(4):
        Y, base = t.draw(null, stream("adequacy", name, NULLS.index(null), i), 500)
        S.append(summary_stats(Y, base, t, full(t, Y, base)))
    o = summary_stats(t.r.y[None], t.r.baseline, t, t.curve[None])
    rows = {}
    for q in o:
        lo, md, hi = np.quantile(np.concatenate([s[q] for s in S]), [.025, .5, .975])
        rows[q] = dict(observed=float(o[q][0]), median=float(md), lo=float(lo), hi=float(hi), ok=bool(lo <= o[q][0] <= hi))
    n = sum(v["ok"] for v in rows.values())
    return dict(species=name, null=null, passed=n, of=len(rows), adequate=n >= 9, statistics=rows)


def adequacy():
    r = pmap(adequacy_job, [(n, q) for n in TARGETS for q in NULLS])
    write("adequacy", r)
    for v in r:
        print(v["species"], v["null"], v["passed"], v["adequate"], [q for q, w in v["statistics"].items() if not w["ok"]])


# ------------------------------------------------------- other Cox settings
def tops(name):
    p = SIG / "results" / f"{name}.json"
    if p.exists():
        return [q[1:] for q in json.loads(p.read_text())["cox_settings"]]
    t = Target(name)
    return [list(q[1:]) for q in tune_cox(t.S, t.k)]


def settings_job(a):
    name, i, c, part = a
    t = Target(name)
    return name, i, c, count(t, lambda T, b: t.draw(tuple(c), stream("settings", name, i, part, b), T), 100_000, 5000)


def settings():
    jobs = [(n, i, c, p) for n, q in zip(TARGETS, pmap(tops, TARGETS)) for i, c in enumerate(q) if i for p in range(10)]
    out = {}
    for n, i, c, (s, f) in pmap(settings_job, jobs, "settings"):
        v = out.setdefault(n, {}).setdefault(str(i), dict(s=c[0], L=c[1], trials=0, exceed_scan=0, exceed_fixed=0))
        v["trials"] += 100_000
        v["exceed_scan"] += s
        v["exceed_fixed"] += f
    write("settings", out)
    for n, v in out.items():
        print(n, [(round(q["s"], 2), q["L"], q["exceed_scan"] / q["trials"], q["exceed_fixed"] / q["trials"]) for q in v.values()])


# --------------------------------------------------------------- matched size
def size_job(a):
    name, n, blocks = a
    t, N0 = Target(name), 1000
    N = len(t.x)
    g = stream("size", name, n, int(blocks))
    if blocks:
        b = np.clip(np.searchsorted(t.r.edges, np.log(t.x), "right") - 1, 0, B - 1)
        M = np.zeros((t.S.n_mult, B))
        np.add.at(M, (t.S.mult_id, b), 1)
        sz, Y = M.sum(1), np.empty((N0, B))
        for i in range(N0):
            o = g.permutation(len(M))
            Y[i] = M[o[: np.searchsorted(np.cumsum(sz[o]), n) + 1]].sum(0)
    else:
        Y = g.multivariate_hypergeometric(t.r.y.astype(int), n, size=N0, method="marginals").astype(float)
    D = full(t, Y)
    m, k = D.max(1), KG[D.argmax(1)]
    out = dict(species=name, lines=N, n=n, multiplets=blocks, median_peak=float(np.median(m)), q16=float(np.quantile(m, .16)), q84=float(np.quantile(m, .84)), median_at_k=float(np.median(D[:, t.iref])),
               stays=float((np.abs(k - t.k) <= 1).mean()))
    if not blocks:
        s, L = t.cox
        for lab, f in (("cox", lambda i: (lambda Y: (Y, etv.baseline_of(Y)))(cox(t.S.envelope * n / N, t.S.cell, stream("size", name, n, 2, i), 2000, s, L))),
                       ("poisson", lambda i: (stream("size", name, n, 3, i).poisson(t.r.mu0 * n / N, (2000, B)).astype(float), t.r.baseline * n / N))):
            z = np.concatenate([t.evaluate(*f(i))[0] for i in range(10)])
            p = ((z[None] >= m[:, None]).sum(1) + 1) / (len(z) + 1)
            out[f"p_{lab}_median"] = float(np.median(p))
            out[f"p_{lab}_q16"], out[f"p_{lab}_q84"] = np.quantile(p, [.16, .84]).tolist()
    return out


def size():
    n = {x: len(lines_of(x)) for x in names()}
    fe = [("Fe_II", n[x], b) for x in TARGETS[1:] for b in (False, True)]
    al = [(x, m, False) for m in (300, 1000, 1871) for x in n if n[x] >= m]
    r = pmap(size_job, fe + al)
    write("size", dict(fe_at_target_sizes=r[: len(fe)], all_at_common_sizes=r[len(fe):]))
    for v in r[: len(fe)]:
        print({q: (round(w, 4) if isinstance(w, float) else w) for q, w in v.items()})
    for m in (300, 1000, 1871):
        q = [v for v in r[len(fe):] if v["n"] == m]
        for key, sgn in (("median_peak", -1), ("p_cox_median", 1), ("p_poisson_median", 1)):
            o = sorted(q, key=lambda v: sgn * v[key])
            print(m, len(q), key, "Fe II rank", [v["species"] for v in o].index("Fe_II") + 1, [(v["species"], round(v[key], 4), round(v["stays"], 2)) for v in o[:7]])


# ------------------------------------------------------------------- topology
def topology_job(a):
    name, kind, part = a
    t = Target(name)
    if kind == "arrays":
        ids = pd.factorize(pd.Series([f"{bare(p)}>{bare(q)}" for p, q in zip(t.lines["conf_i"].fillna(""), t.lines["conf_k"].fillna(""))]))[0]
        l = pd.Series(np.log(t.x))
        mu, sd = l.groupby(ids).transform("mean").to_numpy(), l.groupby(ids).transform("std").fillna(0).to_numpy()
        keep, s, f = [], 0, 0
        for i in range(25):
            z = mu + sd * stream("topology", name, 9, part, i).standard_normal((1000, len(l)))
            e = np.floor((z - t.r.edges[0]) / (t.r.edges[-1] - t.r.edges[0]) * B).astype(int)
            ok = (e >= 0) & (e < B)
            Y = np.bincount((np.where(ok, e, B) + (B + 1) * np.arange(1000)[:, None]).ravel(), minlength=1000 * (B + 1)).reshape(1000, B + 1)[:, :B].astype(float)
            _, at, hit, _, bad = t.evaluate(Y, etv.baseline_of(Y))
            s, f = s + int((hit | bad).sum()), f + int(((at >= t.obs_fixed) | bad).sum())
            keep.append(at)
        return name, kind, 25_000, s, f, float(np.median(np.concatenate(keep)) / t.obs_fixed)
    sd = 500.0 if kind == "terms_500" else 2000.0
    if kind == "configurations_2000":
        c = lambda q: (t.lines[q].fillna("").astype(str).str.strip()).to_numpy()
        t._terms(c("conf_i") + "|", c("conf_k") + "|")
    keep, s, f, n = [], 0, 0, 100_000
    for i in range(n // 2000):
        sh = stream("topology", name, ["terms_500", "terms_2000", "configurations_2000"].index(kind), part, i).normal(0, sd, (2000, t.terms))
        sh[:, -1] = 0
        Y = t.shifted(sh)
        _, at, hit, _, bad = t.evaluate(Y, etv.baseline_of(Y))
        s, f = s + int((hit | bad).sum()), f + int(((at >= t.obs_fixed) | bad).sum())
        keep.append(at)
    return name, kind, n, s, f, float(np.median(np.concatenate(keep)) / t.obs_fixed)


def topology():
    jobs = [(n, k, p) for n in TARGETS for k in ("terms_500", "terms_2000", "configurations_2000", "arrays") for p in range(4 if k == "arrays" else 10)]
    out = {}
    for n, k, T, s, f, r in pmap(topology_job, jobs):
        v = out.setdefault(n, {}).setdefault(k, dict(trials=0, exceed_scan=0, exceed_fixed=0, kept=[]))
        v["trials"] += T
        v["exceed_scan"] += s
        v["exceed_fixed"] += f
        v["kept"].append(r)
    for n, v in out.items():
        for k, w in v.items():
            w["median_share_of_note_kept"] = float(np.mean(w.pop("kept")))
            print(n, k, {q: round(x, 4) for q, x in w.items()})
    write("topology", out)


# ------------------------------------------------------------ level pair rules
def jnum(j):
    m = re.fullmatch(r"(\d+)(?:/(\d+))?", str(j).strip())
    return float(m[1]) / float(m[2] or 1) if m else np.nan


def level_pairs(L, r):
    """Energies, and pair masks inside the fitted range: any, parity-changing, E1-allowed; and the listed pairs."""
    a, b = num(L["Ei(cm-1)"]), num(L["Ek(cm-1)"])
    x = L["wavenumber_cm"].to_numpy(float)
    ok = np.isfinite(a) & np.isfinite(b) & (np.abs(np.abs(b - a) - x) < 5)
    lev = {}
    for e, t, j in ((a, "term_i", "J_i"), (b, "term_k", "J_k")):
        for p, q, w in zip(e[ok], L[t].astype(str).str.strip()[ok], L[j][ok]):
            lev[round(float(p), 3)] = (q.endswith("*"), jnum(w))
    E = np.array(sorted(lev))
    if len(E) < 3:
        return None
    odd, J = np.array([lev[e][0] for e in E]), np.array([lev[e][1] for e in E])
    I, K = np.triu_indices(len(E), 1)
    d = E[K] - E[I]
    w = (d >= np.exp(r.edges[0])) & (d <= np.exp(r.edges[-1])) & (d <= 50000)
    I, K, d = I[w], K[w], d[w]
    par = odd[I] != odd[K]
    e1 = par & (np.abs(J[I] - J[K]) <= 1) & (J[I] + J[K] > 0)
    code = {e: i for i, e in enumerate(E)}
    lst = {tuple(sorted((code[round(float(p), 3)], code[round(float(q), 3)]))) for p, q in zip(a[ok], b[ok])}
    listed = np.array([(i, k) in lst for i, k in zip(I, K)], bool)
    return dict(levels=len(E), d=d, parity=par, e1=e1, listed=listed, with_levels=float(ok.mean()))


def selection_job(name):
    t = Target(name)
    q = level_pairs(t.lines, t.r)
    out = dict(species=name, lines=len(t.x), levels=q["levels"], with_levels=q["with_levels"], observed_at_k=t.obs_fixed, sets={})
    b = np.clip(np.searchsorted(t.r.edges, np.log(q["d"]), "right") - 1, 0, B - 1)
    for i, (lab, m) in enumerate((("listed", q["listed"]), ("E1 allowed", q["e1"]), ("parity change, any J", q["parity"]), ("any pair", np.ones(len(b), bool)))):
        y, n = np.bincount(b[m], minlength=B), min(int(m.sum()), len(t.x))
        whole = full(t, y[None].astype(float))[0]
        Y = stream("selection", name, i).multivariate_hypergeometric(y, n, size=2000, method="marginals").astype(float)
        D = full(t, Y)
        out["sets"][lab] = dict(pairs=int(m.sum()), drawn=n, best_k_all=float(KG[whole.argmax()]), median_at_k=float(np.median(D[:, t.iref])), share_reaching_observed=float((D[:, t.iref] >= t.obs_fixed).mean()),
                                share_best_within_1=float((np.abs(KG[D.argmax(1)] - t.k) <= 1).mean()))
    return out


def selection():
    r = pmap(selection_job, TARGETS)
    write("selection", r)
    for v in r:
        print(v["species"], v["levels"], round(v["observed_at_k"], 1), {a: (b["pairs"], round(b["best_k_all"], 1), round(b["median_at_k"], 1), round(b["share_best_within_1"], 2)) for a, b in v["sets"].items()})


# --------------------------------------------------------------- completeness
def subset(t, m):
    y = np.histogram(np.log(t.x[m]), t.r.edges)[0].astype(float)
    D = full(t, y[None])[0]
    n = int(m.sum())
    R = full(t, stream("completeness", t.name, n).multivariate_hypergeometric(t.r.y.astype(int), n, size=1000, method="marginals").astype(float))[:, t.iref]
    return dict(lines=n, k=float(KG[D.argmax()]), peak=float(D.max()), at_k=float(D[t.iref]), random_at_k=float(np.median(R)), random_lo=float(np.quantile(R, .025)), random_hi=float(np.quantile(R, .975)))


def completeness_job(name):
    t = Target(name)
    I = pd.to_numeric(t.lines["intens"].astype(str).str.extract(r"(\d+(?:\.\d+)?)")[0], errors="coerce").to_numpy() if "intens" in t.lines else np.full(len(t.x), np.nan)
    ref = t.lines["line_ref"].fillna("").astype(str).str.split(",").str[0].to_numpy()
    out = dict(species=name, with_intensity=float(np.isfinite(I).mean()), sets={})
    f = np.isfinite(I)
    if f.sum() >= 100:
        q = pd.Series(I).rank(method="first", pct=True).to_numpy()
        for lab, m in (("without weakest 25%", ~(q <= .25)), ("without weakest 50%", ~(q <= .5)), ("strongest 25%", q > .75)):
            out["sets"][lab] = subset(t, m & f)
    v = pd.Series(ref[ref != ""]).value_counts()
    if len(v):
        out["dominant_reference"] = v.index[0]
        for lab, m in (("dominant reference", ref == v.index[0]), ("other references", ref != v.index[0])):
            if m.sum() >= 100:
                out["sets"][lab] = subset(t, m)
    return out


def completeness():
    r = pmap(completeness_job, TARGETS)
    write("completeness", r)
    for v in r:
        for a, b in v["sets"].items():
            print(v["species"], a, {q: round(w, 1) for q, w in b.items()})


# ------------------------------------------------------ radial, angular proxies
def jump(ci, ck):
    """(n, l) lost and gained by the active electron; None if more than one electron moves or a label is missing."""
    o = lambda c: {(int(n), "spdfghi".index(l)): int(q or 1) for n, l, q in SHELL.findall(bare(c))}
    a, b = o(ci), o(ck)
    if not a or not b:
        return None
    lost = [q for q in a for _ in range(max(0, a[q] - b.get(q, 0)))]
    won = [q for q in b for _ in range(max(0, b[q] - a.get(q, 0)))]
    return (lost[0], won[0]) if len(lost) == len(won) == 1 else None


def proxies_job(name):
    t = Target(name)
    L = t.lines
    c, s, *_ = fit(t.r.y, t.r.baseline, t.r.ell, t.k)
    w = np.cos(t.k * np.log(t.x) + phi_of(c, s)[0])
    jp = [jump(a, b) for a, b in zip(L["conf_i"].fillna(""), L["conf_k"].fillna(""))]
    ang = np.array(["other" if j is None else "-".join(sorted(("spdfghi"[j[0][1]], "spdfghi"[j[1][1]]), key="spdfghi".index)) for j in jp])
    bind = INFO[name]["ie"] * EV - num(L["Ek(cm-1)"])
    ns = np.where(bind > 0, (INFO[name]["charge"] + 1) * np.sqrt(109737.316 / np.where(bind > 0, bind, 1)), np.nan)
    rad = np.array(["unknown" if not np.isfinite(v) else f"n* {['below 2.5', '2.5-3.5', '3.5-4.5', '4.5-5.5', 'above 5.5'][int(np.searchsorted([2.5, 3.5, 4.5, 5.5], v))]}" for v in ns])
    out = dict(species=name, mean_cos=float(w.mean()), angular={}, radial={})
    for lab, g in (("angular", ang), ("radial", rad)):
        for v, n in pd.Series(g).value_counts().items():
            m = g == v
            if n >= 20 and n <= len(g) - 100:
                q = subset(t, ~m)
                out[lab][v] = dict(lines=int(n), share_of_lines=float(m.mean()), mean_cos=float(w[m].mean()), share_of_wave=float(w[m].sum() / w.sum()), at_k_without=q["at_k"], random_without=q["random_at_k"], random_lo=q["random_lo"], random_hi=q["random_hi"], k_without=q["k"])
            else:
                out[lab][v] = dict(lines=int(n), share_of_lines=float(m.mean()), mean_cos=float(w[m].mean()), share_of_wave=float(w[m].sum() / w.sum()))
    return out


def proxies():
    r = pmap(proxies_job, TARGETS)
    write("proxies", r)
    for v in r:
        for lab in ("angular", "radial"):
            print(v["species"], lab, {a: (b["lines"], round(b["share_of_wave"], 2), round(b.get("at_k_without", -1)), round(b.get("random_without", -1))) for a, b in list(v[lab].items())[:7]})


# ------------------------------------------------------------- Cu II and Ag II
def null_k(a):
    name, n, part = a
    t = Target(name)
    k, m = [], []
    for i in range(n // 500):
        Y, base = t.draw("cox", stream("pair", name, part, i), 500)
        D = full(t, Y, base)
        k.append(KG[D.argmax(1)])
        m.append(D.max(1))
    return np.concatenate(k), np.concatenate(m)


def shift_match(a, b, cell):
    """Best correlation of two residual densities on the same ln x grid over shifts up to 0.5. b may be [T, n]."""
    b, best, at = np.atleast_2d(b), None, None
    for s in range(-int(.5 / cell), int(.5 / cell) + 1):
        u, v = (a[s:], b[:, : len(a) - s]) if s >= 0 else (a[:s], b[:, -s:])
        z = lambda q: (q - q.mean(-1, keepdims=True)) / (q.std(-1, keepdims=True) + 1e-12)
        r = (z(u) * z(v)).mean(-1)
        if best is None:
            best, at = r, np.full(len(r), s)
        at = np.where(r > best, s, at)
        best = np.maximum(best, r)
    return best, at * cell


def pair_shift(part):
    A, C = Target("Ag_II"), Target("Cu_II")
    lo, hi = max(A.r.edges[0], C.r.edges[0]), min(A.r.edges[-1], C.r.edges[-1])
    e = np.linspace(lo, hi, 161)
    base = lambda y: y / np.maximum(etv.baseline_of(y), 1e-9) - 1
    c = base(np.histogram(np.log(C.x), e)[0].astype(float))
    if part < 0:
        r, s = shift_match(c, base(np.histogram(np.log(A.x), e)[0].astype(float)), (hi - lo) / 160)
        return float(r[0]), float(s[0])
    Y, _ = A.draw("cox", stream("pair", "shift", part), 5000)
    u = np.log(np.exp(A.r.ell))
    Z = np.stack([np.interp((e[1:] + e[:-1]) / 2, u, y) for y in base(Y)])  # same resolution to within one bin
    return shift_match(c, Z, (hi - lo) / 160)[0]


def pair():
    kc, ka = record("Cu_II")["k"], record("Ag_II")["k"]
    tol = abs(kc - ka) + 1e-9
    r = pmap(null_k, [("Ag_II", 25_000, p) for p in range(8)])
    k, m = np.concatenate([q[0] for q in r]), np.concatenate([q[1] for q in r])
    obs = Target("Ag_II").obs
    out = dict(k_Cu=kc, k_Ag=ka, difference=float(abs(kc - ka)), trials=len(k), p_near=p_of(int((np.abs(k - kc) <= tol).sum()), len(k)), p_near_and_as_high=p_of(int(((np.abs(k - kc) <= tol) & (m >= obs)).sum()), len(k)))
    ns = names()
    K = np.array([q[0] for q in pmap(null_k, [(n, 2000, 99) for n in ns])])
    kk = np.array([record(n)["k"] for n in ns])
    conf = np.array([outer(INFO[n]["conf"]) for n in ns])
    i, j = np.triu_indices(len(ns), 1)
    same = conf[i] == conf[j]
    for lab, w in (("all_pairs", np.ones(len(i), bool)), ("same_configuration", same)):
        o = int((np.abs(kk[i] - kk[j])[w] <= tol).sum())
        z = (np.abs(K[i[w]] - K[j[w]]) <= tol).sum(0)
        out[lab] = dict(pairs=int(w.sum()), close=o, expected=float(z.mean()), p=p_of(int((z >= o).sum()), len(z)), which=[f"{ns[a]} {ns[b]}" for a, b in zip(i[w], j[w]) if abs(kk[a] - kk[b]) <= tol])
    ph = {}
    for n in ("Cu_II", "Ag_II"):
        t = Target(n)
        c, s, *_ = fit(t.r.y, t.r.baseline, t.r.ell, t.k)
        w = np.cos(t.k * np.log(t.x) + phi_of(c, s)[0])
        a = pd.Series([f"{bare(p)} -> {bare(q)}" for p, q in zip(t.lines["conf_i"].fillna(""), t.lines["conf_k"].fillna(""))])
        g = pd.DataFrame(dict(a=a, w=w)).groupby("a").w.agg(["size", "sum"]).sort_values("sum", ascending=False)
        ph[n] = dict(phase_deg_at_20000=float(np.degrees(phase_at(phi_of(c, s)[0], t.k, 20000.0))), amplitude=float(np.hypot(c, s)[0]), top_arrays={q: dict(lines=int(v["size"]), share_of_wave=float(v["sum"] / w.sum())) for q, v in g.head(6).iterrows()})
    out["notes"] = ph
    r, s = pair_shift(-1)
    z = np.concatenate(pmap(pair_shift, range(4)))
    out["uniform_scaling"] = dict(correlation=r, shift_ln=s, energy_ratio=float(np.exp(s)), null_median=float(np.median(z)), p=p_of(int((z >= r).sum()), len(z)), trials=len(z))
    write("pair", out)
    print(json.dumps(out, indent=1))


# ---------------------------------------------------------------- leaderboard
def leader_job(a):
    name, null, part, n = a
    t = Target(name)
    if null == "holdout":
        bat = Battery(t.S)
        g = stream("leaderboard", name, 7, part)
        Y = np.concatenate([t.r.y[None], cox160(t.S, g, n, *t.cox)])
        v = bat.run(Y)[0][0]
        return name, null, n, int((v[1:] >= v[0]).sum()), 0, 0
    if null == "levels" and t.labelled < .8:
        return name, null, 0, 0, 0, 0
    s = f = bad = 0
    for i in range(n // 5000):
        Y, base = t.draw(null, stream("leaderboard", name, NULLS.index(null), part, i), 5000)
        _, at, hit, _, iv = t.evaluate(Y, base)
        s, f, bad = s + int((hit & ~iv).sum()), f + int(((at >= t.obs_fixed) & ~iv).sum()), bad + int(iv.sum())
    return name, null, n, s, f, bad


def leaderboard():
    ns = names()
    jobs = [(n, q, p, 50_000) for q in NULLS for n in ns if n not in TARGETS for p in range(4)]
    jobs += [(n, "holdout", p, 1000) for n in ns if not (SIG / "results" / f"{n}.json").exists() for p in range(4)]
    out = {}
    for n, q, T, s, f, bad in pmap(leader_job, jobs, "leaderboard"):
        v = out.setdefault(n, {}).setdefault(q, dict(trials=0, exceed_scan=0, exceed_fixed=0, invalid=0))
        for key, x in zip(v, (T, s, f, bad)):
            v[key] += x
    write("leaderboard", out)
    print({n: {q: (w["exceed_scan"], w["invalid"]) for q, w in v.items()} for n, v in out.items()})


# ------------------------------------------------------------- all 94 together
def features_job(name):
    t = Target(name)
    L = t.lines
    r = json.loads((SIG / "audit" / f"{name}.json").read_text())["stable"] if (SIG / "audit" / f"{name}.json").exists() else json.loads((CS / "blind_targets.json").read_text())[name]["stable"]
    c, s, *_ = fit(t.r.y, t.r.baseline, t.r.ell, t.k)
    d = describe(name, INFO, L)
    out = dict(spectrum=name, lines=len(L), k=t.k, peak=t.obs, amplitude=float(np.hypot(c, s)[0]), peak_per_line=t.obs / len(L), stable=bool(r), Z=d["Z"], charge=d["charge"], ionization_energy=d["ionization_energy"],
               coverage=float(t.r.edges[-1] - t.r.edges[0]), d_change_share=d.get("d_change_share", np.nan))
    jp = [j for j in (jump(a, b) for a, b in zip(L["conf_i"].fillna(""), L["conf_k"].fillna(""))) if j]
    if len(jp) >= .5 * len(L):
        out["high_l_share"] = float(np.mean([j[1][1] >= 3 or j[0][1] >= 3 for j in jp]))
    q = level_pairs(L, t.r)
    if q and q["with_levels"] >= .8:
        new = np.bincount(np.clip(np.searchsorted(t.r.edges, np.log(q["d"][q["e1"] & ~q["listed"]]), "right") - 1, 0, B - 1), minlength=B).astype(float)
        out |= dict(levels=q["levels"], lines_per_level=2 * len(L) / q["levels"], listed_share=float(q["listed"][q["e1"]].mean()) if q["e1"].any() else np.nan)
        if new.sum() >= 100:
            out["k_unlisted"] = float(KG[full(t, new[None])[0].argmax()])
    return out


def across():
    from scipy.stats import rankdata
    F = pd.DataFrame(pmap(features_job, names())).set_index("spectrum")
    board = json.loads((OUT / "leaderboard.json").read_text())
    p = {}
    for n in F.index:
        v = board[n]["cox"] if n not in TARGETS else (lambda q: dict(exceed_scan=q["exceed_scan"], trials=q["trials"]))(json.loads((HP / "runs" / f"{n}_cox.json").read_text()))
        p[n] = p_of(v["exceed_scan"], v["trials"])
    F["evidence"] = -np.log10(pd.Series(p))
    X = ["lines", "levels", "lines_per_level", "charge", "Z", "ionization_energy", "coverage", "listed_share", "d_change_share", "high_l_share"]
    res, g = {}, stream("across", "ranks")
    for y in ("evidence", "peak_per_line"):
        for x in X:
            w = F[[x, y]].dropna()
            a, b = (rankdata(w[c]) - (len(w) + 1) / 2 for c in (x, y))
            q = np.sqrt(a @ a * (b @ b))
            z = np.array([a @ g.permutation(b) for _ in range(20000)]) / q
            res[f"{y} ~ {x}"] = dict(n=len(w), rho=float(a @ b / q), p=p_of(int((np.abs(z) >= abs(a @ b / q) - 1e-12).sum()), len(z)))
    for k, h in zip(res, holm([v["p"] for v in res.values()])):
        res[k]["holm"] = float(h)
    F.to_csv(OUT / "features.csv", float_format="%.6g")
    write("across", res)
    for k, v in sorted(res.items(), key=lambda q: q[1]["p"]):
        print(k, {a: round(b, 4) for a, b in v.items()})


if __name__ == "__main__":
    lib()
    for x in sys.argv[1:]:
        a = time.time()
        globals()[x]()
        print(f"[{x}] {time.time() - a:.0f} s", flush=True)
